/*
 * mipPopulationClusteringBatch.cpp
 *
 *  Stage 2 of the slim pipeline: for a batch of mip families, take every sample's barcode corrected
 *  reads (from mipProcessSample), correct for contamination with shared barcodes, cluster each sample
 *  and cluster the population, keeping only the final tables.
 *
 *  Each family is done in memory with the code the legacy commands use (mipster/clustering/MipStage2.hpp),
 *  so results match the legacy pipeline; only population clustering writes a few files, in a directory per
 *  family that's removed once the family is done.
 */

// MIPWrangler - A library for analyzing sequence data from molecular inversion probe analysis
// Copyright (C) 2012-2018 Nicholas Hathaway <nicholas.hathaway@umassmed.edu>,
//
// This file is part of MIPWrangler.
//
// MIPWrangler is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// MIPWrangler is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with MIPWrangler.  If not, see <http://www.gnu.org/licenses/>.
//
#include "mipsterAnalysisRunner.hpp"
#include "mipsterAnalysisSetUp.hpp"
#include "MipStepArgs.hpp"
#include <njhcpp/IO/BlockGzip.hpp>
#include <array>
#if defined(__linux__)
#include <malloc.h>
#endif

namespace njhseq {

namespace {

/**@brief give memory freed by any thread back to the system (glibc keeps it in the arena of the thread that allocated it,
 * so the next family, read in by another thread, would otherwise add to it)
 */
void returnFreedMemory() {
#if defined(__GLIBC__)
	malloc_trim(0);
#endif
}

const std::string barCorSuffix = ".barcodeCorrected.fastq.gz";
const std::string sampleClustersSuffix = ".sampleClusters.fastq.gz";
//memory a family's reads take per byte of their fastq text: Pv MAF5-484 mip3, 2.44e9 bytes of text (8.6 M reads), peaked at 15.7e9 bytes worked on alone
constexpr double heldBytesPerTextByte = 6.5;
constexpr double gb = 1024.0 * 1024.0 * 1024.0;

/**@brief the sample names of the <sample>.barcodeCorrected.fastq.gz and <sample>.sampleClusters.fastq.gz files in a directory
 */
VecStr samplesInPerSampleDir(const bfs::path & perSampleDir) {
	std::set<std::string> ret;
	for (const auto & suffix : { barCorSuffix, sampleClustersSuffix }) {
		for (const auto & f : njh::files::listAllFiles(perSampleDir, false, { std::regex { ".*" + njh::replaceString(suffix, ".", "\\.") + "$" } })) {
			auto name = f.first.filename().string();
			ret.emplace(name.substr(0, name.size() - suffix.size()));
		}
	}
	return VecStr(ret.begin(), ret.end());
}

/**@brief add the uncompressed size of each wanted block of a block gzip file to textBytes
 *
 * a block is one gzip member, whose last 4 bytes are its uncompressed size (mod 2^32); the index lines are key, offset, size
 */
void addBlockTextBytes(const bfs::path & gzFnp, const std::set<std::string> & wanted, std::map<std::string, uint64_t> & textBytes) {
	const auto idxFnp = njh::BlockGzipOutputStream::indexPath(gzFnp);
	std::ifstream idx(idxFnp.string());
	std::ifstream gz(gzFnp.string(), std::ios::binary);
	if (!idx || !gz) {
		throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error in opening ", gzFnp, " or ", idxFnp) };
	}
	std::string line;
	std::getline(idx, line); //header
	while (std::getline(idx, line)) {
		const auto toks = njh::tokenizeString(line, "\t");
		if (3 != toks.size() || !njh::in(toks[0], wanted)) {
			continue;
		}
		const auto offset = std::stoull(toks[1]);
		const auto size = std::stoull(toks[2]);
		if (size < 4) {
			continue;
		}
		std::array<unsigned char, 4> isize { };
		gz.seekg(static_cast<std::streamoff>(offset + size - 4));
		gz.read(reinterpret_cast<char*>(isize.data()), 4);
		if (4 != gz.gcount()) {
			throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, couldn't read the size of block ", toks[0], " in ", gzFnp) };
		}
		textBytes[toks[0]] += static_cast<uint64_t>(isize[0]) | static_cast<uint64_t>(isize[1]) << 8
				| static_cast<uint64_t>(isize[2]) << 16 | static_cast<uint64_t>(isize[3]) << 24;
	}
}

}  // namespace

int mipsterAnalysisRunner::mipPopulationClusteringBatch(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path perSampleDir = "";
	bfs::path mipArmsFnp = "";
	bfs::path outDir = "";
	std::string batchName = "batch";
	VecStr familiesArg;
	VecStr samplesArg;
	bfs::path workDir = "";
	bfs::path samplesMeta = "";
	uint32_t numThreads = 1;
	double maxOpenMemoryGb = 0;
	bool noContamCorrection = false;
	bool keepWorkDir = false;
	bool overWrite = false;
	std::string contamCorrectionArgs;
	std::string clusteringArgs;
	std::string popClusteringArgs;
	mipsterAnalysisSetUp setUp(inputCommands);
	setUp.description_ = "Population clustering for a batch of mip families from the per sample files of mipProcessSample; "
			"writes <batchName>.allInfo.tab.txt.gz, <batchName>.sampleClusters.tab.txt.gz and <batchName>.log.json to --outDir";
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(perSampleDir, "--perSampleDir", "Directory with the <sample>.barcodeCorrected.fastq.gz (or with --clusterSamples, <sample>.sampleClusters.fastq.gz) files of mipProcessSample", true);
	setUp.setOption(mipArmsFnp, "--mipArmsFilename", "Name of the mip arms file, several can be given separated by commas (combined panels)", true);
	setUp.setOption(outDir, "--outDir", "Directory to write the batch's files to (created if needed)", true);
	setUp.setOption(batchName, "--batchName", "Name of the batch, used to name the output files");
	setUp.setOption(familiesArg, "--families", "Mip families to cluster, comma separated or a file with one per line, default is all families in the arms file");
	setUp.setOption(samplesArg, "--samples", "Samples to include, comma separated or a file with one per line, default is all samples in --perSampleDir");
	setUp.setOption(workDir, "--workDir", "Temporary directory for population clustering (a few files per family, removed once the family is done), default <outDir>/<batchName>_work");
	setUp.setOption(samplesMeta, "--samplesMeta", "A file with meta data for samples");
	setUp.setOption(numThreads, "--numThreads", "Number of threads to use");
	setUp.setOption(maxOpenMemoryGb, "--maxOpenMemoryGb", "Approximate memory (GB) for the reads of the families worked on at once, estimated from the size of their reads; "
			"a family starts only when it fits beside the ones already started, or when none are. 0 for no limit");
	setUp.setOption(noContamCorrection, "--noContamCorrection", "Don't remove barcodes that are shared with other samples");
	setUp.setOption(contamCorrectionArgs, "--contamCorrectionArgs", "Extra arguments for mipCorrectForContamWithSameBarcodesMultiple");
	setUp.setOption(clusteringArgs, "--clusteringArgs", "Extra arguments for mipClusteringMultiple");
	setUp.setOption(popClusteringArgs, "--popClusteringArgs", "Extra arguments for mipPopulationClusteringMultiple");
	setUp.setOption(keepWorkDir, "--keepWorkDir", "Keep each family's population clustering directory in --workDir");
	setUp.setOption(overWrite, "--overWrite", "Overwrite the batch's output files and work directory if they exist");
	setUp.finishSetUp(std::cout);

	njh::stopWatch watch;
	auto readList = [](const VecStr & arg) {
		if (1 == arg.size() && bfs::exists(arg.front()) && !bfs::is_directory(arg.front())) {
			VecStr ret;
			InputStream in { InOptions(bfs::path(arg.front())) };
			std::string line;
			while (njh::files::crossPlatGetline(in, line)) {
				line.erase(0, line.find_first_not_of(" \t\r"));
				line.erase(line.find_last_not_of(" \t\r") + 1);
				if (!line.empty()) {
					ret.emplace_back(line);
				}
			}
			return ret;
		}
		return arg;
	};
	MipCollection mips(mipArmsFnp, 6);
	//the R1/R2 halves of mips that can't be stitched come with their parent's family
	auto families = mips.addSplitFamilies(familiesArg.empty() ? mips.getMipFamilies() : readList(familiesArg));
	for (const auto & fam : families) {
		if (!mips.hasMipFamily(fam)) {
			throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, family ", fam, " isn't in ", mipArmsFnp) };
		}
	}
	auto samples = samplesArg.empty() ? samplesInPerSampleDir(perSampleDir) : readList(samplesArg);
	if (samples.empty()) {
		throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, no samples found in ", perSampleDir) };
	}
	ensureDirectory(outDir);
	const auto allInfoOutFnp = njh::files::make_path(outDir, batchName + ".allInfo.tab.txt.gz");
	const auto sampleClustersOutFnp = njh::files::make_path(outDir, batchName + ".sampleClusters.tab.txt.gz");
	const auto logOutFnp = njh::files::make_path(outDir, batchName + ".log.json");
	const auto contaminationOutFnp = njh::files::make_path(outDir, batchName + ".contamination.tsv.gz");
	for (const auto & fnp : { allInfoOutFnp, sampleClustersOutFnp, logOutFnp, contaminationOutFnp }) {
		if (bfs::exists(fnp) && !overWrite) {
			throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, ", fnp, " already exists, use --overWrite to overwrite") };
		}
	}
	// the legacy steps' parameters
	const std::string program = setUp.commands_.masterProgramRaw_;
	mipCorrectForContamWithSameBarcodesParsMultiple contamPars;
	{
		StepArgs args(program, "mipCorrectForContamWithSameBarcodesMultiple", outDir, mipArmsFnp, contamCorrectionArgs);
		auto cmd = args.cmdArgs();
		mipsterAnalysisSetUp stepSetUp(cmd);
		stepSetUp.setUpMipCorrectForContamWithSameBarcodesMultiple(contamPars);
	}
	mipClusteringParsMultiple clusPars;
	auto clusArgs = std::make_unique<StepArgs>(program, "mipClusteringMultiple", outDir, mipArmsFnp, clusteringArgs);
	auto clusCmd = clusArgs->cmdArgs();
	mipsterAnalysisSetUp clusSetUp(clusCmd);
	clusSetUp.setUpMipClusteringMultiple(clusPars);
	mipPopulationClusteringParsMultiple popPars;
	auto popArgs = std::make_unique<StepArgs>(program, "mipPopulationClusteringMultiple", outDir, mipArmsFnp, popClusteringArgs);
	auto popCmd = popArgs->cmdArgs();
	mipsterAnalysisSetUp popSetUp(popCmd);
	popSetUp.setUpMipPopulationClusteringMultiple(popPars);
	popPars.sampleMetaFnp = samplesMeta.empty() ? bfs::path("") : njh::files::normalize(samplesMeta);
	if (workDir.empty()) {
		workDir = njh::files::make_path(outDir, batchName + "_work");
	}
	if (bfs::exists(workDir)) {
		if (!overWrite) {
			throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, work directory ", workDir, " already exists, use --overWrite to remove it") };
		}
		auto res = njh::files::rmDirForceRetry(workDir);
		if (!res.removed_) {
			throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, couldn't remove ", workDir, ": ", njh::conToStr(res.failures_, "; ")) };
		}
	}

	// which sample has reads for which family
	std::set<std::string> familiesSet(families.begin(), families.end());
	std::map<std::string, std::shared_ptr<njh::BlockGzipIndex>> sampleBlocks;
	//samples whose files have their clusters (mipProcessSample --clusterSamples) rather than their barcode corrected reads
	std::set<std::string> clusteredSamples;
	std::set<std::string> familiesWithData;
	VecStr samplesWithData;
	//each family's uncompressed read text over all samples, to estimate the memory its reads take
	std::map<std::string, uint64_t> familyTextBytes;
	for (const auto & samp : samples) {
		auto fnp = njh::files::make_path(perSampleDir, samp + barCorSuffix);
		const auto clustersFnp = njh::files::make_path(perSampleDir, samp + sampleClustersSuffix);
		if (!bfs::exists(fnp) && bfs::exists(clustersFnp)) {
			if (!noContamCorrection) {
				throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, ", samp, " only has its clusters (", clustersFnp,
						"), contamination correction needs its barcode corrected reads; rerun mipProcessSample without --clusterSamples or use --noContamCorrection") };
			}
			fnp = clustersFnp;
			clusteredSamples.emplace(samp);
		}
		if (!bfs::exists(fnp)) {
			throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, ", fnp, " doesn't exist") };
		}
		auto index = std::make_shared<njh::BlockGzipIndex>(fnp);
		bool hasData = false;
		for (const auto & key : index->keys()) {
			if (njh::in(key, familiesSet)) {
				familiesWithData.emplace(key);
				hasData = true;
			}
		}
		if (hasData) {
			samplesWithData.emplace_back(samp);
			sampleBlocks[samp] = index;
			addBlockTextBytes(fnp, familiesSet, familyTextBytes);
		}
	}
	Json::Value log;
	log["command"] = inputCommands.commandLine_;
	log["workingDir"] = inputCommands.workingDir_;
	log["date"] = njh::getCurrentDate();
	log["batchName"] = batchName;
	log["families"] = njh::json::toJson(families);
	log["familiesWithData"] = njh::json::toJson(familiesWithData);
	log["samplesWithData"] = njh::json::toJson(samplesWithData);
	log["samplesClusteredBefore"] = njh::json::toJson(clusteredSamples);
	if (familiesWithData.empty()) {
		//nothing to do, write empty outputs so the batch can still be merged
		for (const auto & fnp : { allInfoOutFnp, sampleClustersOutFnp }) {
			OutOptions opts(fnp);
			opts.overWriteFile_ = overWrite;
			OutputStream out(opts);
		}
		OutOptions logOpts(logOutFnp);
		logOpts.overWriteFile_ = overWrite;
		OutputStream logOut(logOpts);
		log["totalSecs"] = watch.totalTime();
		logOut << log << std::endl;
		return 0;
	}

	// the families and samples in the order the legacy names file has them
	const MipsSamplesNames names(VecStr(familiesWithData.begin(), familiesWithData.end()), samplesWithData);
	njh::files::makeDirP(njh::files::MkdirPar(workDir));
	const SeqIOOptions barCorReadOpts = SeqIOOptions::genFastqInGz("");
	const SeqIOOptions clusteredReadOpts = SeqIOOptions::genFastqInGz("", true);

	struct FamilyResult {
		table sampTab_;
		bool hasPopResults_{false};
		std::map<std::string, std::string> sampleClustersRows_; /**< sample -> its rows for sampleClusters.tab.txt.gz*/
		MipContaminationTally contamination_;
		Json::Value log_;
		std::string error_;
	};
	std::map<std::string, FamilyResult> results;
	for (const auto & fam : names.mips_) {
		results[fam];
	}
	aligner clusAlignerBase(800, clusSetUp.pars_.gapInfo_, clusSetUp.pars_.scoring_,
			KmerMaps(clusSetUp.pars_.colOpts_.kmerOpts_.kLength_), clusSetUp.pars_.qScorePars_,
			clusSetUp.pars_.colOpts_.alignOpts_.countEndGaps_,
			clusSetUp.pars_.colOpts_.iTOpts_.weighHomopolyer_);
	const collapser clusCollapser(clusSetUp.pars_.colOpts_);

	// a family's work, open from when its reads are loaded until it's population clustered
	struct FamilyWork {
		std::string fam_;
		FamilyResult * result_{nullptr};
		njh::stopWatch watch_;
		VecStr samples_; /**< samples with data for the family, in the order of the names file*/
		std::vector<std::vector<std::shared_ptr<readObject>>> reads_; /**< barcode corrected reads to cluster, by sample*/
		std::vector<std::vector<seqInfo>> clusters_; /**< each sample's clusters*/
		std::vector<uint8_t> hasClusters_; /**< not vector<bool>, threads set different samples at once*/
		uint32_t remaining_{0}; /**< samples still to cluster*/
		uint64_t bytes_{0}; /**< estimated memory of its reads, counted against --maxOpenMemoryGb while they're held*/
		double clusteringSecs_{0};
		uint64_t clusteringAlignments_{0};
		std::string error_;
	};
	auto prepareFamily = [&](FamilyWork & work) {
		const auto & fam = work.fam_;
		// barcode corrected reads of every sample with reads for the family, or its clusters if mipProcessSample clustered it
		std::map<std::string, std::vector<std::shared_ptr<readObject>>> readsBySample;
		uint32_t clusteredBefore = 0;
		for (const auto & samp : names.samples_) {
			const auto & index = sampleBlocks.at(samp);
			if (!index->has(fam)) {
				continue;
			}
			work.samples_.emplace_back(samp);
			work.reads_.emplace_back();
			work.clusters_.emplace_back();
			work.hasClusters_.emplace_back(0);
			if (njh::in(samp, clusteredSamples)) {
				work.clusters_.back() = seqsFromFastqText(index->readBlock(fam), clusteredReadOpts);
				work.hasClusters_.back() = 1;
				++clusteredBefore;
			} else {
				readsBySample.emplace(samp, readObjectsFromFastqText(index->readBlock(fam), barCorReadOpts));
			}
		}
		work.result_->log_["samples"] = njh::json::toJson(work.samples_.size());
		work.result_->log_["samplesClusteredBefore"] = njh::json::toJson(clusteredBefore);
		if (!noContamCorrection) {
			njh::stopWatch stepWatch;
			work.result_->contamination_ = markContaminationBarcodes(mips.getMipsForFamily(fam), readsBySample, contamPars.createForMip(fam).readCutOff);
			uint32_t removedUmis = 0;
			uint32_t removedReads = 0;
			for (const auto & samp : work.result_->contamination_) {
				for (const auto & tar : samp.second) {
					removedUmis += tar.second.removedUmis_;
					removedReads += tar.second.removedReads_;
				}
			}
			work.result_->log_["contaminationRemovedUmis"] = removedUmis;
			work.result_->log_["contaminationRemovedReads"] = removedReads;
			work.result_->log_["contaminationSecs"] = stepWatch.totalTime();
		}
		for (const auto pos : iter::range(work.samples_.size())) {
			if (auto reads = readsBySample.find(work.samples_[pos]); readsBySample.end() != reads) {
				work.reads_[pos] = std::move(reads->second);
				++work.remaining_;
			}
		}
	};
	//returns the clustering time
	auto clusterSample = [&](FamilyWork & work, uint32_t pos, aligner & clusAligner) {
		njh::stopWatch stepWatch;
		MipSampleClusters clustered;
		if (clusterMipSampleReads(work.reads_[pos], MipFamSamp(work.fam_, work.samples_[pos]), clusPars, clusSetUp.pars_,
				clusAligner, clusCollapser, "", clustered)) {
			//read back the way population clustering reads <mipFam>_clustered.fastq.gz
			work.clusters_[pos] = seqsFromFastqText(clustered.fastqText(), clusteredReadOpts);
			work.hasClusters_[pos] = 1;
		}
		std::vector<std::shared_ptr<readObject>>().swap(work.reads_[pos]);
		return std::make_pair(stepWatch.totalTime(), clustered.alignmentsDone_);
	};
	auto finishFamily = [&](FamilyWork & work) {
		auto & result = *work.result_;
		const auto & fam = work.fam_;
		result.log_["clusteringSecs"] = work.clusteringSecs_;
		result.log_["clusteringAlignments"] = njh::json::toJson(work.clusteringAlignments_);
		if (!work.error_.empty()) {
			result.error_ = work.error_;
			return;
		}
		std::vector<MipSampleClustersInput> sampleInputs;
		for (const auto pos : iter::range(work.samples_.size())) {
			if (!work.hasClusters_[pos]) {
				continue;
			}
			const auto & samp = work.samples_[pos];
			std::stringstream rows;
			writeMipSampleClustersInfo(work.clusters_[pos], rows, false, samp + "\t" + fam + "\t");
			result.sampleClustersRows_[samp] = rows.str();
			sampleInputs.emplace_back(MipSampleClustersInput { samp, std::move(work.clusters_[pos]) });
		}
		std::vector<std::vector<seqInfo>>().swap(work.clusters_);
		if (sampleInputs.empty()) {
			result.log_["totalSecs"] = work.watch_.totalTime();
			return;
		}
		// population clustering, in a directory of its own
		njh::stopWatch stepWatch;
		auto famPars = popPars.createForMip(fam);
		auto mipFamilyDir = njh::files::make_path(workDir, fam);
		njh::files::makeDir(njh::files::MkdirPar(mipFamilyDir, true));
		VecStr foundSamples;
		for (const auto & samp : sampleInputs) {
			foundSamples.emplace_back(samp.sample_);
		}
		aligner popAligner(maxClusterLength(sampleInputs), gapScoringParameters(popSetUp.pars_.gapInfo_), popSetUp.pars_.scoring_, KmerMaps(),
				popSetUp.pars_.qScorePars_,
				popSetUp.pars_.colOpts_.alignOpts_.countEndGaps_,
				popSetUp.pars_.colOpts_.iTOpts_.weighHomopolyer_);
		{
			collapse::SampleCollapseCollection sampColl(clusteredReadOpts, outDir, mipFamilyDir,
					PopNamesInfo(fam, foundSamples, VecStr { }), famPars.clusteringCutOffs);
			sampColl.storeSampleStatesInMemory_ = true;
			if (!famPars.sampleMetaFnp.empty()) {
				sampColl.addGroupMetaData(famPars.sampleMetaFnp);
			}
			auto tabs = popClusterMipFamily(sampleInputs, famPars, popSetUp.pars_, popAligner, sampColl);
			result.hasPopResults_ = nullptr != sampColl.popCollapse_;
			result.sampTab_ = std::move(tabs.sampTab_);
		}
		result.log_["populationClusteringSecs"] = stepWatch.totalTime();
		result.log_["populationClusteringAlignments"] = njh::json::toJson(popAligner.numberOfAlingmentsDone_);
		if (!keepWorkDir) {
			auto res = njh::files::rmDirForceRetry(mipFamilyDir);
			if (!res.removed_) {
				std::cerr << "Warning, couldn't remove " << mipFamilyDir << ": " << njh::conToStr(res.failures_, "; ") << std::endl;
			}
		}
		result.log_["totalSecs"] = work.watch_.totalTime();
	};
	{
		// samples are clustered in parallel across the open families (at most one per thread, each holds its reads in memory),
		// and a family is population clustered by whichever thread clusters its last sample
		const uint32_t nThreads = std::max<uint32_t>(1, numThreads);
		std::mutex schedMut;
		std::condition_variable schedCv;
		std::deque<std::pair<std::shared_ptr<FamilyWork>, uint32_t>> sampleQueue;
		uint32_t openFams = 0;
		// with --maxOpenMemoryGb, the next family to start is the first not started that fits beside the open ones
		// (in order, as without a limit, when they all fit); one that doesn't fit alone starts when nothing else is open
		const uint64_t maxOpenBytes = static_cast<uint64_t>(std::max(0.0, maxOpenMemoryGb) * gb);
		std::vector<uint64_t> famBytes;
		for (const auto & fam : names.mips_) {
			famBytes.emplace_back(static_cast<uint64_t>(heldBytesPerTextByte * static_cast<double>(familyTextBytes[fam])));
			results.at(fam).log_["estimatedGb"] = famBytes.back() / gb;
		}
		std::vector<uint8_t> started(names.mips_.size(), 0);
		size_t startedCount = 0;
		uint64_t openBytes = 0;
		uint64_t openBytesPeak = 0;
		VecStr overLimit;
		auto nextToStart = [&]() -> size_t {
			if (openFams >= nThreads) {
				return names.mips_.size();
			}
			for (const auto pos : iter::range(names.mips_.size())) {
				if (!started[pos] && (0 == maxOpenBytes || 0 == openFams || openBytes + famBytes[pos] <= maxOpenBytes)) {
					return pos;
				}
			}
			return names.mips_.size();
		};
		auto runFinish = [&](FamilyWork & work) {
			try {
				finishFamily(work);
			} catch (std::exception & e) {
				work.result_->error_ = e.what();
			}
		};
		auto worker = [&]() {
			aligner clusAligner = clusAlignerBase;
			std::unique_lock<std::mutex> lock(schedMut);
			while (true) {
				if (!sampleQueue.empty()) {
					auto task = sampleQueue.front();
					sampleQueue.pop_front();
					lock.unlock();
					auto & work = *task.first;
					std::pair<double, uint64_t> res { 0, 0 };
					std::string error;
					try {
						res = clusterSample(work, task.second, clusAligner);
					} catch (std::exception & e) {
						error = njh::pasteAsStr("clustering ", work.samples_[task.second], ": ", e.what());
					}
					lock.lock();
					work.clusteringSecs_ += res.first;
					work.clusteringAlignments_ += res.second;
					if (!error.empty() && work.error_.empty()) {
						work.error_ = error;
					}
					if (0 == --work.remaining_) {
						//its reads are gone, only its (much smaller) clusters are left for population clustering
						lock.unlock();
						if (0 != maxOpenBytes) {
							returnFreedMemory();
						}
						lock.lock();
						openBytes -= work.bytes_;
						schedCv.notify_all();
						lock.unlock();
						runFinish(work);
						lock.lock();
						--openFams;
						schedCv.notify_all();
					}
					continue;
				}
				if (const auto next = nextToStart(); next < names.mips_.size()) {
					auto work = std::make_shared<FamilyWork>();
					work->fam_ = names.mips_[next];
					work->result_ = &results.at(work->fam_);
					work->bytes_ = famBytes[next];
					started[next] = 1;
					++startedCount;
					if (0 != maxOpenBytes && work->bytes_ > maxOpenBytes) {
						overLimit.emplace_back(work->fam_);
					}
					++openFams;
					openBytes += work->bytes_;
					openBytesPeak = std::max(openBytesPeak, openBytes);
					lock.unlock();
					try {
						prepareFamily(*work);
					} catch (std::exception & e) {
						work->error_ = e.what();
						work->remaining_ = 0;
					}
					if (0 == work->remaining_) {
						lock.lock();
						openBytes -= work->bytes_;
						lock.unlock();
						runFinish(*work);
						lock.lock();
						--openFams;
					} else {
						lock.lock();
						for (const auto pos : iter::range(work->samples_.size())) {
							if (!work->hasClusters_[pos]) {
								sampleQueue.emplace_back(work, pos);
							}
						}
					}
					schedCv.notify_all();
					continue;
				}
				if (startedCount >= names.mips_.size() && 0 == openFams) {
					schedCv.notify_all();
					break;
				}
				schedCv.wait(lock);
			}
		};
		std::vector<std::thread> threads;
		for (uint32_t t = 0; t < nThreads; ++t) {
			threads.emplace_back(worker);
		}
		for (auto & t : threads) {
			t.join();
		}
		log["maxOpenMemoryGb"] = maxOpenMemoryGb;
		log["openMemoryPeakGb"] = openBytesPeak / gb;
		log["familiesOverMemoryLimit"] = njh::json::toJson(overLimit);
		if (!overLimit.empty()) {
			std::cerr << "Warning, " << overLimit.size() << " famil" << (1 == overLimit.size() ? "y's" : "ies'") << " reads are estimated to need more than --maxOpenMemoryGb "
					<< maxOpenMemoryGb << ", each was worked on alone: "
					<< njh::conToStr(VecStr(overLimit.begin(), overLimit.begin() + std::min<size_t>(overLimit.size(), 5)), ", ")
					<< (overLimit.size() > 5 ? ", ... (all in familiesOverMemoryLimit of the log)" : "") << std::endl;
		}
	}
	VecStr failedFams;
	for (const auto & result : results) {
		log["perFamily"][result.first] = result.second.log_;
		if (!result.second.error_.empty()) {
			log["perFamily"][result.first]["error"] = result.second.error_;
			failedFams.emplace_back(result.first);
		}
	}
	if (!failedFams.empty()) {
		log["totalSecs"] = watch.totalTime();
		{
			OutOptions logOpts(logOutFnp);
			logOpts.overWriteFile_ = true;
			OutputStream logOut(logOpts);
			logOut << log << std::endl;
		}
		std::stringstream errors;
		for (const auto & fam : failedFams) {
			errors << fam << ": " << results.at(fam).error_ << "\n";
		}
		throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, ", failedFams.size(), " families failed in batch ", batchName,
				", log in ", logOutFnp, ":\n", errors.str()) };
	}

	// the final tables, families in the order of the names file
	{
		table allInfo;
		for (const auto & fam : names.mips_) {
			auto & result = results.at(fam);
			if (!result.hasPopResults_) {
				continue;
			}
			if (allInfo.content_.empty()) {
				allInfo = result.sampTab_;
			} else {
				allInfo.rbind(result.sampTab_, true);
			}
		}
		if (bfs::exists(allInfoOutFnp)) {
			bfs::remove(allInfoOutFnp);
		}
		if (allInfo.content_.empty() && allInfo.columnNames_.empty()) {
			//no haplotypes passed for any family of the batch
			OutputStream emptyOut{OutOptions(allInfoOutFnp)};
		} else {
			allInfo.outPutContents(TableIOOpts(InOptions(), "\t", OutOptions(allInfoOutFnp), "\t", true));
		}
		// what contamination correction removed, by sample and target
		if (!noContamCorrection) {
			OutOptions contamOpts(contaminationOutFnp);
			contamOpts.overWriteFile_ = overWrite;
			OutputStream contamOut(contamOpts);
			VecStr header { "sample", "mipFamily", "mipTarget" };
			addOtherVec(header, MipContaminationCounts::header());
			contamOut << njh::conToStr(header, "\t") << "\n";
			for (const auto & samp : samplesWithData) {
				for (const auto & fam : names.mips_) {
					const auto & tally = results.at(fam).contamination_;
					auto sampSearch = tally.find(samp);
					if (tally.end() == sampSearch) {
						continue;
					}
					VecStr targets = getVectorOfMapKeys(sampSearch->second);
					MipNameSorter::sort(targets);
					for (const auto & tar : targets) {
						contamOut << samp << "\t" << fam << "\t" << tar << "\t" << njh::conToStr(sampSearch->second.at(tar).row(), "\t") << "\n";
					}
				}
			}
		}
		// every sample's clusters before the population level filtering (the per sample clustering info)
		OutOptions clusOpts(sampleClustersOutFnp);
		clusOpts.overWriteFile_ = overWrite;
		OutputStream clusOut(clusOpts);
		clusOut << "s_Sample\tp_name\tclusterName\tbarcodes\tbarcodeFraction\treads\treadsFraction" << "\n";
		for (const auto & samp : samplesWithData) {
			for (const auto & fam : names.mips_) {
				const auto & rows = results.at(fam).sampleClustersRows_;
				if (auto search = rows.find(samp); rows.end() != search) {
					clusOut << search->second;
				}
			}
		}
	}
	if (!keepWorkDir) {
		auto res = njh::files::rmDirForceRetry(workDir);
		if (!res.removed_) {
			std::cerr << "Warning, couldn't remove work directory " << workDir << ": " << njh::conToStr(res.failures_, "; ") << std::endl;
		}
	}
	log["totalSecs"] = watch.totalTime();
	OutOptions logOpts(logOutFnp);
	logOpts.overWriteFile_ = true;
	OutputStream logOut(logOpts);
	logOut << log << std::endl;
	return 0;
}

}  // namespace njhseq
