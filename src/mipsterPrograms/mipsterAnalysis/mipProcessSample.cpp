/*
 * mipProcessSample.cpp
 *
 *  Stage 1 of the slim pipeline: extract, stitch, quality filter and barcode correct one sample,
 *  keeping the reads in memory and writing a handful of files instead of a directory per mip target.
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

namespace njhseq {

namespace {

/**@brief keeps the reads that passed extraction in memory, by mip target
 */
class TargetBucketSink : public MipExtractor::StitchedReadSink {
public:
	std::unordered_map<std::string, std::vector<seqInfo>> passed_;
	void unmatched(const PairedRead &) override {}
	void indeterminate(const PairedRead &) override {}
	void initialPair(const std::string &, const PairedRead &) override {}
	void failedStitch(const std::string &, const PairedRead &) override {}
	void stitched(const std::string & mipName, const seqInfo & read, bool passed) override {
		if (passed) {
			passed_[mipName].emplace_back(read);
		}
	}
};

/**@brief pair a sample's fastqs by their _R1_/_R2_ names
 */
std::vector<SeqIOOptions> pairSampleFiles(const VecStr & files, VecStr & warnings) {
	static const std::regex r1_pattern { R"((.*)_R1_(.*)\.fastq\.gz$)" };
	static const std::regex r2_pattern { R"((.*)_R2_(.*)\.fastq\.gz$)" };
	std::map<std::string, std::pair<bfs::path, bfs::path>> pairs;
	for (const auto & f : files) {
		bfs::path fnp(f);
		const auto fileName = fnp.filename().string();
		if (!bfs::exists(fnp)) {
			throw std::runtime_error { njh::pasteAsStr("error, input file ", fnp, " doesn't exist") };
		}
		if (0 == bfs::file_size(fnp)) {
			warnings.emplace_back(njh::pasteAsStr("skipping empty file ", fnp));
			continue;
		}
		std::smatch m1, m2;
		const bool isR1 = std::regex_match(fileName, m1, r1_pattern);
		const bool isR2 = std::regex_match(fileName, m2, r2_pattern);
		if (isR1 == isR2) {
			throw std::runtime_error { njh::pasteAsStr("error, ", fileName, " needs to match exactly one of the *_R1_*.fastq.gz or *_R2_*.fastq.gz patterns") };
		}
		const auto & m = isR1 ? m1 : m2;
		auto & slot = isR1 ? pairs[njh::pasteAsStr(m[1], m[2])].first : pairs[njh::pasteAsStr(m[1], m[2])].second;
		if (!slot.empty()) {
			throw std::runtime_error { njh::pasteAsStr("error, two files for the same read in a pair: ", slot, " and ", fnp) };
		}
		slot = fnp;
	}
	std::vector<SeqIOOptions> ret;
	for (const auto & p : pairs) {
		if (p.second.first.empty() || p.second.second.empty()) {
			warnings.emplace_back(njh::pasteAsStr("skipping ", p.second.first.empty() ? p.second.second : p.second.first, ", its mate is missing or empty"));
			continue;
		}
		ret.emplace_back(SeqIOOptions::genPairedInGz(p.second.first, p.second.second));
		ret.back().outFormat_ = SeqIOOptions::outFormats::FASTQPAIREDGZ;
		ret.back().out_.outExtention_ = "_R1.fastq.gz";
		ret.back().revComplMate_ = true;
	}
	return ret;
}

}  // namespace

int mipsterAnalysisRunner::mipProcessSample(const njh::progutils::CmdArgs & inputCommands) {
	std::string sample;
	VecStr inputFiles;
	bfs::path sampleInputFiles = "";
	bfs::path outDir = "./";
	bool overWrite = false;
	int32_t stitchMatchScore = 2;
	int32_t stitchMismatchScore = -2;
	uint32_t stitchGapOpen = 10;
	uint32_t stitchGapExtend = 1;
	bool clusterSamples = false;
	std::string clusteringArgs;
	mipIllumArmExtractionPars exPars;
	mipBarcodeCorrectionPars barPars;
	mipsterAnalysisSetUp setUp(inputCommands);
	setUp.description_ = "Extract, stitch, quality filter and barcode correct the reads of one sample for all mip targets, keeping reads in memory; "
			"writes <sample>.barcodeCorrected.fastq.gz (one block per mip family, indexed by <sample>.barcodeCorrected.fastq.gz.idx), "
			"<sample>.targetStats.tsv, <sample>.sampleStats.tsv and <sample>.log.json to --outDir; "
			"with --clusterSamples it also clusters each family and writes <sample>.sampleClusters.fastq.gz instead of the barcode corrected reads";
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(sample, "--sample", "Sample name", true);
	setUp.setOption(inputFiles, "--fastqs", "Comma separated paired fastq.gz files for the sample (names need _R1_/_R2_), or use --sampleInputFiles");
	setUp.setOption(sampleInputFiles, "--sampleInputFiles", "A table with columns sample and files (comma separated), e.g. resources/sampleInputFiles.tab.txt from mipSetup");
	setUp.setOption(exPars.mipArmsFileName, "--mipArmsFilename", "Name of the mip arms file, several can be given separated by commas (combined panels)", true);
	setUp.setOption(outDir, "--outDir", "Directory to write the sample's files to (created if needed)");
	setUp.setOption(overWrite, "--overWrite", "Overwrite the sample's files if they exist");
	setUp.setOption(stitchMatchScore, "--stitchMatchScore", "Match Score for stitching alignments");
	setUp.setOption(stitchMismatchScore, "--stitchMismatchScore", "Mismatch penalty for stitching alignments");
	setUp.setOption(stitchGapOpen, "--stitchGapOpen", "Gap opening penalty for stitching alignments");
	setUp.setOption(stitchGapExtend, "--stitchGapExtend", "Gap extending penalty for stitching alignments");
	//extraction options, the same as mipExtractByArmMultiple
	exPars.qFilPars_.checkingQFrac_ = true;
	setUp.setOption(exPars.qFilPars_.qualWindow_, "--qualWindow", "Sliding Quality Window, format is WindowSize,WindowStep,Threshold");
	seqUtil::processQualityWindowString(exPars.qFilPars_.qualWindow_, exPars.qFilPars_.qualityWindowLength_,
			exPars.qFilPars_.qualityWindowStep_, exPars.qFilPars_.qualityWindowThres_);
	setUp.setOption(exPars.qFilPars_.qualCheck_, "--qualCheck", "Qual Check Level");
	setUp.setOption(exPars.qFilPars_.qualCheckCutOff_, "--qualCheckCutOff",
			"Cut Off for fraction of bases above qual check of " + estd::to_string(exPars.qFilPars_.qualCheck_));
	if (setUp.commands_.hasFlagCaseInsenNoDash("-qualWindow")) {
		exPars.qFilPars_.checkingQWindow = true;
		exPars.qFilPars_.checkingQFrac_ = false;
	}
	setUp.setOption(exPars.allowableErrors, "--allowableErrors", "Number of Errors To Allow in Arm");
	setUp.setOption(exPars.wiggleRoom, "--wiggleRoom", "Amount of bases the arms can be shifted from their expected position");
	setUp.setOption(exPars.minCaptureLength, "--minCaptureLength", "Minimum Capture Length cut off, can be set for each mip individually in the mip table");
	setUp.setOption(exPars.noArmDimerCheck, "--noArmDimerCheck", "Don't look for arm dimers, pairs where an extension arm is followed (almost) directly by a ligation arm with no capture");
	setUp.setOption(exPars.splitReadLength, "--splitReadLength", "For mips analysed as R1/R2 halves (NoOverlap in pairOverlapStatusesAllowed), the read length the halves are cut to, barcode and arm included; reads shorter than this fail that half");
	setUp.setOption(exPars.armDimerAllowableErrors, "--armDimerAllowableErrors", "The most mismatches allowed in each arm when checking for arm dimers (both arms are in the high quality start of the reads); tandem repeats can look like an arm if this is high");
	setUp.setOption(exPars.armDimerMaxInsert, "--armDimerMaxInsert", "The most bases between the extension arm and a ligation arm for a pair to count as an arm dimer");
	setUp.setOption(exPars.processPairPars_.r1Trim_, "--r1Trim", "Number of Bases to trim off at the end of the r1 read");
	setUp.setOption(exPars.processPairPars_.r2Trim_, "--r2Trim", "Number of Bases to trim off at the end of the r2 read");
	//barcode correction options, the same as mipBarcodeCorrectionMultiple
	setUp.setOption(barPars.barcodeIdentity, "--barcodeIdentity", "The amount of identity between reads to allow for same barcode clustering");
	setUp.setOption(barPars.qualRep, "--qualCalculation", "How to calculate the per base quality scores of the barcode consensus");
	setUp.setOption(barPars.doNotDownSample_, "--doNotDownSample", "Don't down sample targets with many reads");
	setUp.setOption(barPars.downSampleAmount_, "--downSampleAmount", "Down sample targets with more reads than this, by whole barcode families");
	setUp.setOption(barPars.seed_, "--downSampleSeed", "Seed for down sampling, the barcode families kept depend on this seed, the sample and the target");
	setUp.setOption(clusterSamples, "--clusterSamples", "Also cluster each mip family of the sample and write <sample>.sampleClusters.fastq.gz (one block per family) instead of the barcode corrected reads, "
			"so population clustering batches only population cluster; only for runs without contamination correction, which needs every sample's barcodes");
	setUp.setOption(clusteringArgs, "--clusteringArgs", "Extra arguments for the clustering with --clusterSamples, the same as for mipClusteringMultiple");
	setUp.pars_.gap_ = "5,1";
	setUp.pars_.gapRight_ = "0,0";
	setUp.pars_.gapLeft_ = "0,0";
	setUp.processAlignerDefualts();
	setUp.finishSetUp(std::cout);

	njh::stopWatch watch;
	exPars.sampleName = sample;
	barPars.sampleName = sample;
	barPars.allowableErrors = exPars.allowableErrors;
	barPars.wiggleRoom = exPars.wiggleRoom;
	exPars.verbose_ = setUp.pars_.verbose_;

	// input files
	if (inputFiles.empty() == sampleInputFiles.empty()) {
		throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, give exactly one of --fastqs or --sampleInputFiles") };
	}
	if (!sampleInputFiles.empty()) {
		table inputTab(sampleInputFiles, "\t", true);
		inputTab.checkForColumnsThrow(VecStr { "sample", "files" }, __PRETTY_FUNCTION__);
		for (const auto & row : inputTab) {
			if (sample == row[inputTab.getColPos("sample")]) {
				inputFiles = njh::tokenizeString(row[inputTab.getColPos("files")], ",");
			}
		}
		if (inputFiles.empty()) {
			throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, no files for sample ", sample, " in ", sampleInputFiles) };
		}
	}
	VecStr warnings;
	auto sampleIOOpts = pairSampleFiles(inputFiles, warnings);
	for (const auto & w : warnings) {
		std::cerr << "Warning for sample " << sample << ": " << w << std::endl;
	}

	// outputs
	ensureDirectory(outDir);
	const auto barCorFnp = njh::files::make_path(outDir, sample + (clusterSamples ? ".sampleClusters.fastq.gz" : ".barcodeCorrected.fastq.gz"));
	const auto targetStatsFnp = njh::files::make_path(outDir, sample + ".targetStats.tsv");
	const auto sampleStatsFnp = njh::files::make_path(outDir, sample + ".sampleStats.tsv");
	const auto logFnp = njh::files::make_path(outDir, sample + ".log.json");
	for (const auto & fnp : { barCorFnp, targetStatsFnp, sampleStatsFnp, logFnp }) {
		if (bfs::exists(fnp) && !overWrite) {
			throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, ", fnp, " already exists, use --overWrite to overwrite") };
		}
	}

	MipCollection mips(exPars.mipArmsFileName, exPars.allowableErrors);
	mips.setAllMinCaptureLength(exPars.minCaptureLength);
	mips.setAllWiggleRoomInArm(exPars.wiggleRoom);
	auto allMipTargets = mips.getMipTars();
	MipNameSorter::sort(allMipTargets);
	auto allMipFamilies = mips.getMipFamilies();

	// extraction
	uint64_t maxLen = exPars.minCaptureLength * 2;
	aligner alignerObjForFamilyDet(maxLen, setUp.pars_.gapInfo_, setUp.pars_.scoring_);
	auto scoringForStitching = substituteMatrix::createScoreMatrix(stitchMatchScore, stitchMismatchScore, false, true, true);
	aligner alignerObjForStitching(maxLen, gapScoringParameters(stitchGapOpen, stitchGapExtend, 0, 0, 0, 0), scoringForStitching, false);
	alignerObjForStitching.qScorePars_.qualThresWindow_ = 0;
	TargetBucketSink sink;
	MipExtractor extractor(setUp.pars_.verbose_);
	njh::stopWatch extractionWatch;
	auto exResults = extractor.extractStitchToSink(sampleIOOpts, mips, allMipTargets,
			alignerObjForFamilyDet, alignerObjForStitching, exPars, sink);
	const auto extractionTime = extractionWatch.totalTime();

	// barcode correction, one block per family
	aligner alignerObjForBarcodes(800, setUp.pars_.gapInfo_, setUp.pars_.scoring_,
			KmerMaps(setUp.pars_.colOpts_.kmerOpts_.kLength_), setUp.pars_.qScorePars_,
			setUp.pars_.colOpts_.alignOpts_.countEndGaps_,
			setUp.pars_.colOpts_.iTOpts_.weighHomopolyer_);
	std::unordered_map<std::string, BarcodeFilterStats::BarcodeFilterStat> barStats;
	// sample clustering, set up exactly as mipClusteringMultiple sets it up
	mipClusteringParsMultiple clusPars;
	std::unique_ptr<StepArgs> clusArgs;
	std::unique_ptr<njh::progutils::CmdArgs> clusCmd;
	std::unique_ptr<mipsterAnalysisSetUp> clusSetUp;
	std::unique_ptr<aligner> clusAligner;
	if (clusterSamples) {
		clusArgs = std::make_unique<StepArgs>(setUp.commands_.masterProgramRaw_, "mipClusteringMultiple", outDir, exPars.mipArmsFileName, clusteringArgs);
		clusCmd = std::make_unique<njh::progutils::CmdArgs>(clusArgs->cmdArgs());
		clusSetUp = std::make_unique<mipsterAnalysisSetUp>(*clusCmd);
		clusSetUp->setUpMipClusteringMultiple(clusPars);
		clusAligner = std::make_unique<aligner>(800, clusSetUp->pars_.gapInfo_, clusSetUp->pars_.scoring_,
				KmerMaps(clusSetUp->pars_.colOpts_.kmerOpts_.kLength_), clusSetUp->pars_.qScorePars_,
				clusSetUp->pars_.colOpts_.alignOpts_.countEndGaps_,
				clusSetUp->pars_.colOpts_.iTOpts_.weighHomopolyer_);
	}
	double clusteringTime = 0;
	uint64_t clusteringAlignments = 0;
	uint32_t familiesClustered = 0;
	njh::stopWatch barcodeWatch;
	{
		njh::BlockGzipOutputStream barCorOut(barCorFnp, overWrite);
		for (const auto & fam : allMipFamilies) {
			uint32_t mipCorrectedNumber = 0;
			std::stringstream famFastq;
			bool any = false;
			for (const auto & mipName : mips.getMipsForFamily(fam)) {
				auto search = sink.passed_.find(mipName);
				if (sink.passed_.end() == search) {
					continue;
				}
				any = true;
				auto & reads = search->second;
				auto forEachRead = [&reads](const std::function<void(MippedRead &)> & func) {
					MippedRead seq;
					for (const auto & read : reads) {
						seq = MippedRead(read);
						func(seq);
					}
				};
				barStats.emplace(mipName, correctBarcodesForTarget(forEachRead, mips.mips_.at(mipName), fam,
						alignerObjForBarcodes, setUp.pars_, barPars, mipCorrectedNumber,
						[&famFastq](const std::shared_ptr<MippedRead> & topRead, double) {
							topRead->seqBase_.outPutFastq(famFastq);
						}));
				//free the reads as soon as they're used
				std::vector<seqInfo>().swap(reads);
			}
			if (any && clusterSamples) {
				njh::stopWatch clusWatch;
				MipSampleClusters clustered;
				if (clusterMipSampleReads(readObjectsFromFastqText(famFastq.str(), SeqIOOptions::genFastqInGz("")), MipFamSamp(fam, sample),
						clusPars, clusSetUp->pars_, *clusAligner, collapser(clusSetUp->pars_.colOpts_), "", clustered)) {
					barCorOut.writeBlock(fam, clustered.fastqText());
					clusteringAlignments += clustered.alignmentsDone_;
					++familiesClustered;
				}
				clusteringTime += clusWatch.totalTime();
			} else if (any) {
				barCorOut.writeBlock(fam, famFastq.str());
			}
		}
		barCorOut.closeBlocks();
	}
	const auto barcodeTime = barcodeWatch.totalTime() - clusteringTime;

	// per target stats
	{
		OutOptions targetStatsOpts(targetStatsFnp);
		targetStatsOpts.overWriteFile_ = overWrite;
		OutputStream out(targetStatsOpts);
		out << njh::conToStr(VecStr { "sample", "mipFamily", "mipTarget",
				"pairsAssigned", "armDimer", "mismatchedArmDimer", "mismatchedArmDimerLigationArms", "stitch_r1EndsInR2", "stitch_r1BeginsInR2", "stitch_perfectOverlap", "stitch_r1AllInR2", "stitch_r2AllInR1", "stitch_overlapFail",
				"badStitch", "failedLigationArm", "failedMinLen", "failedQuality", "containsNs", "passedQC",
				"bc_initialReads", "bc_downSampledOutReads", "bc_ligBarFilteredReads", "bc_barFilteredReads", "bc_consensusReads", "bc_consensusUmis" }, "\t") << "\n";
		for (const auto & mipName : allMipTargets) {
			const auto * ex = exResults.stats_.getStatFor(mipName);
			const auto & stitch = exResults.pairStitchingCounts_.at(mipName);
			if (nullptr == ex && 0 == stitch.total) {
				continue;
			}
			auto bar = barStats.find(mipName);
			const bool hasBar = barStats.end() != bar;
			uint32_t sameMipDimers = 0;
			uint32_t otherMipDimers = 0;
			VecStr otherMipDimerArms;
			if (auto dimers = exResults.armDimers_.find(mipName); exResults.armDimers_.end() != dimers) {
				for (const auto & ligArm : dimers->second) {
					if (ligArm.first == mipName) {
						sameMipDimers += ligArm.second;
					} else {
						otherMipDimers += ligArm.second;
						otherMipDimerArms.emplace_back(njh::pasteAsStr(ligArm.first, ":", ligArm.second));
					}
				}
			}
			out << njh::conToStr(toVecStr(sample, mips.mips_.at(mipName).familyName_, mipName,
					stitch.total + sameMipDimers + otherMipDimers, sameMipDimers, otherMipDimers,
					otherMipDimerArms.empty() ? std::string("NA") : njh::conToStr(otherMipDimerArms, ","),
					stitch.r1EndsInR2Combined, stitch.r1BeginsInR2Combined, stitch.perfectOverlapCombined,
					stitch.r1AllInR2Combined, stitch.r2AllInR1Combined, stitch.overlapFail,
					nullptr == ex ? 0 : ex->badStitch(), nullptr == ex ? 0 : ex->failedLig(), nullptr == ex ? 0 : ex->failedMinLen(),
					nullptr == ex ? 0 : ex->failedQual(), nullptr == ex ? 0 : ex->containsNs(), nullptr == ex ? 0 : ex->good(),
					hasBar ? bar->second.initial_ : 0, hasBar ? bar->second.downSampledOut_ : 0,
					hasBar ? bar->second.ligBarFilter_ : 0, hasBar ? bar->second.barFilter_ : 0,
					hasBar ? bar->second.final_ : 0, hasBar ? bar->second.barCoverage_.size() : 0), "\t") << "\n";
		}
	}
	// sample stats
	uint64_t totalAssigned = 0;
	uint64_t totalPassed = 0;
	uint64_t totalConsensusReads = 0;
	uint64_t totalUmis = 0;
	uint64_t totalArmDimers = 0;
	uint64_t totalMismatchedArmDimers = 0;
	for (const auto & dimers : exResults.armDimers_) {
		for (const auto & ligArm : dimers.second) {
			(ligArm.first == dimers.first ? totalArmDimers : totalMismatchedArmDimers) += ligArm.second;
		}
	}
	totalAssigned += totalArmDimers + totalMismatchedArmDimers;
	for (const auto & mipName : allMipTargets) {
		totalAssigned += exResults.pairStitchingCounts_.at(mipName).total;
		if (const auto * ex = exResults.stats_.getStatFor(mipName)) {
			totalPassed += ex->good();
		}
	}
	for (const auto & bar : barStats) {
		totalConsensusReads += bar.second.final_;
		totalUmis += bar.second.barCoverage_.size();
	}
	{
		OutOptions sampleStatsOpts(sampleStatsFnp);
		sampleStatsOpts.overWriteFile_ = overWrite;
		OutputStream out(sampleStatsOpts);
		out << "sample\ttotalPairs\tunmatched\tindeterminate\tpairsAssigned\tarmDimers\tmismatchedArmDimers\tpassedQC\tbc_consensusReads\tbc_consensusUmis\tdownSampleAmount\tdownSampleSeed" << "\n";
		out << njh::conToStr(toVecStr(sample, exResults.totalPairs_, exResults.stats_.totalUnmatched(),
				exResults.stats_.indeterminate(), totalAssigned, totalArmDimers, totalMismatchedArmDimers, totalPassed, totalConsensusReads, totalUmis,
				barPars.doNotDownSample_ ? std::string("none") : estd::to_string(barPars.downSampleAmount_), barPars.seed_), "\t") << "\n";
	}
	{
		Json::Value log;
		log["sample"] = sample;
		log["command"] = inputCommands.commandLine_;
		log["workingDir"] = inputCommands.workingDir_;
		log["date"] = njh::getCurrentDate();
		log["inputFiles"] = njh::json::toJson(inputFiles);
		log["warnings"] = njh::json::toJson(warnings);
		log["downSampleSeed"] = njh::json::toJson(barPars.seed_);
		log["armDimerCheck"] = !exPars.noArmDimerCheck;
		log["armDimerMaxInsert"] = njh::json::toJson(exPars.armDimerMaxInsert);
		log["armDimerAllowableErrors"] = njh::json::toJson(exPars.armDimerAllowableErrors);
		log["extractionSecs"] = extractionTime;
		log["barcodeCorrectionSecs"] = barcodeTime;
		log["clusterSamples"] = clusterSamples;
		if (clusterSamples) {
			log["clusteringSecs"] = clusteringTime;
			log["familiesClustered"] = familiesClustered;
			log["alignmentsForClustering"] = njh::json::toJson(clusteringAlignments);
		}
		log["totalSecs"] = watch.totalTime();
		log["alignmentsForFamilyDetermination"] = njh::json::toJson(alignerObjForFamilyDet.numberOfAlingmentsDone_);
		log["alignmentsForStitching"] = njh::json::toJson(alignerObjForStitching.numberOfAlingmentsDone_);
		log["alignmentsForBarcodes"] = njh::json::toJson(alignerObjForBarcodes.numberOfAlingmentsDone_);
		OutOptions logOpts(logFnp);
		logOpts.overWriteFile_ = overWrite;
		OutputStream out(logOpts);
		out << log << std::endl;
	}
	return 0;
}

}  // namespace njhseq
