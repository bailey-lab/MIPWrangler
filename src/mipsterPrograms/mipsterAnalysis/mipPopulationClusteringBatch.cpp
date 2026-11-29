/*
 * mipPopulationClusteringBatch.cpp
 *
 *  Stage 2 of the slim pipeline: for a batch of mip families, take every sample's barcode corrected
 *  reads (from mipProcessSample), correct for contamination with shared barcodes, cluster each sample
 *  and cluster the population, keeping only the final tables.
 *
 *  This first version runs the legacy per-step commands on a temporary analysis directory for the
 *  batch so results match the legacy pipeline exactly, then removes the directory.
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
#include <njhcpp/IO/BlockGzip.hpp>

namespace njhseq {

namespace {

const std::string barCorSuffix = ".barcodeCorrected.fastq.gz";

/**@brief the sample names of the <sample>.barcodeCorrected.fastq.gz files in a directory
 */
VecStr samplesInPerSampleDir(const bfs::path & perSampleDir) {
	VecStr ret;
	for (const auto & f : njh::files::listAllFiles(perSampleDir, false, { std::regex { ".*" + njh::replaceString(barCorSuffix, ".", "\\.") + "$" } })) {
		auto name = f.first.filename().string();
		ret.emplace_back(name.substr(0, name.size() - barCorSuffix.size()));
	}
	njh::sort(ret);
	return ret;
}

std::string quoteArg(const std::string & arg) {
	return "'" + njh::replaceString(arg, "'", "'\\''") + "'";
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
	setUp.setOption(perSampleDir, "--perSampleDir", "Directory with the <sample>.barcodeCorrected.fastq.gz files of mipProcessSample", true);
	setUp.setOption(mipArmsFnp, "--mipArmsFilename", "Name of the mip arms file, several can be given separated by commas (combined panels)", true);
	setUp.setOption(outDir, "--outDir", "Directory to write the batch's files to (created if needed)", true);
	setUp.setOption(batchName, "--batchName", "Name of the batch, used to name the output files");
	setUp.setOption(familiesArg, "--families", "Mip families to cluster, comma separated or a file with one per line, default is all families in the arms file");
	setUp.setOption(samplesArg, "--samples", "Samples to include, comma separated or a file with one per line, default is all samples in --perSampleDir");
	setUp.setOption(workDir, "--workDir", "Temporary analysis directory, default <outDir>/<batchName>_work");
	setUp.setOption(samplesMeta, "--samplesMeta", "A file with meta data for samples");
	setUp.setOption(numThreads, "--numThreads", "Number of threads to use");
	setUp.setOption(noContamCorrection, "--noContamCorrection", "Don't remove barcodes that are shared with other samples");
	setUp.setOption(contamCorrectionArgs, "--contamCorrectionArgs", "Extra arguments for mipCorrectForContamWithSameBarcodesMultiple");
	setUp.setOption(clusteringArgs, "--clusteringArgs", "Extra arguments for mipClusteringMultiple");
	setUp.setOption(popClusteringArgs, "--popClusteringArgs", "Extra arguments for mipPopulationClusteringMultiple");
	setUp.setOption(keepWorkDir, "--keepWorkDir", "Keep the temporary analysis directory");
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
	for (const auto & fnp : { allInfoOutFnp, sampleClustersOutFnp, logOutFnp }) {
		if (bfs::exists(fnp) && !overWrite) {
			throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, ", fnp, " already exists, use --overWrite to overwrite") };
		}
	}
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
	std::set<std::string> familiesWithData;
	VecStr samplesWithData;
	for (const auto & samp : samples) {
		auto fnp = njh::files::make_path(perSampleDir, samp + barCorSuffix);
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

	// set up the temporary legacy analysis directory
	VecStr batchFams(familiesWithData.begin(), familiesWithData.end());
	MipNameSorter::sort(batchFams);
	{
		njh::files::makeDirP(njh::files::MkdirPar(workDir.parent_path()));
		const auto namesFnp = njh::files::make_path(outDir, batchName + "_allMipsSamplesNames.tab.txt");
		{
			OutOptions namesOpts(namesFnp);
			namesOpts.overWriteFile_ = true;
			OutputStream namesOut(namesOpts);
			MipsSamplesNames(batchFams, samplesWithData).write(namesOut);
		}
		SetUpMaster mipMaster(workDir);
		mipMaster.setMipArmFnp(mipArmsFnp);
		mipMaster.setMipsSampsNamesFnp(namesFnp);
		mipMaster.loadMipsSampsInfo(6);
		mipMaster.createDirStructSkeleton();
		MipCollection::writeCombinedArmsTable(mipArmsFnp, OutOptions(njh::files::make_path(mipMaster.directoryMaster_.resourceDir_, "mip_arm_id.tab.txt")));
		bfs::copy_file(namesFnp, njh::files::make_path(mipMaster.directoryMaster_.resourceDir_, "allMipsSamplesNames.tab.txt"));
		bfs::remove(namesFnp);
		if (!samplesMeta.empty()) {
			bfs::copy_file(samplesMeta, njh::files::make_path(mipMaster.directoryMaster_.resourceDir_, "samplesMeta.tab.txt"));
		}
		mipMaster.createTopSampleDirs();
		mipMaster.makeBarcodeCorDirs(false);
		mipMaster.makeClusteringDirs(false);
		mipMaster.createPopClusMipDirs(numThreads);
		// write each sample's barcode corrected reads and barcode tables the way mipBarcodeCorrectionMultiple does
		for (const auto & samp : samplesWithData) {
			const auto & index = sampleBlocks.at(samp);
			for (const auto & fam : batchFams) {
				if (!index->has(fam)) {
					continue;
				}
				auto famFastq = index->readBlock(fam);
				auto famDir = njh::files::make_path(mipMaster.directoryMaster_.masterDir_, samp, samp + "_mipBarcodeCorrection", fam);
				njh::files::makeDirP(njh::files::MkdirPar(famDir));
				{
					OutputStream hapOut(OutOptions(mipMaster.pathMipSampBarCorHap(MipFamSamp(fam, samp))));
					hapOut << famFastq;
				}
				std::map<std::string, std::stringstream> barcodeTabs;
				std::stringstream famIn(famFastq);
				std::string line;
				uint64_t lineNum = 0;
				while (std::getline(famIn, line)) {
					if (0 == lineNum % 4) {
						MetaDataInName meta(line.substr(1));
						auto & tab = barcodeTabs[meta.getMeta("mipTar")];
						if (0 == tab.tellp()) {
							tab << "Barcode\treadCnt" << "\n";
						}
						tab << meta.getMeta("bar") << "\t" << meta.getMeta("readCnt") << "\n";
					}
					++lineNum;
				}
				for (const auto & tab : barcodeTabs) {
					OutputStream barOut(OutOptions(mipMaster.pathMipSampBarCorBars(MipFamSamp(fam, samp), tab.first)));
					barOut << tab.second.str();
				}
			}
		}
	}

	// run the legacy steps
	const std::string program = setUp.commands_.masterProgramRaw_;
	auto runStep = [&](const std::string & name, const std::string & subCommand, const std::string & extraArgs) {
		std::stringstream cmd;
		cmd << quoteArg(program) << " " << subCommand << " --masterDir " << quoteArg(workDir.string())
				<< " --numThreads " << numThreads << " --logFile " << name;
		if (!extraArgs.empty()) {
			cmd << " " << extraArgs;
		}
		njh::stopWatch stepWatch;
		auto res = njh::sys::run(VecStr { cmd.str() });
		log["steps"][name]["command"] = cmd.str();
		log["steps"][name]["secs"] = stepWatch.totalTime();
		log["steps"][name]["success"] = res.success_;
		if (!res.success_) {
			log["steps"][name]["stdErr"] = res.stdErr_;
			{
				OutOptions logOpts(logOutFnp);
				logOpts.overWriteFile_ = true;
				OutputStream logOut(logOpts);
				logOut << log << std::endl;
			}
			//a failed batch's work directory has a directory per sample and family, so it's only kept when asked for
			std::string workDirNote = njh::pasteAsStr(", work directory kept at ", workDir);
			if (!keepWorkDir) {
				removeIntermediateDir(workDir);
				workDirNote = ", rerun with --keepWorkDir to keep its work directory";
			}
			throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, ", name, " failed for batch ", batchName,
					workDirNote, ", log in ", logOutFnp, ":\n", res.stdErr_) };
		}
	};
	if (!noContamCorrection) {
		runStep("contamination", "mipCorrectForContamWithSameBarcodesMultiple", contamCorrectionArgs);
	}
	runStep("clustering", "mipClusteringMultiple", clusteringArgs);
	runStep("populationClustering", "mipPopulationClusteringMultiple", popClusteringArgs);

	// keep the final tables
	{
		auto workAllInfo = njh::files::make_path(workDir, "populationClustering", "allInfo.tab.txt.gz");
		if (bfs::exists(allInfoOutFnp)) {
			bfs::remove(allInfoOutFnp);
		}
		if (bfs::exists(workAllInfo)) {
			bfs::copy_file(workAllInfo, allInfoOutFnp);
		} else {
			//no haplotypes passed for any family of the batch
			OutputStream emptyOut{OutOptions(allInfoOutFnp)};
		}
		// every sample's clusters before the population level filtering (the per sample clustering info)
		OutOptions clusOpts(sampleClustersOutFnp);
		clusOpts.overWriteFile_ = overWrite;
		OutputStream clusOut(clusOpts);
		clusOut << "s_Sample\tp_name\tclusterName\tbarcodes\tbarcodeFraction\treads\treadsFraction" << "\n";
		for (const auto & samp : samplesWithData) {
			auto infoFnp = njh::files::make_path(workDir, samp, samp + "_mipClustering", "allInfo.tab.txt");
			if (!bfs::exists(infoFnp) || njh::files::isFileEmpty(infoFnp)) {
				continue;
			}
			table info(infoFnp, "\t", true);
			for (const auto & row : info) {
				MetaDataInName meta(row[info.getColPos("clusterName")]);
				clusOut << samp << "\t" << meta.getMeta("mipFam") << "\t" << njh::conToStr(row, "\t") << "\n";
			}
		}
		for (const auto & stepLog : { "contamination", "clustering", "populationClustering" }) {
			auto stepLogFnp = njh::files::make_path(workDir, "logs", std::string(stepLog) + ".json");
			if (bfs::exists(stepLogFnp)) {
				log["stepLogs"][stepLog] = njh::json::parseFile(stepLogFnp.string());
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
