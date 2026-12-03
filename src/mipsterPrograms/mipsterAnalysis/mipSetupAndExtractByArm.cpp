/*
 * mipSetupAndExtractByArm.cpp
 *
 *  Created on: Sep 5, 2018
 *      Author: nick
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
#include "mipster/setUp/ExpectedTargets.hpp"
#include "mipster/setUp/SampleFastqs.hpp"


namespace njhseq {

namespace {

struct ExtractSampleResult {
	bool extracted = false; //!< whether there was at least one complete pair of non-empty files to extract
	std::vector<bfs::path> emptyFiles;
	VecStr warnings;
};

/**@brief Pair a sample's fastq files by their _R1/_R2 (or _1/_2) names and extract the reads for each mip
 *
 * Pairing only looks at the file names (not their directories), empty files are skipped and a file
 * whose mate is missing or empty is skipped with a warning; anything else wrong throws so the caller
 * can record the sample as failed.
 */
ExtractSampleResult extractOneSample(const std::string & sample, const VecStr & files,
		const bfs::path & inputDir, const extractFromRawParsMultiple & pars,
		const SetUpMaster & mipMaster, aligner & alignerObjForFamilyDet,
		aligner & alignerObjForStitching, const std::string & outputDirectory,
		bool makeDirParents) {
	ExtractSampleResult ret;
	if (makeDirParents) {
		njh::files::makeDirP(outputDirectory, njh::files::MkdirPar(sample));
	} else {
		njh::files::makeDir(outputDirectory, njh::files::MkdirPar(sample));
	}
	struct PairedFnps {
		bfs::path r1_fnp = "";
		bfs::path r2_fnp = "";
	};
	std::map<std::string, PairedFnps> pairedFnpForSample;
	for (const auto & f : files) {
		auto inputName = njh::files::make_path(inputDir, f);
		const auto fileName = inputName.filename().string();
		if (!bfs::exists(inputName)) {
			std::stringstream ss;
			ss << "error, input file " << inputName << " doesn't exist";
			throw std::runtime_error { ss.str() };
		}
		if (0 == bfs::file_size(inputName)) {
			ret.emptyFiles.emplace_back(inputName);
			continue;
		}
		std::string pairName;
		const auto readNum = pairedFastqReadNumber(fileName, pairName);
		if (0 == readNum) {
			std::stringstream ss;
			ss << "error, " << fileName << " doesn't end in _R1/_R2 or _1/_2 (optionally then _001) .fastq.gz";
			throw std::runtime_error { ss.str() };
		}
		auto & fnp = 1 == readNum ? pairedFnpForSample[pairName].r1_fnp : pairedFnpForSample[pairName].r2_fnp;
		if (!fnp.empty()) {
			std::stringstream ss;
			ss << "error, already have " << fnp << " for " << inputName << " for " << pairName;
			throw std::runtime_error { ss.str() };
		}
		fnp = inputName;
	}
	std::vector<SeqIOOptions> sampleOpts;
	for (const auto & pairedFnp : pairedFnpForSample) {
		if (pairedFnp.second.r1_fnp.empty() || pairedFnp.second.r2_fnp.empty()) {
			std::stringstream ss;
			ss << "skipping " << (pairedFnp.second.r1_fnp.empty() ? pairedFnp.second.r2_fnp : pairedFnp.second.r1_fnp)
					<< ", its mate is missing or empty";
			ret.warnings.emplace_back(ss.str());
			continue;
		}
		sampleOpts.emplace_back(SeqIOOptions::genPairedInGz(pairedFnp.second.r1_fnp, pairedFnp.second.r2_fnp));
		sampleOpts.back().outFormat_ = SeqIOOptions::outFormats::FASTQPAIREDGZ;
		sampleOpts.back().out_.outExtention_ = "_R1.fastq.gz";
		sampleOpts.back().revComplMate_ = true;
	}
	if (sampleOpts.empty()) {
		return ret;
	}
	ret.extracted = true;
	auto samplePars = pars.createForSample(sample);
	MipExtractor mExtractor(pars.verbose_);
	mExtractor.extractFilterSampleForMipsPairedStitch(sampleOpts, mipMaster,
			alignerObjForFamilyDet, alignerObjForStitching, samplePars);
	return ret;
}

}  // namespace


int mipsterAnalysisRunner::mipSetupAndExtractByArm(const njh::progutils::CmdArgs & inputCommands) {
	extractFromRawParsMultiple pars;
	std::string mipServerName;
	bool runRest = false;
	int32_t stitchMatchScore = 2;
	int32_t stitchMismatchScore = -2;
	uint32_t stitchGapOpen = 10;
	uint32_t stitchGapExtend = 1;
	mipsterAnalysisSetUp setUp(inputCommands);

	setUp.setOption(stitchMatchScore, "--stitchMatchScore", "Match Score for stitching alignments");
	setUp.setOption(stitchMismatchScore, "--stitchMismatchScore", "Mismatch penalty for stitching alignments");
	setUp.setOption(stitchGapOpen, "--stitchGapOpen", "Gap opening penalty for stitching alignments, the penalty will be the negative value given here");
	setUp.setOption(stitchGapExtend, "--stitchGapExtend", "Gap extending penalty for stitching alignments, the penalty will be the negative value given here");


	bool noContamCorrection = false;
	std::string extractionArgs;
	std::string barcodeCorrectionArgs;
	std::string contamCorrectionArgs;
	std::string clusteringArgs;
	std::string popClusteringArgs;
	setUp.setOption(noContamCorrection, "--noContamCorrection", "Don't add the step that removes barcodes shared with other samples (mipCorrectForContamWithSameBarcodesMultiple) to run_restOfAnalysis.sh");
	setUp.setOption(extractionArgs, "--extractionArgs", "Extra arguments to add to the extraction step script (mipExtractByArmMultiple)");
	setUp.setOption(barcodeCorrectionArgs, "--barcodeCorrectionArgs", "Extra arguments to add to the barcode correction step script (mipBarcodeCorrectionMultiple)");
	setUp.setOption(contamCorrectionArgs, "--contamCorrectionArgs", "Extra arguments to add to the contamination correction step script (mipCorrectForContamWithSameBarcodesMultiple)");
	setUp.setOption(clusteringArgs, "--clusteringArgs", "Extra arguments to add to the clustering step script (mipClusteringMultiple)");
	setUp.setOption(popClusteringArgs, "--popClusteringArgs", "Extra arguments to add to the population clustering step script (mipPopulationClusteringMultiple)");
	setUp.setOption(runRest, "--runRest", "Run the rest of the analysis as well with defaults");
	setUp.setOption(mipServerName, "--mipServerNumber", "Name of the mip server, e.g. 1", true);
	setUp.setUpExtractFromRawMultiple(pars);

	//check for required external programs

	//set up the mip analysis directory structure
	SetUpMaster mipMaster(pars.masterDir);
	mipMaster.setMipArmFnp(pars.mipArmsFileName);
	mipMaster.setMipsSampsNamesFnp(pars.mipsSamplesFile);
	mipMaster.loadMipsSampsInfo(pars.allowableErrors);
	mipMaster.setServerName(njh::pasteAsStr("mip", mipServerName));
	mipMaster.mips_->setAllMinCaptureLength(pars.minCaptureLength);
	mipMaster.mips_->setAllWiggleRoomInArm(pars.wiggleRoom);

	if (!pars.sampleMetaFnp.empty()) {
		mipMaster.setMetaData(pars.sampleMetaFnp);
	}
	mipMaster.createDirStructSkeleton();
	//write the arms (one table or several comma separated ones) as resources/mip_arm_id.tab.txt and use that from here on
	{
		auto combinedArmsFnp = njh::files::make_path(mipMaster.directoryMaster_.resourceDir_, "mip_arm_id.tab.txt");
		MipCollection::writeCombinedArmsTable(pars.mipArmsFileName, OutOptions(combinedArmsFnp));
		mipMaster.setMipArmFnp(combinedArmsFnp);
	}
	auto warnings = mipMaster.checkDirStruct();
	if (!warnings.empty()) {
		//the directory was just created by this run, remove it so the setup can be re-run after fixing the inputs
		njh::files::rmDirForceRetry(mipMaster.directoryMaster_.masterDir_);
		std::stringstream ss;
		ss
				<< "Error in directory structure, make sure you are in the correct analysis directory"
				<< std::endl;
		ss << "Following warnings;" << std::endl;
		ss << njh::conToStr(warnings, "\n") << std::endl;
		throw std::runtime_error { ss.str() };
	}

	pars.dir = njh::appendAsNeededRet(pars.dir.string(), "/");

	if(!bfs::exists(pars.dir)){
		njh::files::rmDirForceRetry(mipMaster.directoryMaster_.masterDir_);
		std::stringstream ss;
		ss << njh::bashCT::boldRed(pars.dir.string()) << " doesn't exist";
		throw std::runtime_error {ss.str()};
	}

	std::ofstream logFile;
	openTextFile(logFile, njh::files::make_path(mipMaster.directoryMaster_.logsDir_,
			pars.logFilename), ".json", setUp.pars_.ioOptions_.out_);
	setUp.startARunLog(njh::files::make_path(mipMaster.directoryMaster_.logsDir_).string());

	auto files = njh::files::listAllFiles(pars.dir, false, {std::regex{R"(.*.fastq.gz)"}});
	if(setUp.pars_.debug_){
		std::cout << "Files: " << std::endl;
		printOutMapContents(files, "\t", std::cout);
	}

	std::unordered_map<std::string, VecStr> readPairs;
	std::unordered_map<std::string, VecStr> readPairsUnrecognized;
	for (const auto &f: files) {
		auto filename = f.first.filename().string();
		std::string sampName = filename.substr(0, filename.find('_'));
		if (njh::in(sampName, mipMaster.names_->samples_)) {
			readPairs[sampName].emplace_back(filename);
		} else {
			readPairsUnrecognized[sampName].emplace_back(filename);
		}
	}
	auto keys = getVectorOfMapKeys(readPairs);
	njh::sort(keys);
	std::vector<bfs::path> emptyFiles;
	VecStr samplesExtracted;
	VecStr samplesEmpty;
	njh::concurrent::LockableQueue<std::string> filesKeys(keys);
	Json::Value logs;
	logs["mainCommand"] = setUp.commands_.commandLine_;
	logs["qualityFilteringPars"] = pars.qFilPars_.toJson();
	std::mutex logsMut;

	uint64_t maxLen = pars.minCaptureLength * 2;
	concurrent::AlignerPool aligners(maxLen, setUp.pars_.gapInfo_,
			setUp.pars_.scoring_, pars.numThreads);
	aligners.initAligners();
	/*
	 * 	pars_.generalMatch_,
			pars_.generalMismatch_,
			pars_.degenScoring_,
			pars_.lessNScoring_,
			pars_.caseInsensitiveScoring_
	 */
	auto scoringForStitching = substituteMatrix::createScoreMatrix(
			stitchMatchScore,
			stitchMismatchScore,
			false,
			true,
			true);
	aligner alignerObjForStitching(maxLen, gapScoringParameters(stitchGapOpen,stitchGapExtend,0,0,0,0), scoringForStitching, false);
	alignerObjForStitching.qScorePars_.qualThresWindow_ = 0;
	concurrent::AlignerPool alignersForStitching(alignerObjForStitching, pars.numThreads);

	alignersForStitching.initAligners();
//	{
//		auto alignerObjForStitching = alignersForStitching.popAligner();
//		std::cout << alignerObjForStitching->parts_.gapScores_.toJson() << std::endl;
//
//	}

	VecStr failedSamples;
	const std::string outputDirectory = mipMaster.directoryMaster_.masterDir_.string();
	auto extractFiles = [&]() {
		std::string key;
		auto alignerObjForFamilyDet = aligners.popAligner();
		auto alignerObjForStitching = alignersForStitching.popAligner();
		while (filesKeys.getVal(key)) {
			Json::Value log;
			njh::stopWatch watch;
			bool success = false;
			ExtractSampleResult res;
			try {
				res = extractOneSample(key, readPairs.at(key), pars.dir, pars, mipMaster,
						*alignerObjForFamilyDet, *alignerObjForStitching, outputDirectory, false);
				success = true;
			} catch (std::exception & e) {
				log["error"] = e.what();
			}
			log["sample"] = key;
			log["time"] = watch.totalTime();
			log["success"] = njh::json::toJson(success);
			log["extracted"] = njh::json::toJson(res.extracted);
			for (const auto & w : res.warnings) {
				log["warnings"].append(w);
			}
			std::lock_guard<std::mutex> lock(logsMut);
			if (!success) {
				std::cerr << "Error extracting sample " << key << ": " << log["error"].asString() << std::endl;
				failedSamples.emplace_back(key);
			} else if (res.extracted) {
				samplesExtracted.emplace_back(key);
			}else {
				samplesEmpty.emplace_back(key);
			}
			addOtherVec(emptyFiles, res.emptyFiles);
			for (const auto & w : res.warnings) {
				std::cerr << "Warning for sample " << key << ": " << w << std::endl;
			}
			logs[key] = log;
		}
	};
	std::vector<std::thread> threads;
	for (uint32_t tNum = 0; tNum < pars.numThreads; ++tNum) {
		threads.emplace_back(extractFiles);
	}
	njh::concurrent::joinAllThreads(threads);
	logFile << logs << std::endl;
	if (!failedSamples.empty()) {
		njh::sort(failedSamples);
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error, extraction failed for " << failedSamples.size()
				<< " sample(s): " << njh::conToStr(failedSamples, ", ") << "; see the errors above and the extraction log" << "\n";
		throw std::runtime_error { ss.str() };
	}

	//copy over resources;
	njh::files::makeDirP(njh::files::MkdirPar(njh::files::join(mipMaster.directoryMaster_.resourceDir_.string(), "sampleExtractInfo")));
	std::ofstream outSamplesFoundFile;
	openTextFile(outSamplesFoundFile,OutOptions(njh::files::join(mipMaster.directoryMaster_.resourceDir_.string(), "sampleExtractInfo/outSamplesFound.tab.txt")));
	std::ofstream outSamplesEmptyfile;
	openTextFile(outSamplesEmptyfile,OutOptions(njh::files::join(mipMaster.directoryMaster_.resourceDir_.string(), "sampleExtractInfo/outSamplesEmpty.tab.txt")));
	std::ofstream gzCatSamplesFile;
	openTextFile(gzCatSamplesFile,OutOptions(njh::files::join(mipMaster.directoryMaster_.resourceDir_.string(), "sampleExtractInfo/gzCatSamples.tab.txt")));
	std::ofstream pearExtractSamplesFile;
	openTextFile(pearExtractSamplesFile,OutOptions(njh::files::join(mipMaster.directoryMaster_.resourceDir_.string(), "sampleExtractInfo/emptyFiles.tab.txt")));
	std::ofstream samplesMissingFile;
	openTextFile(samplesMissingFile,OutOptions(njh::files::join(mipMaster.directoryMaster_.resourceDir_.string(), "sampleExtractInfo/samplesMissing.tab.txt")));
	auto allFoundSamps = concatVecs(samplesExtracted, samplesEmpty);
	njh::sort(allFoundSamps);
	njh::sort(samplesEmpty);
	njh::sort(samplesExtracted);
	njh::sort(emptyFiles);
	if(!allFoundSamps.empty()) outSamplesFoundFile << njh::conToStr(allFoundSamps, "\n") << std::endl;
	if(!samplesEmpty.empty()) outSamplesEmptyfile << njh::conToStr(samplesEmpty, "\n") << std::endl;
	if(!samplesExtracted.empty()) gzCatSamplesFile << njh::conToStr(samplesExtracted, "\n") << std::endl;
	if(!emptyFiles.empty()) pearExtractSamplesFile << njh::conToStr(emptyFiles, "\n") << std::endl;
	std::ofstream allMipsSamplesFile;
	openTextFile(allMipsSamplesFile,OutOptions(njh::files::join(mipMaster.directoryMaster_.resourceDir_.string(), "allMipsSamplesNames.tab.txt")));
	MipsSamplesNames goodSamples = *mipMaster.names_;
	goodSamples.setSamples(samplesExtracted);
	goodSamples.write(allMipsSamplesFile);
	bfs::copy_file(pars.mipsSamplesFile,njh::files::join(mipMaster.directoryMaster_.resourceDir_.string(), "original_allMipsSamplesNames.tab.txt"));
	mipMaster.createPopClusMipDirs(pars.numThreads);

	if (nullptr != mipMaster.meta_) {
		bfs::copy_file(mipMaster.meta_->groupingsFile_,
				njh::files::make_path(mipMaster.directoryMaster_.masterDir_,
						"resources", "samplesMeta.tab.txt"));
	}


	// set up scripts
	{
		MipAnalysisScriptsPars scriptPars;
		scriptPars.program = setUp.commands_.masterProgramRaw_;
		scriptPars.masterDir = mipMaster.directoryMaster_.masterDir_;
		scriptPars.scriptsDir = mipMaster.directoryMaster_.scriptsDir_;
		scriptPars.numThreads = pars.numThreads;
		scriptPars.mipServerName = mipServerName;
		scriptPars.includeExtraction = false;
		scriptPars.includeContamCorrection = !noContamCorrection;
		scriptPars.keepIntermediateFiles = pars.keepIntermediateFiles;
		scriptPars.allowableErrors = pars.allowableErrors;
		scriptPars.wiggleRoom = pars.wiggleRoom;
		scriptPars.minCaptureLength = pars.minCaptureLength;
		scriptPars.refDir = pars.refDir;
		scriptPars.extractionArgs = extractionArgs;
		scriptPars.barcodeCorrectionArgs = barcodeCorrectionArgs;
		scriptPars.contamCorrectionArgs = contamCorrectionArgs;
		scriptPars.clusteringArgs = clusteringArgs;
		scriptPars.popClusteringArgs = popClusteringArgs;
		writeMipAnalysisScripts(scriptPars);
	}

	if(runRest){
		std::stringstream cmdSs;
		cmdSs << njh::files::normalize(njh::files::make_path(mipMaster.directoryMaster_.scriptsDir_, "run_restOfAnalysis.sh")) << " " << mipServerName << std::endl;
		auto runLog = njh::sys::run(VecStr{cmdSs.str()});
		OutOptions restOfAnalysisRunLogOpts(njh::files::make_path(mipMaster.directoryMaster_.logsDir_, "run_restOfAnalysis_log.json"));
		OutputStream restOfAnalysisRunLogOut(restOfAnalysisRunLogOpts);
		restOfAnalysisRunLogOut << runLog.toJson() << std::endl;
		if(!runLog.success_){
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error, running the rest of the analysis failed, see "
					<< restOfAnalysisRunLogOpts.outName() << "\n";
			ss << runLog.stdErr_ << "\n";
			throw std::runtime_error{ss.str()};
		}
	}



	return 0;
}

int mipsterAnalysisRunner::mipSetup(const njh::progutils::CmdArgs & inputCommands) {
	extractFromRawParsMultiple pars;
	std::string mipServerName = "1";
	mipsterAnalysisSetUp setUp(inputCommands);
	setUp.setOption(mipServerName, "--mipServerNumber", "Name of the mip server (the legacy pipeline's viewer), e.g. 1");
	pars.infoFilesRequired = true;
	pars.logFileRequired = false;
	pars.logFilename = "initialSetUp";

	setUp.processMultipleDefaults(pars);
	setUp.setOption(pars.dir, "--dir", "Name of raw data directory", true);
	setUp.setOption(pars.refDir, "--refDir", "Directory with possible reference sequence to rename popUIDs to");
	setUp.setOption(pars.allowableErrors, "--allowableErrors", "Number of errors to allow in arms, used for both extraction and barcode correction");
	setUp.setOption(pars.wiggleRoom, "--wiggleRoom", "Amount of bases to allow the arms including barcode to be from the front of the read, used for both extraction and barcode correction");
	setUp.setOption(pars.minCaptureLength, "--minCaptureLength", "Minimum Capture Length cut off, captures below this will be thrown out, can be set for each mip individually in mip table");
	setUp.setOption(pars.keepIntermediateFiles, "--keepIntermediateFiles", "Keep the intermediate files of each step");
	std::string pipeline = "legacy";
	uint32_t familiesPerBatch = 64;
	std::string processSampleArgs;
	setUp.setOption(pipeline, "--pipeline", "Which pipeline to write scripts for: legacy (scripts/run_restOfAnalysis.sh, a directory per sample and mip) or slim (scripts/runAnalysis.sh, a few files per sample and a PMO)");
	setUp.setOption(familiesPerBatch, "--familiesPerBatch", "For the slim pipeline, the number of mip families population clustered together in a batch");
	setUp.setOption(processSampleArgs, "--processSampleArgs", "For the slim pipeline, extra arguments for mipProcessSample");
	bool noAutoSplitCuts = false;
	std::string splitCutArgs;
	setUp.setOption(noAutoSplitCuts, "--noAutoSplitCuts", "For the slim pipeline, don't pick the cut of each R1/R2 half from the reads (mipSplitCutLengths); halves without split_r1_length/split_r2_length in the arms table are cut to the read length");
	setUp.setOption(splitCutArgs, "--splitCutArgs", "For the slim pipeline, extra arguments for mipSplitCutLengths (e.g. --minHalfPass 0.8); give it quality options given in --processSampleArgs too");
	if ("legacy" != pipeline && "slim" != pipeline) {
		setUp.failed_ = true;
		setUp.addWarning("--pipeline should be legacy or slim, not " + pipeline);
	}
	bool noContamCorrection = false;
	std::string extractionArgs;
	std::string barcodeCorrectionArgs;
	std::string contamCorrectionArgs;
	std::string clusteringArgs;
	std::string popClusteringArgs;
	setUp.setOption(noContamCorrection, "--noContamCorrection", "Don't add the step that removes barcodes shared with other samples (mipCorrectForContamWithSameBarcodesMultiple) to run_restOfAnalysis.sh");
	setUp.setOption(extractionArgs, "--extractionArgs", "Extra arguments to add to the extraction step script (mipExtractByArmMultiple)");
	setUp.setOption(barcodeCorrectionArgs, "--barcodeCorrectionArgs", "Extra arguments to add to the barcode correction step script (mipBarcodeCorrectionMultiple)");
	setUp.setOption(contamCorrectionArgs, "--contamCorrectionArgs", "Extra arguments to add to the contamination correction step script (mipCorrectForContamWithSameBarcodesMultiple)");
	setUp.setOption(clusteringArgs, "--clusteringArgs", "Extra arguments to add to the clustering step script (mipClusteringMultiple)");
	setUp.setOption(popClusteringArgs, "--popClusteringArgs", "Extra arguments to add to the population clustering step script (mipPopulationClusteringMultiple)");
	//written into the scripts only when given, so the steps' own defaults apply otherwise
	double overLapErrorAllowed = pars.processPairPars_.errorAllowed_;
	bool setOverLapErrorAllowed = setUp.setOption(overLapErrorAllowed, "--overLapErrorAllowed", "The fraction of high quality mismatches allowed in the R1/R2 overlap when stitching, rounded down, so an overlap under 1/this bases can have none; passed to mipProcessSample (slim) or extraction (legacy)");
	uint32_t minimumBarcodeCutOff = collapse::SampleCollapseCollection::PreFilteringCutOffs{}.clusterSizeCutOff;
	bool setMinimumBarcodeCutOff = setUp.setOption(minimumBarcodeCutOff, "--minimumBarcodeCutOff", "The minimum number of barcodes (UMIs) a sample's haplotype needs to be kept; passed to population clustering (mipPopulationClusteringBatch or mipPopulationClusteringMultiple)");
	if (setOverLapErrorAllowed && (overLapErrorAllowed < 0 || overLapErrorAllowed >= 1)) {
		setUp.failed_ = true;
		setUp.addWarning(njh::pasteAsStr("--overLapErrorAllowed should be at least 0 and below 1, not ", overLapErrorAllowed));
	}
	ExpectedTargetsPars expectedPars;
	bool overwriteOverlapStatuses = false;
	uint32_t readLength = 0;
	uint32_t readTrim = 1;
	setUp.setOption(expectedPars.extractPars_.pars.genomeDir_, "--genomeDir",
			"Directory of genomes (fasta + bowtie2 index) to find each mip's capture in; the expected read pair overlaps are then set in pairOverlapStatusesAllowed (resources/expectedTargets/ has the details)");
	setUp.setOption(expectedPars.extractPars_.pars.primaryGenome_, "--primaryGenome", "With --genomeDir, the primary genome");
	setUp.setOption(expectedPars.extractPars_.selectedGenomesStr, "--selectedGenomes", "With --genomeDir, the genomes to use, separated by commas, all fastas in --genomeDir by default");
	setUp.setOption(overwriteOverlapStatuses, "--overwriteOverlapStatuses", "With --genomeDir, replace overlap statuses already in the arms table, otherwise only empty or NA cells are filled");
	setUp.setOption(readLength, "--readLength", "The read length, for --genomeDir and the R1/R2 halves of mips that can't be stitched; measured from the fastqs by default (the shortest if they differ, with a warning)");
	setUp.setOption(readTrim, "--readTrim", "With --genomeDir, bases trimmed off the end of each read before stitching (mipProcessSample --r1Trim/--r2Trim)");
	bool useBowtie2 = false;
	setUp.setOption(useBowtie2, "--useBowtie2", "With --genomeDir, find the arms with bowtie2 instead of blastn (blastn, the default, needs <genome>_blastdb databases next to the genomes and is much faster)");
	if (useBowtie2) {
		expectedPars.extractPars_.useBlast = false;
	}
	setUp.finishSetUp(std::cout);
	//check for required external programs

	//set up the mip analysis directory structure
	SetUpMaster mipMaster(pars.masterDir);
	mipMaster.setMipArmFnp(pars.mipArmsFileName);
	mipMaster.setMipsSampsNamesFnp(pars.mipsSamplesFile);
	mipMaster.loadMipsSampsInfo(pars.allowableErrors);
	mipMaster.setServerName(njh::pasteAsStr("mip", mipServerName));
	mipMaster.mips_->setAllMinCaptureLength(pars.minCaptureLength);
	mipMaster.mips_->setAllWiggleRoomInArm(pars.wiggleRoom);

	if (!pars.sampleMetaFnp.empty()) {
		mipMaster.setMetaData(pars.sampleMetaFnp);
	}
	mipMaster.createDirStructSkeleton();
	//write the arms (one table or several comma separated ones) as resources/mip_arm_id.tab.txt and use that from here on
	{
		auto combinedArmsFnp = njh::files::make_path(mipMaster.directoryMaster_.resourceDir_, "mip_arm_id.tab.txt");
		MipCollection::writeCombinedArmsTable(pars.mipArmsFileName, OutOptions(combinedArmsFnp));
		mipMaster.setMipArmFnp(combinedArmsFnp);
	}
	auto warnings = mipMaster.checkDirStruct();
	if (!warnings.empty()) {
		//the directory was just created by this run, remove it so the setup can be re-run after fixing the inputs
		njh::files::rmDirForceRetry(mipMaster.directoryMaster_.masterDir_);
		std::stringstream ss;
		ss
						<< "Error in directory structure, make sure you are in the correct analysis directory"
						<< std::endl;
		ss << "Following warnings;" << std::endl;
		ss << njh::conToStr(warnings, "\n") << std::endl;
		throw std::runtime_error { ss.str() };
	}

	pars.dir = njh::appendAsNeededRet(pars.dir.string(), "/");

	if(!bfs::exists(pars.dir)){
		njh::files::rmDirForceRetry(mipMaster.directoryMaster_.masterDir_);
		std::stringstream ss;
		ss << njh::bashCT::boldRed(pars.dir.string()) << " doesn't exist";
		throw std::runtime_error {ss.str()};
	}

	setUp.startARunLog(njh::files::make_path(mipMaster.directoryMaster_.logsDir_).string());

	auto files = njh::files::listAllFiles(pars.dir, false, {std::regex{R"(.*.fastq.gz)"}});
	if(setUp.pars_.debug_){
		std::cout << "Files: " << std::endl;
		printOutMapContents(files, "\t", std::cout);
	}

	std::map<std::string, std::vector<std::string>> readPairs;
	std::map<std::string, std::vector<std::string>> readPairsUnrecognized;
	std::vector<bfs::path> emptyFiles;
	//only normalize the directory, so symlinked fastqs keep their own (sample) names
	const auto inputDir = njh::files::normalize(pars.dir);
	const std::set<std::string> expectedSamples(mipMaster.names_->samples_.begin(), mipMaster.names_->samples_.end());
	VecStr notPairedNames;
	for (const auto &f: files) {
		auto filename = f.first.filename().string();
		if (njh::files::isFileEmpty(f.first)) {
			emptyFiles.emplace_back(f.first);
		} else {
			//named as SeekDeep names samples, e.g. Samp1 for Samp1_S2_L001_R1_001.fastq.gz or SRR123 for SRR123_1.fastq.gz
			const std::string sampName = pairedFastqSampleName(filename, expectedSamples);
			if (sampName.empty()) {
				notPairedNames.emplace_back(filename);
				continue;
			}
			if (njh::in(sampName, mipMaster.names_->samples_)) {
				readPairs[sampName].emplace_back(njh::files::make_path(inputDir, filename).string());
			} else {
				readPairsUnrecognized[sampName].emplace_back(njh::files::make_path(inputDir, filename).string());
			}
		}
	}
	auto keys = getVectorOfMapKeys(readPairs);
	njh::sort(keys);
	{
		VecStr samplesWithoutFiles;
		for (const auto & samp : mipMaster.names_->samples_) {
			if (!njh::in(samp, readPairs)) {
				samplesWithoutFiles.emplace_back(samp);
			}
		}
		if (!emptyFiles.empty()) {
			std::cerr << "Warning, skipping " << emptyFiles.size() << " empty file(s): " << njh::conToStr(emptyFiles, ", ") << std::endl;
		}
		if (!notPairedNames.empty()) {
			std::cerr << "Warning, skipping " << notPairedNames.size() << " fastq(s) whose names don't end in _R1/_R2 or _1/_2 (optionally then _001) .fastq.gz: "
					<< njh::conToStr(notPairedNames, ", ") << std::endl;
		}
		if (!readPairsUnrecognized.empty()) {
			std::cerr << "Warning, " << readPairsUnrecognized.size() << " sample name(s) from the fastq file names (the name without its illumina suffix, e.g. Samp1 for Samp1_S2_L001_R1_001.fastq.gz) aren't in "
					<< pars.mipsSamplesFile << " and won't be analyzed: " << njh::conToStr(getVectorOfMapKeys(readPairsUnrecognized), ", ")
					<< "; see resources/unrecognizedSampleInputFiles.tab.txt" << std::endl;
		}
		if (!samplesWithoutFiles.empty()) {
			std::cerr << "Warning, " << samplesWithoutFiles.size() << " sample(s) in " << pars.mipsSamplesFile
					<< " have no non-empty fastq files in " << inputDir << ": " << njh::conToStr(samplesWithoutFiles, ", ") << std::endl;
		}
		if (keys.empty()) {
			njh::files::rmDirForceRetry(mipMaster.directoryMaster_.masterDir_);
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error, found no non-empty fastq files in " << inputDir
					<< " for the samples in " << pars.mipsSamplesFile
					<< " (sample names are the file names without their illumina suffix, e.g. Samp1 for Samp1_S2_L001_R1_001.fastq.gz)" << "\n";
			throw std::runtime_error { ss.str() };
		}
	}

	{
		auto sampleInputFilesFilesOpts = OutOptions(njh::files::join(mipMaster.directoryMaster_.resourceDir_.string(), "sampleInputFiles.tab.txt"));
		OutputStream sampleInputFilesFilesOut(sampleInputFilesFilesOpts);
		sampleInputFilesFilesOut << "sample\tfiles" << std::endl;
		for (const auto &inputFnps: readPairs) {
			sampleInputFilesFilesOut << inputFnps.first << "\t"
															 << njh::conToStr(inputFnps.second, ",") << std::endl;
		}

		auto unrecognizedSampleInputFilesOpts = OutOptions(njh::files::join(mipMaster.directoryMaster_.resourceDir_.string(), "unrecognizedSampleInputFiles.tab.txt"));
		OutputStream unrecognizedSampleInputFilesOut(unrecognizedSampleInputFilesOpts);

		unrecognizedSampleInputFilesOut << "sample\tfiles" << std::endl;
		for (const auto &inputFnps: readPairsUnrecognized) {
			unrecognizedSampleInputFilesOut << inputFnps.first << "\t"
															 << njh::conToStr(inputFnps.second, ",") << std::endl;
		}
	}

	//the read length decides which mips can be stitched and how the R1/R2 halves of the ones that can't are cut, the same for every sample;
	//a mix of read lengths means sets sequenced differently, which should be separate projects
	uint32_t rawReadLength = readLength;
	{
		std::vector<bfs::path> fastqs;
		for (const auto & samp : keys) {
			for (const auto & f : readPairs.at(samp)) {
				fastqs.emplace_back(f);
			}
		}
		auto byLength = measureReadLengths(fastqs, 1000, pars.numThreads);
		byLength.erase(0);
		if (byLength.size() > 1) {
			std::cerr << "Warning: the fastqs have a mix of read lengths:" << std::endl;
			for (const auto & lenFiles : byLength) {
				VecStr names;
				for (const auto & f : lenFiles.second) {
					names.emplace_back(f.filename().string());
				}
				njh::sort(names);
				std::cerr << "  " << lenFiles.first << " bp: " << names.size() << " fastqs ("
						<< njh::conToStr(VecStr(names.begin(), names.begin() + std::min<size_t>(3, names.size())), ", ") << (names.size() > 3 ? ", ..." : "") << ")" << std::endl;
			}
			std::cerr << "The read length decides which mips can be stitched and how the halves of the ones that can't are cut, "
					<< "so sets sequenced with different read lengths should be analysed separately as different projects. Here the shortest reads are used." << std::endl;
		}
		if (0 == rawReadLength && !byLength.empty()) {
			rawReadLength = byLength.begin()->first;
		}
	}

	//expected read pair overlaps from the mips' captures in the genomes
	if (!expectedPars.extractPars_.pars.genomeDir_.empty()) {
		try {
			expectedPars.readLength_ = rawReadLength > readTrim ? rawReadLength - readTrim : 0;
			expectedPars.outDir_ = njh::files::make_path(mipMaster.directoryMaster_.resourceDir_, "expectedTargets");
			expectedPars.extractPars_.pars.numThreads_ = pars.numThreads;
			expectedPars.extractPars_.verbose_ = setUp.pars_.verbose_;
			auto expected = determineExpectedTargets(*mipMaster.mips_, expectedPars);
			const auto armsFnp = njh::files::make_path(mipMaster.directoryMaster_.resourceDir_, "mip_arm_id.tab.txt");
			const auto setCount = setOverlapStatusesInArmsTable(armsFnp, expected, overwriteOverlapStatuses);
			std::cout << "Expected read pair overlaps: read length " << rawReadLength << " (" << expectedPars.readLength_ << " after trimming), "
					<< expected.size() << " of " << mipMaster.mips_->getMipTars().size() << " mips found in the genomes, statuses set for " << setCount
					<< (overwriteOverlapStatuses ? "" : " (cells already in the arms table kept)") << std::endl;
		} catch (const std::exception & e) {
			njh::files::rmDirForceRetry(mipMaster.directoryMaster_.masterDir_);
			throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error working out the expected overlaps from --genomeDir ",
					expectedPars.extractPars_.pars.genomeDir_, ": ", e.what()) };
		}
	}

	//reload the arms as they'll be used (statuses from the genomes, R1/R2 halves of mips that can't be stitched)
	mipMaster.loadMipsSampsInfo(pars.allowableErrors);
	mipMaster.mips_->setAllMinCaptureLength(pars.minCaptureLength);
	mipMaster.mips_->setAllWiggleRoomInArm(pars.wiggleRoom);
	std::string splitArgs;
	uint32_t splitReadLength = 0;
	bool autoSplitCuts = false;
	if (!mipMaster.mips_->splitTargetsOf_.empty()) {
		splitReadLength = rawReadLength > readTrim ? rawReadLength - readTrim : rawReadLength;
		splitArgs = njh::pasteAsStr("--splitReadLength ", splitReadLength);
		//halves whose cut isn't fixed in the arms table
		uint32_t unfixed = 0;
		for (const auto & parent : mipMaster.mips_->splitTargetsOf_) {
			const auto & mip = mipMaster.mips_->mips_.at(parent.first);
			unfixed += (0 == mip.splitR1Length_ ? 1 : 0) + (0 == mip.splitR2Length_ ? 1 : 0);
		}
		autoSplitCuts = "slim" == pipeline && !noAutoSplitCuts && unfixed > 0;
		std::cout << mipMaster.mips_->splitTargetsOf_.size() << " mips can't be stitched (NoOverlap) and are analysed as R1 and R2 halves, "
				<< 2 * mipMaster.mips_->splitTargetsOf_.size() - unfixed << " halves with a cut in the arms table, the rest "
				<< (autoSplitCuts ? njh::pasteAsStr("cut where enough reads pass quality and before long homopolymers (mipSplitCutLengths in runAnalysis.sh, at most ", splitReadLength, " bases)")
						: njh::pasteAsStr("cut to ", splitReadLength, " bases")) << std::endl;
	}

	Json::Value logs;
	logs["mainCommand"] = setUp.commands_.commandLine_;
	std::mutex logsMut;



	//copy over resources;
	OutputStream allMipsSamplesFile(OutOptions(njh::files::join(mipMaster.directoryMaster_.resourceDir_.string(), "allMipsSamplesNames.tab.txt")));
	MipsSamplesNames goodSamples = *mipMaster.names_;
	goodSamples.setSamples(keys);
	goodSamples.write(allMipsSamplesFile);
	bfs::copy_file(pars.mipsSamplesFile,njh::files::join(mipMaster.directoryMaster_.resourceDir_.string(), "original_allMipsSamplesNames.tab.txt"));
	if ("legacy" == pipeline) {
		mipMaster.createPopClusMipDirs(pars.numThreads);
	}

	if (nullptr != mipMaster.meta_) {
		bfs::copy_file(mipMaster.meta_->groupingsFile_,
									 njh::files::make_path(mipMaster.directoryMaster_.masterDir_,
																				 "resources", "samplesMeta.tab.txt"));
	}
	// set up scripts
	std::string stitchArgs;
	if (setOverLapErrorAllowed) {
		stitchArgs = njh::pasteAsStr("--overLapErrorAllowed ", overLapErrorAllowed);
	}
	if (setMinimumBarcodeCutOff) {
		popClusteringArgs = njh::pasteAsStr("--minimumBarcodeCutOff ", minimumBarcodeCutOff, popClusteringArgs.empty() ? "" : " ", popClusteringArgs);
	}
	if ("slim" == pipeline) {
		MipSlimAnalysisScriptsPars scriptPars;
		scriptPars.program = setUp.commands_.masterProgramRaw_;
		scriptPars.masterDir = mipMaster.directoryMaster_.masterDir_;
		scriptPars.scriptsDir = mipMaster.directoryMaster_.scriptsDir_;
		scriptPars.numThreads = pars.numThreads;
		scriptPars.samples = keys;
		//a batch adds the split halves of its families itself, so they're left out here to stay in their parent's batch
		scriptPars.mipFamilies = mipMaster.mips_->removeSplitFamilies(mipMaster.getAllMipFamilies());
		scriptPars.familiesPerBatch = familiesPerBatch;
		scriptPars.noContamCorrection = noContamCorrection;
		scriptPars.allowableErrors = pars.allowableErrors;
		scriptPars.wiggleRoom = pars.wiggleRoom;
		scriptPars.minCaptureLength = pars.minCaptureLength;
		if (nullptr != mipMaster.meta_) {
			scriptPars.samplesMeta = njh::files::make_path(mipMaster.directoryMaster_.masterDir_, "resources", "samplesMeta.tab.txt");
		}
		if (!expectedPars.outDir_.empty()) {
			scriptPars.expectedTargets = njh::files::make_path(expectedPars.outDir_, "expectedTargets.tsv");
		}
		VecStr extraArgs;
		for (const auto & args : {splitArgs, stitchArgs, processSampleArgs, extractionArgs, barcodeCorrectionArgs}) {
			if (!args.empty()) {
				extraArgs.emplace_back(args);
			}
		}
		scriptPars.processSampleArgs = njh::conToStr(extraArgs, " ");
		scriptPars.autoSplitCuts = autoSplitCuts;
		scriptPars.splitReadLength = splitReadLength;
		scriptPars.splitCutArgs = splitCutArgs;
		scriptPars.contamCorrectionArgs = contamCorrectionArgs;
		scriptPars.clusteringArgs = clusteringArgs;
		scriptPars.popClusteringArgs = popClusteringArgs;
		writeMipSlimAnalysisScripts(scriptPars);
	} else {
		MipAnalysisScriptsPars scriptPars;
		scriptPars.program = setUp.commands_.masterProgramRaw_;
		scriptPars.masterDir = mipMaster.directoryMaster_.masterDir_;
		scriptPars.scriptsDir = mipMaster.directoryMaster_.scriptsDir_;
		scriptPars.numThreads = pars.numThreads;
		scriptPars.mipServerName = mipServerName;
		scriptPars.includeExtraction = true;
		scriptPars.includeContamCorrection = !noContamCorrection;
		scriptPars.keepIntermediateFiles = pars.keepIntermediateFiles;
		scriptPars.allowableErrors = pars.allowableErrors;
		scriptPars.wiggleRoom = pars.wiggleRoom;
		scriptPars.minCaptureLength = pars.minCaptureLength;
		scriptPars.refDir = pars.refDir;
		VecStr legacyExtractionArgs;
		for (const auto & args : {splitArgs, stitchArgs, extractionArgs}) {
			if (!args.empty()) {
				legacyExtractionArgs.emplace_back(args);
			}
		}
		scriptPars.extractionArgs = njh::conToStr(legacyExtractionArgs, " ");
		scriptPars.barcodeCorrectionArgs = barcodeCorrectionArgs;
		scriptPars.contamCorrectionArgs = contamCorrectionArgs;
		scriptPars.clusteringArgs = clusteringArgs;
		scriptPars.popClusteringArgs = popClusteringArgs;
		writeMipAnalysisScripts(scriptPars);
	}
	return 0;
}

int mipsterAnalysisRunner::mipExtractByArm(const njh::progutils::CmdArgs & inputCommands) {
	extractFromRawParsMultiple pars;
	std::string sample;
	int32_t stitchMatchScore = 2;
	int32_t stitchMismatchScore = -2;
	uint32_t stitchGapOpen = 10;
	uint32_t stitchGapExtend = 1;
	mipsterAnalysisSetUp setUp(inputCommands);

	setUp.setOption(stitchMatchScore, "--stitchMatchScore", "Match Score for stitching alignments");
	setUp.setOption(stitchMismatchScore, "--stitchMismatchScore", "Mismatch penalty for stitching alignments");
	setUp.setOption(stitchGapOpen, "--stitchGapOpen", "Gap opening penalty for stitching alignments, the penalty will be the negative value given here");
	setUp.setOption(stitchGapExtend, "--stitchGapExtend", "Gap extending penalty for stitching alignments, the penalty will be the negative value given here");

	setUp.setOption(sample, "--sample", "sample namee to run on", true);

	pars.infoFilesRequired = false;
	pars.logFileRequired = false;
	setUp.processDefaults(pars);
	pars.qFilPars_.checkingQFrac_ = true;
	setUp.setOption(pars.qFilPars_.qualWindow_, "--qualWindow",
									"Sliding Quality Window, format is WindowSize,WindowStep,Threshold");
	seqUtil::processQualityWindowString(pars.qFilPars_.qualWindow_, pars.qFilPars_.qualityWindowLength_,
																			pars.qFilPars_.qualityWindowStep_, pars.qFilPars_.qualityWindowThres_);
	setUp.setOption(pars.qFilPars_.qualCheck_, "--qualCheck", "Qual Check Level");
	setUp.setOption(pars.qFilPars_.qualCheckCutOff_, "--qualCheckCutOff",
									"Cut Off for fraction of bases above qual check of "
									+ estd::to_string(pars.qFilPars_.qualCheck_));
	if (setUp.commands_.hasFlagCaseInsenNoDash("-qualWindow")) {
		pars.qFilPars_.checkingQWindow = true;
		pars.qFilPars_.checkingQFrac_ = false;
	}
	pars.qFilPars_.trimAtQual_ = setUp.setOption(pars.qFilPars_.trimAtQualCutOff_, "--trimAtQual",
																							 "Trim Reads at first occurrence of quality score");
	setUp.setOption(pars.allowableErrors, "--allowableErrors",
									"Number of Errors To Allow in Arm");
	setUp.setOption(pars.smallFragmentLength, "--smallFragmentLength",
									"Length to consider a read to be small fragment and shouldn't be processed");
	setUp.setOption(pars.wiggleRoom, "--wiggleRoom",
									"Amount of bases to allow the arms including barcode to be from the front of the read");
	setUp.setOption(pars.minCaptureLength, "--minCaptureLength", "Minimum Capture Length cut off, captures below this will be thrown out, can be set for each mip individually in mip table");
	setUp.setOption(pars.noArmDimerCheck, "--noArmDimerCheck", "Don't look for arm dimers, pairs where an extension arm is followed (almost) directly by a ligation arm with no capture");
	setUp.setOption(pars.splitReadLength, "--splitReadLength", "For mips analysed as R1/R2 halves (NoOverlap in pairOverlapStatusesAllowed), the read length the halves are cut to, barcode and arm included; reads shorter than this fail that half");
	setUp.setOption(pars.armDimerAllowableErrors, "--armDimerAllowableErrors", "The most mismatches allowed in each arm when checking for arm dimers (both arms are in the high quality start of the reads); tandem repeats can look like an arm if this is high");
	setUp.setOption(pars.armDimerMaxInsert, "--armDimerMaxInsert", "The most bases between the extension arm and a ligation arm for a pair to count as an arm dimer");
	setUp.setOption(pars.armDimerMaxOverlap, "--armDimerMaxOverlap", "The most bases a ligation arm can start before the end of the extension arm (the arms overlap) for a pair to count as an arm dimer");
	setUp.setOption(pars.seqFileSuffix, "--seqFileSuffix", "The ending of the sequence append to sample name");
	setUp.setOption(pars.fileOpenLimit_, "--fileOpenLimit", "Number of file allowed to open by one process");
	setUp.setOption(pars.seqOutCacheLimit_, "--seqOutCacheLimit", "Seq Out Cache Limit when extracting");


	setUp.setOption(pars.processPairPars_.r1Trim_, "--r1Trim", "Number of Bases to trim off at the end of the r1 read");
	setUp.setOption(pars.processPairPars_.r2Trim_, "--r2Trim", "Number of Bases to trim off at the end of the r2 read");
	setUp.setOption(pars.processPairPars_.errorAllowed_, "--overLapErrorAllowed", "The fraction of high quality mismatches allowed in the R1/R2 overlap when stitching, rounded down, so an overlap under 1/this bases can have none (as SeekDeep's --overLapErrorAllowed)");

	setUp.setOption(pars.keepIntermediateFiles, "--keepIntermediateFiles", "Keep Intermediate Files");
	setUp.setOption(pars.writeOutInitialExtractedPairs, "--writeOutInitialExtractedPairs", "Write Out Initial Extracted Pairs");
	setUp.setOption(pars.writeOutFilteredReads, "--writeOutFilteredReads", "Write Out filtered Extracted reads");


	//split the open file limit among the threads, leaving one per thread for the input, and never below 4 per thread
	pars.fileOpenLimit_ = std::max<uint32_t>(4, (pars.fileOpenLimit_ > pars.numThreads ? pars.fileOpenLimit_ - pars.numThreads : 0) / pars.numThreads);
	setUp.pars_.gap_ = "5,1";
	setUp.pars_.gapRight_ = "0,0";
	setUp.pars_.gapLeft_ = "0,0";
	setUp.processAlignerDefualts();
	setUp.finishSetUp(std::cout);

	//check for required external programs

	//set up the mip analysis directory structure
	SetUpMaster mipMaster(pars.masterDir);
	mipMaster.setMipArmFnp(pars.mipArmsFileName);
	mipMaster.setMipsSampsNamesFnp(pars.mipsSamplesFile);
	mipMaster.loadMipsSampsInfo(pars.allowableErrors);

	mipMaster.mips_->setAllMinCaptureLength(pars.minCaptureLength);
	mipMaster.mips_->setAllWiggleRoomInArm(pars.wiggleRoom);


	auto warnings = mipMaster.checkDirStruct();
	if (!warnings.empty()) {
		std::stringstream ss;
		ss
						<< "Error in directory structure, make sure you are in the correct analysis directory"
						<< std::endl;
		ss << "Following warnings;" << std::endl;
		ss << njh::conToStr(warnings, "\n") << std::endl;
		throw std::runtime_error { ss.str() };
	}

	std::unordered_map<std::string, VecStr> readPairs;


	table sampleNameInputFiles(njh::files::join(mipMaster.directoryMaster_.resourceDir_.string(), "sampleInputFiles.tab.txt"), "\t", true);
	sampleNameInputFiles.checkForColumnsThrow(VecStr{"sample", "files"}, __PRETTY_FUNCTION__ );
	for(const auto & row : sampleNameInputFiles){
		if(njh::in(row[sampleNameInputFiles.getColPos("sample")], readPairs)){
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error " << "already have " << row[sampleNameInputFiles.getColPos("sample")]<< "\n";
			throw std::runtime_error{ss.str()};
		}
		readPairs[row[sampleNameInputFiles.getColPos("sample")]] = njh::tokenizeString(row[sampleNameInputFiles.getColPos("files")], ",");
	}

	auto keys = getVectorOfMapKeys(readPairs);
	njh::sort(keys);
	if(!njh::in(sample, keys)){
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error " << "no files found for sample: " << sample << "\n";
		ss << "options include: " << njh::conToStr(keys, ",") << "\n";
		throw std::runtime_error{ss.str()};
	}
	keys = {sample};
	VecStr samplesExtracted;

	njh::concurrent::LockableQueue<std::string> filesKeys(keys);
	Json::Value logs;
	logs["mainCommand"] = setUp.commands_.commandLine_;
	logs["qualityFilteringPars"] = pars.qFilPars_.toJson();
	std::mutex logsMut;

	uint64_t maxLen = pars.minCaptureLength * 2;
	concurrent::AlignerPool aligners(maxLen, setUp.pars_.gapInfo_,
																	 setUp.pars_.scoring_, pars.numThreads);
	aligners.initAligners();
	/*
	 * 	pars_.generalMatch_,
			pars_.generalMismatch_,
			pars_.degenScoring_,
			pars_.lessNScoring_,
			pars_.caseInsensitiveScoring_
	 */
	auto scoringForStitching = substituteMatrix::createScoreMatrix(
					stitchMatchScore,
					stitchMismatchScore,
					false,
					true,
					true);
	aligner alignerObjForStitching(maxLen, gapScoringParameters(stitchGapOpen,stitchGapExtend,0,0,0,0), scoringForStitching, false);
	alignerObjForStitching.qScorePars_.qualThresWindow_ = 0;
	concurrent::AlignerPool alignersForStitching(alignerObjForStitching, pars.numThreads);

	alignersForStitching.initAligners();
//	{
//		auto alignerObjForStitching = alignersForStitching.popAligner();
//		std::cout << alignerObjForStitching->parts_.gapScores_.toJson() << std::endl;
//
//	}

	VecStr failedSamples;
	const std::string outputDirectory = mipMaster.directoryMaster_.masterDir_.string();
	auto extractFiles = [&]() {
		std::string key;
		auto alignerObjForFamilyDet = aligners.popAligner();
		auto alignerObjForStitching = alignersForStitching.popAligner();
		while (filesKeys.getVal(key)) {
			Json::Value log;
			njh::stopWatch watch;
			bool success = false;
			ExtractSampleResult res;
			try {
				res = extractOneSample(key, readPairs.at(key), pars.dir, pars, mipMaster,
						*alignerObjForFamilyDet, *alignerObjForStitching, outputDirectory, true);
				success = true;
			} catch (std::exception & e) {
				log["error"] = e.what();
			}
			log["sample"] = key;
			log["time"] = watch.totalTime();
			log["success"] = njh::json::toJson(success);
			log["extracted"] = njh::json::toJson(res.extracted);
			for (const auto & w : res.warnings) {
				log["warnings"].append(w);
			}
			std::lock_guard<std::mutex> lock(logsMut);
			if (!success) {
				std::cerr << "Error extracting sample " << key << ": " << log["error"].asString() << std::endl;
				failedSamples.emplace_back(key);
			} else if (res.extracted) {
				samplesExtracted.emplace_back(key);
			}
			for (const auto & w : res.warnings) {
				std::cerr << "Warning for sample " << key << ": " << w << std::endl;
			}
			logs[key] = log;
		}
	};
	std::vector<std::thread> threads;
	for (uint32_t tNum = 0; tNum < pars.numThreads; ++tNum) {
		threads.emplace_back(extractFiles);
	}
	njh::concurrent::joinAllThreads(threads);
	if (!failedSamples.empty()) {
		njh::sort(failedSamples);
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error, extraction failed for " << failedSamples.size()
				<< " sample(s): " << njh::conToStr(failedSamples, ", ") << "; see the errors above and the extraction log" << "\n";
		throw std::runtime_error { ss.str() };
	}


	return 0;
}

int mipsterAnalysisRunner::mipExtractByArmMultiple(const njh::progutils::CmdArgs & inputCommands) {
	extractFromRawParsMultiple pars;

	int32_t stitchMatchScore = 2;
	int32_t stitchMismatchScore = -2;
	uint32_t stitchGapOpen = 10;
	uint32_t stitchGapExtend = 1;
	mipsterAnalysisSetUp setUp(inputCommands);

	setUp.setOption(stitchMatchScore, "--stitchMatchScore", "Match Score for stitching alignments");
	setUp.setOption(stitchMismatchScore, "--stitchMismatchScore", "Mismatch penalty for stitching alignments");
	setUp.setOption(stitchGapOpen, "--stitchGapOpen", "Gap opening penalty for stitching alignments, the penalty will be the negative value given here");
	setUp.setOption(stitchGapExtend, "--stitchGapExtend", "Gap extending penalty for stitching alignments, the penalty will be the negative value given here");


	pars.infoFilesRequired = false;
	pars.logFileRequired = false;
	pars.logFilename = "extractionLog";
	setUp.processMultipleDefaults(pars);

	pars.qFilPars_.checkingQFrac_ = true;
	setUp.setOption(pars.qFilPars_.qualWindow_, "--qualWindow",
						"Sliding Quality Window, format is WindowSize,WindowStep,Threshold");
	seqUtil::processQualityWindowString(pars.qFilPars_.qualWindow_, pars.qFilPars_.qualityWindowLength_,
																			pars.qFilPars_.qualityWindowStep_, pars.qFilPars_.qualityWindowThres_);
	setUp.setOption(pars.qFilPars_.qualCheck_, "--qualCheck", "Qual Check Level");
	setUp.setOption(pars.qFilPars_.qualCheckCutOff_, "--qualCheckCutOff",
						"Cut Off for fraction of bases above qual check of "
						+ estd::to_string(pars.qFilPars_.qualCheck_));
	if (setUp.commands_.hasFlagCaseInsenNoDash("-qualWindow")) {
		pars.qFilPars_.checkingQWindow = true;
		pars.qFilPars_.checkingQFrac_ = false;
	}
	pars.qFilPars_.trimAtQual_ = setUp.setOption(pars.qFilPars_.trimAtQualCutOff_, "--trimAtQual",
																				 "Trim Reads at first occurrence of quality score");
	setUp.setOption(pars.allowableErrors, "--allowableErrors",
						"Number of Errors To Allow in Arm");
	setUp.setOption(pars.smallFragmentLength, "--smallFragmentLength",
						"Length to consider a read to be small fragment and shouldn't be processed");
	setUp.setOption(pars.wiggleRoom, "--wiggleRoom",
						"Amount of bases to allow the arms including barcode to be from the front of the read");
	setUp.setOption(pars.minCaptureLength, "--minCaptureLength", "Minimum Capture Length cut off, captures below this will be thrown out, can be set for each mip individually in mip table");
	setUp.setOption(pars.noArmDimerCheck, "--noArmDimerCheck", "Don't look for arm dimers, pairs where an extension arm is followed (almost) directly by a ligation arm with no capture");
	setUp.setOption(pars.splitReadLength, "--splitReadLength", "For mips analysed as R1/R2 halves (NoOverlap in pairOverlapStatusesAllowed), the read length the halves are cut to, barcode and arm included; reads shorter than this fail that half");
	setUp.setOption(pars.armDimerAllowableErrors, "--armDimerAllowableErrors", "The most mismatches allowed in each arm when checking for arm dimers (both arms are in the high quality start of the reads); tandem repeats can look like an arm if this is high");
	setUp.setOption(pars.armDimerMaxInsert, "--armDimerMaxInsert", "The most bases between the extension arm and a ligation arm for a pair to count as an arm dimer");
	setUp.setOption(pars.armDimerMaxOverlap, "--armDimerMaxOverlap", "The most bases a ligation arm can start before the end of the extension arm (the arms overlap) for a pair to count as an arm dimer");
	setUp.setOption(pars.seqFileSuffix, "--seqFileSuffix", "The ending of the sequence append to sample name");
	setUp.setOption(pars.fileOpenLimit_, "--fileOpenLimit", "Number of file allowed to open by one process");
	setUp.setOption(pars.seqOutCacheLimit_, "--seqOutCacheLimit", "Seq Out Cache Limit when extracting");


	setUp.setOption(pars.processPairPars_.r1Trim_, "--r1Trim", "Number of Bases to trim off at the end of the r1 read");
	setUp.setOption(pars.processPairPars_.r2Trim_, "--r2Trim", "Number of Bases to trim off at the end of the r2 read");
	setUp.setOption(pars.processPairPars_.errorAllowed_, "--overLapErrorAllowed", "The fraction of high quality mismatches allowed in the R1/R2 overlap when stitching, rounded down, so an overlap under 1/this bases can have none (as SeekDeep's --overLapErrorAllowed)");

	setUp.setOption(pars.keepIntermediateFiles, "--keepIntermediateFiles", "Keep Intermediate Files");
	setUp.setOption(pars.writeOutInitialExtractedPairs, "--writeOutInitialExtractedPairs", "Write Out Initial Extracted Pairs");
	setUp.setOption(pars.writeOutFilteredReads, "--writeOutFilteredReads", "Write Out filtered Extracted reads");


	//split the open file limit among the threads, leaving one per thread for the input, and never below 4 per thread
	pars.fileOpenLimit_ = std::max<uint32_t>(4, (pars.fileOpenLimit_ > pars.numThreads ? pars.fileOpenLimit_ - pars.numThreads : 0) / pars.numThreads);
	setUp.pars_.gap_ = "5,1";
	setUp.pars_.gapRight_ = "0,0";
	setUp.pars_.gapLeft_ = "0,0";
	setUp.processAlignerDefualts();
	setUp.finishSetUp(std::cout);

	//check for required external programs

	//set up the mip analysis directory structure
	SetUpMaster mipMaster(pars.masterDir);
	mipMaster.setMipArmFnp(pars.mipArmsFileName);
	mipMaster.setMipsSampsNamesFnp(pars.mipsSamplesFile);
	mipMaster.loadMipsSampsInfo(pars.allowableErrors);
	mipMaster.mips_->setAllMinCaptureLength(pars.minCaptureLength);
	mipMaster.mips_->setAllWiggleRoomInArm(pars.wiggleRoom);


	auto warnings = mipMaster.checkDirStruct();
	if (!warnings.empty()) {
		std::stringstream ss;
		ss
						<< "Error in directory structure, make sure you are in the correct analysis directory"
						<< std::endl;
		ss << "Following warnings;" << std::endl;
		ss << njh::conToStr(warnings, "\n") << std::endl;
		throw std::runtime_error { ss.str() };
	}

	OutOptions logOutOpts(njh::files::make_path(mipMaster.directoryMaster_.logsDir_,
																							pars.logFilename), ".json");
	logOutOpts.overWriteFile_ = pars.overWriteLog;
	OutputStream logFile(logOutOpts);
	setUp.startARunLog(njh::files::make_path(mipMaster.directoryMaster_.logsDir_).string());

	std::unordered_map<std::string, VecStr> readPairs;


	table sampleNameInputFiles(njh::files::join(mipMaster.directoryMaster_.resourceDir_.string(), "sampleInputFiles.tab.txt"), "\t", true);
	sampleNameInputFiles.checkForColumnsThrow(VecStr{"sample", "files"}, __PRETTY_FUNCTION__ );
	for(const auto & row : sampleNameInputFiles){
		if(njh::in(row[sampleNameInputFiles.getColPos("sample")], readPairs)){
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error " << "already have " << row[sampleNameInputFiles.getColPos("sample")]<< "\n";
			throw std::runtime_error{ss.str()};
		}
		readPairs[row[sampleNameInputFiles.getColPos("sample")]] = njh::tokenizeString(row[sampleNameInputFiles.getColPos("files")], ",");
	}

	auto keys = getVectorOfMapKeys(readPairs);
	njh::sort(keys);

	VecStr samplesExtracted;

	njh::concurrent::LockableQueue<std::string> filesKeys(keys);
	Json::Value logs;
	logs["mainCommand"] = setUp.commands_.commandLine_;
	logs["qualityFilteringPars"] = pars.qFilPars_.toJson();
	std::mutex logsMut;

	uint64_t maxLen = pars.minCaptureLength * 2;
	concurrent::AlignerPool aligners(maxLen, setUp.pars_.gapInfo_,
																	 setUp.pars_.scoring_, pars.numThreads);
	aligners.initAligners();
	/*
	 * 	pars_.generalMatch_,
			pars_.generalMismatch_,
			pars_.degenScoring_,
			pars_.lessNScoring_,
			pars_.caseInsensitiveScoring_
	 */
	auto scoringForStitching = substituteMatrix::createScoreMatrix(
					stitchMatchScore,
					stitchMismatchScore,
					false,
					true,
					true);
	aligner alignerObjForStitching(maxLen, gapScoringParameters(stitchGapOpen,stitchGapExtend,0,0,0,0), scoringForStitching, false);
	alignerObjForStitching.qScorePars_.qualThresWindow_ = 0;
	concurrent::AlignerPool alignersForStitching(alignerObjForStitching, pars.numThreads);

	alignersForStitching.initAligners();
//	{
//		auto alignerObjForStitching = alignersForStitching.popAligner();
//		std::cout << alignerObjForStitching->parts_.gapScores_.toJson() << std::endl;
//
//	}

	VecStr failedSamples;
	const std::string outputDirectory = mipMaster.directoryMaster_.masterDir_.string();
	auto extractFiles = [&]() {
		std::string key;
		auto alignerObjForFamilyDet = aligners.popAligner();
		auto alignerObjForStitching = alignersForStitching.popAligner();
		while (filesKeys.getVal(key)) {
			Json::Value log;
			njh::stopWatch watch;
			bool success = false;
			ExtractSampleResult res;
			try {
				res = extractOneSample(key, readPairs.at(key), pars.dir, pars, mipMaster,
						*alignerObjForFamilyDet, *alignerObjForStitching, outputDirectory, true);
				success = true;
			} catch (std::exception & e) {
				log["error"] = e.what();
			}
			log["sample"] = key;
			log["time"] = watch.totalTime();
			log["success"] = njh::json::toJson(success);
			log["extracted"] = njh::json::toJson(res.extracted);
			for (const auto & w : res.warnings) {
				log["warnings"].append(w);
			}
			std::lock_guard<std::mutex> lock(logsMut);
			if (!success) {
				std::cerr << "Error extracting sample " << key << ": " << log["error"].asString() << std::endl;
				failedSamples.emplace_back(key);
			} else if (res.extracted) {
				samplesExtracted.emplace_back(key);
			}
			for (const auto & w : res.warnings) {
				std::cerr << "Warning for sample " << key << ": " << w << std::endl;
			}
			logs[key] = log;
		}
	};
	std::vector<std::thread> threads;
	for (uint32_t tNum = 0; tNum < pars.numThreads; ++tNum) {
		threads.emplace_back(extractFiles);
	}
	njh::concurrent::joinAllThreads(threads);
	logFile << logs << std::endl;

	njh::files::makeDirP(njh::files::MkdirPar(njh::files::join(mipMaster.directoryMaster_.resourceDir_.string(), "sampleExtractInfo")));
//	OutOptions outSamplesFoundOpts(njh::files::join(mipMaster.directoryMaster_.resourceDir_.string(),"sampleExtractInfo/outSamplesFound.tab.txt"));
//	outSamplesFoundOpts.overWriteFile_ = pars.overWriteDirs;
//	OutputStream outSamplesFoundFile(outSamplesFoundOpts);
//
//	OutOptions outSamplesEmptyOpts(njh::files::join(mipMaster.directoryMaster_.resourceDir_.string(),"sampleExtractInfo/outSamplesEmpty.tab.txt"));
//	outSamplesEmptyOpts.overWriteFile_ = pars.overWriteDirs;
//	OutputStream outSamplesEmptyfile(outSamplesEmptyOpts);

	OutOptions samplesExtractedOpts(njh::files::join(mipMaster.directoryMaster_.resourceDir_.string(),"sampleExtractInfo/samplesExtracted.tab.txt"));
	samplesExtractedOpts.overWriteFile_ = pars.overWriteDirs;
	OutputStream samplesExtractedFile(samplesExtractedOpts);
//
//	OutOptions emptyFilesOpts(njh::files::join(mipMaster.directoryMaster_.resourceDir_.string(),"sampleExtractInfo/emptyFiles.tab.txt"));
//	emptyFilesOpts.overWriteFile_ = pars.overWriteDirs;
//	OutputStream emptyFilesFiles(emptyFilesOpts);
//
//	OutOptions samplesMissingOpts(njh::files::join(mipMaster.directoryMaster_.resourceDir_.string(),"sampleExtractInfo/samplesMissing.tab.txt"));
//	samplesMissingOpts.overWriteFile_ = pars.overWriteDirs;
//	OutputStream samplesMissingFile(samplesMissingOpts);

//	auto allFoundSamps = samplesExtracted;
//	njh::sort(allFoundSamps);
	njh::sort(samplesExtracted);

	if(!samplesExtracted.empty()) samplesExtractedFile << njh::conToStr(samplesExtracted, "\n") << std::endl;
	if (!failedSamples.empty()) {
		njh::sort(failedSamples);
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error, extraction failed for " << failedSamples.size()
				<< " sample(s): " << njh::conToStr(failedSamples, ", ") << "; see the errors above and the extraction log" << "\n";
		throw std::runtime_error { ss.str() };
	}

	return 0;
}

//


}  // namespace njhseq
