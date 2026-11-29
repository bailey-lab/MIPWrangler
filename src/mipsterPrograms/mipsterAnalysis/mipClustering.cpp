/*
 * mipClustering.cpp
 *
 *  Created on: Feb 5, 2016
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


namespace njhseq {



void runClusteringForMipFamForSamp(const MipFamSamp &mipSampName,
		const SampleDirectoryMaster & sampDirMaster,
		const mipClusteringPars & pars,
		const SeqSetUpPars & seqPars,
		aligner & alignerObj,
		collapser collapserObj){
	SeqIOOptions options = SeqIOOptions::genFastqInGz(
			njh::files::join(
					VecStr { sampDirMaster.barCorDir_.string(), mipSampName.mipFam_,
							mipSampName.mipFam_ + "_all.fastq.gz" }));
	if (options.inExists()) {
		njh::stopWatch watch;
		SeqInput reader(options);
		reader.openIn();
		std::vector<std::shared_ptr<readObject>> allReads = reader.readAllReadsPtrs<
				readObject>();
		MipSampleClusters clustered;
		const auto alnCacheDir = pars.cacheAlignments ? njh::files::join(sampDirMaster.clusAlnCacheDir_.string(), mipSampName.mipFam_) : bfs::path("");
		if (clusterMipSampleReads(allReads, mipSampName, pars, seqPars, alignerObj, collapserObj, alnCacheDir, clustered)) {
			bfs::path mipFamilyDir = njh::files::makeDir(
					sampDirMaster.clusDir_.string(), njh::files::MkdirPar(mipSampName.mipFam_,
					pars.overWriteDirs));
			SeqIOOptions opts = SeqIOOptions::genFastqOutGz(
					njh::files::make_path(mipFamilyDir,  mipSampName.mipFam_).string() + "_clustered");
			if(pars.writeOutClusters){
				auto mipFamilyAllClustersDir = njh::files::makeDir(mipFamilyDir, njh::files::MkdirPar("allInputClusters"));
				for (const auto pos : iter::range(clustered.clusters_.size())) {
					SeqIOOptions outOpts = opts;
					outOpts.out_.outFilename_ = njh::files::make_path(mipFamilyAllClustersDir, clustered.clusters_[pos].seqBase_.name_);
					SeqOutput clusWriter(outOpts);
					clusWriter.openWrite(clustered.inputReads_[pos]);
				}
			}
			{
				std::vector<seqInfo> clusterSeqs;
				for (const auto & clus : clustered.clusters_) {
					clusterSeqs.emplace_back(clus.seqBase_);
				}
				OutputStream outInfoFile{OutOptions(njh::files::make_path(mipFamilyDir,"info.tab.txt"))};
				writeMipSampleClustersInfo(clusterSeqs, outInfoFile, true);
			}
			SeqOutput::write(clustered.clusters_, opts);
			if(pars.writeOutClusters){
				auto mipFamilyClustersDir = njh::files::makeDir(mipFamilyDir, njh::files::MkdirPar("clusters"));
				clusterVec::allWriteClustersInDir(clustered.clusters_, mipFamilyClustersDir.string(), opts);
			}
			OutputStream logfile(OutOptions(njh::files::make_path(mipFamilyDir, "log.txt")));
			logfile << "Ran on: " << njh::getCurrentDate() << std::endl;
			logfile << "Number of Alignments Done: " << clustered.alignmentsDone_ << "\n";
			logfile << "Run Length: " << watch.totalTimeFormatted(6) << std::endl;
		}
	}

	if (bfs::exists(options.firstName_.parent_path()) && !pars.keepIntermediateFiles) {
		removeIntermediateDir(options.firstName_.parent_path());
	}
}


int mipsterAnalysisRunner::mipClustering(
		const njh::progutils::CmdArgs & inputCommands) {
	mipsterAnalysisSetUp setUp(inputCommands);
	mipClusteringPars pars;
	setUp.setUpMipClustering(pars);
	//read in mip files
	MipCollection mips(pars.mipArmsFileName, pars.allowableErrors);
	MipsSamplesNames mipSamps(pars.mipsSamplesFile);
	if (!mipSamps.hasSample(pars.sampleName)) {
		std::stringstream ss;
		ss << "Error in : " << __PRETTY_FUNCTION__ << ", unrecognized sample name: "
				<< pars.sampleName << std::endl;
		throw std::runtime_error { ss.str() };
	}
	MipAnalysisDirectoryMaster directoryMaster(pars.masterDir);
	SampleDirectoryMaster sampDirMaster(directoryMaster,
			MipFamSamp("", pars.sampleName));
	//check for folder created by previous steps to see if we can run
	sampDirMaster.checkForExtractDirectoryThrow(pars.cacheAlignments);
	sampDirMaster.checkForBarCorDirectoryThrow(pars.cacheAlignments);
	//create folders neccessary for this sample
	sampDirMaster.ensureClusDirectoryExist(pars.cacheAlignments);
	//set up collapser
	collapser collapserObj = collapser(setUp.pars_.colOpts_);
	aligner alignerObj = aligner(800, setUp.pars_.gapInfo_, setUp.pars_.scoring_,
			KmerMaps(setUp.pars_.colOpts_.kmerOpts_.kLength_), setUp.pars_.qScorePars_,
			setUp.pars_.colOpts_.alignOpts_.countEndGaps_, setUp.pars_.colOpts_.iTOpts_.weighHomopolyer_);
	std::vector<bfs::path> allInfoFnps;
	for (const auto & mipFam : mips.mipFamilies_) {
		runClusteringForMipFamForSamp(MipFamSamp(mipFam, pars.sampleName),
				sampDirMaster, pars, setUp.pars_, alignerObj, collapserObj);
		auto infoFnp = sampDirMaster.getClusteredInfoFnp(mipFam);
		if(exists(infoFnp)){
			allInfoFnps.emplace_back(infoFnp);
		}
	}
	OutOptions allClusInfoOpts(njh::files::make_path(sampDirMaster.clusDir_, "allInfo.tab.txt"));
	allClusInfoOpts.overWriteFile_ = true;
	OutputStream allClusInfoFnp(allClusInfoOpts);
	table allClusInfo;
	for(const auto & fnp : allInfoFnps){
		if(allClusInfo.nRow() == 0 ){
			allClusInfo = table(fnp, "\t", true);
		}else{
			allClusInfo.rbind(table(fnp, "\t", true), false);
		}
	}
	allClusInfo.outPutContents(allClusInfoFnp, "\t");

	return 0;
}


int mipsterAnalysisRunner::mipClusteringMultiple(const njh::progutils::CmdArgs & inputCommands){
	mipsterAnalysisSetUp setUp(inputCommands);
	mipClusteringParsMultiple pars;
	setUp.setUpMipClusteringMultiple(pars);

	SetUpMaster mipMaster(pars.masterDir);
	mipMaster.setMipArmFnp(pars.mipArmsFileName);
	mipMaster.setMipsSampsNamesFnp(pars.mipsSamplesFile);
	mipMaster.loadMipsSampsInfo(pars.allowableErrors);
	auto warnings = mipMaster.checkDirStruct();
	if(!warnings.empty()){
		std::stringstream ss;
		ss << "Error in directory structure, make sure you are in the correct analysis directory" << std::endl;
		ss << "Following warnings;" << std::endl;
		ss << njh::conToStr(warnings, "\n") << std::endl;
		throw std::runtime_error{ss.str()};
	}

	Json::Value logInfo;
	std::ofstream logFile;
	openTextFile(logFile,
			njh::files::make_path(mipMaster.directoryMaster_.logsDir_, pars.logFilename), ".json",
			pars.overWriteLog, true);
	logInfo["date"] = getCurrentDate();
	logInfo["workingDir"] = inputCommands.workingDir_;
	logInfo["command"] = inputCommands.commandLine_;

	mipMaster.makeClusteringDirs(pars.cacheAlignments);


	//set up collapser
	collapser collapserObj = collapser(setUp.pars_.colOpts_);
	aligner alignerObj = aligner(800, setUp.pars_.gapInfo_, setUp.pars_.scoring_,
			KmerMaps(setUp.pars_.colOpts_.kmerOpts_.kLength_), setUp.pars_.qScorePars_,
			setUp.pars_.colOpts_.alignOpts_.countEndGaps_,
			setUp.pars_.colOpts_.iTOpts_.weighHomopolyer_);
	concurrent::AlignerPool alnPool(alignerObj, pars.numThreads);
	alnPool.initAligners();

	std::vector<MipFamSamp> allPairings = mipMaster.getPairsWithBarCor(pars.numThreads);
	if (allPairings.empty()) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error, found no barcode corrected reads for any sample and mip family in " << mipMaster.directoryMaster_.masterDir_ << ", run the barcode correction (mipBarcodeCorrectionMultiple) first" << "\n";
		throw std::runtime_error { ss.str() };
	}
	njh::concurrent::LockableQueue<MipFamSamp> pairQueue(allPairings);
	VecStr failedPairs;

	auto & pairingLog = logInfo["PerMipSample"];
	std::mutex logMut;
	auto runMipSamp = [&alnPool,&pairQueue,&pars,&setUp,&logMut,&pairingLog,&collapserObj,&failedPairs](const SetUpMaster & mipMaster){
		MipFamSamp mipSamp("", "");
		//std::cout << std::this_thread::get_id() << " " << __LINE__ << std::endl;

		auto curAlignerObj = alnPool.popAligner();
		Json::Value currrentPairingLog;
//		std::cout << std::this_thread::get_id() << " " << __LINE__ << std::endl;

		while(pairQueue.getVal(mipSamp)){
//			std::cout << std::this_thread::get_id() << " samp: " << mipSamp.samp_ << " mipFam: " << mipSamp.mipFam_  << __LINE__ << std::endl;
			njh::stopWatch watch;
			auto sampPars = pars.createForSample(mipSamp.samp_);
			auto & currentPair = currrentPairingLog[mipSamp.samp_ + "_" + mipSamp.mipFam_];
			try {
				SampleDirectoryMaster sampDirMaster(mipMaster.directoryMaster_, mipSamp);
				sampDirMaster.checkForClusDirectoryThrow(pars.cacheAlignments);
				runClusteringForMipFamForSamp(mipSamp, sampDirMaster, pars, setUp.pars_, *curAlignerObj, collapserObj);
			} catch (std::exception & e) {
				currentPair["error"] = e.what();
				std::lock_guard<std::mutex> logLock(logMut);
				std::cerr << "Error in clustering for sample " << mipSamp.samp_ << ", mip family " << mipSamp.mipFam_ << ": " << e.what() << std::endl;
				failedPairs.emplace_back(mipSamp.samp_ + ":" + mipSamp.mipFam_);
			}
			currentPair["sample"] = mipSamp.samp_;
			currentPair["mip"] = mipSamp.mipFam_;
			currentPair["runTime"] = watch.totalTimeFormatted(6);
//			std::cout << std::this_thread::get_id() << " samp: " << mipSamp.samp_ << " mipFam: " << mipSamp.mipFam_  << __LINE__ << std::endl;
		}
//		std::cout << std::this_thread::get_id() << " " << __LINE__ << std::endl;
		{
			std::lock_guard<std::mutex> logLock(logMut);
			pairingLog.append(currrentPairingLog);
		}
//		std::cout << std::this_thread::get_id() << " " << __LINE__ << std::endl;

	};

	std::vector<std::thread> threads;
	for(uint32_t t = 0; t < pars.numThreads; ++t){
		threads.emplace_back(std::thread(runMipSamp, std::cref(mipMaster)));
	}
	for(auto & t : threads){
		t.join();
	}

	for(const auto & sample : mipMaster.names_->samples_){
		std::vector<bfs::path> allInfoFnps;

		for (const auto & mipFam : mipMaster.getAllMipFamilies()) {
			SampleDirectoryMaster sampDirMaster(mipMaster.directoryMaster_, MipFamSamp(mipFam, sample));
			auto infoFnp = sampDirMaster.getClusteredInfoFnp(mipFam);
			if(exists(infoFnp)){
				allInfoFnps.emplace_back(infoFnp);
			}
		}
		SampleDirectoryMaster sampDirMaster(mipMaster.directoryMaster_, MipFamSamp("", sample));
		OutOptions allClusInfoOpts(njh::files::make_path(sampDirMaster.clusDir_, "allInfo.tab.txt"));
		allClusInfoOpts.overWriteFile_ = true;
		OutputStream allClusInfoFnp(allClusInfoOpts);
		table allClusInfo;
		for(const auto & fnp : allInfoFnps){
			if(allClusInfo.nRow() == 0 ){
				allClusInfo = table(fnp, "\t", true);
			}else{
				allClusInfo.rbind(table(fnp, "\t", true), false);
			}
		}
		allClusInfo.outPutContents(allClusInfoFnp, "\t");
	}

	logInfo["totalRunTime"] = setUp.timer_.totalTimeFormatted(6);
	logFile << logInfo;
	logFile.close();
	if (!failedPairs.empty()) {
		njh::sort(failedPairs);
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error, clustering (sample:mipFamily) failed for " << failedPairs.size()
				<< ": " << njh::conToStr(failedPairs, ", ") << "; see the errors above and the log in "
				<< mipMaster.directoryMaster_.logsDir_ << "\n";
		throw std::runtime_error { ss.str() };
	}
	return 0;
}


}
