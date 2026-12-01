/*
 * MipStage2.cpp
 *
 *  The steps after barcode correction for one mip family, on reads in memory.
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
#include "MipStage2.hpp"

namespace njhseq {

namespace {

std::vector<std::shared_ptr<readObject>> getBeginningClusters(
		const cluster & clus, std::vector<identicalCluster> & identicalClusters,
		const std::unordered_map<std::string, uint32_t> & idenToIndex) {
	std::vector<std::shared_ptr<readObject>> ret;
	for (const auto & read : clus.reads_) {
		auto identPosSearch = idenToIndex.find(read->getStubName(true));
		if (idenToIndex.end() == identPosSearch) {
			std::stringstream ss;
			ss << "Error in : " << __PRETTY_FUNCTION__
					<< ", could not find index for: " << read->seqBase_.name_
					<< " in " << clus.seqBase_.name_ << std::endl;
			throw std::runtime_error{ss.str()};
		} else {
			addOtherVec(ret,identicalClusters[identPosSearch->second].reads_);
		}
	}
	return ret;
}

std::vector<identicalCluster> collapseIdenticalReadsForBarCorrectedReads(
		const std::vector<std::shared_ptr<readObject>> &reads,
		const std::string &repQual){
	std::vector<identicalCluster> ret;
	uint32_t count = 0;
	for (const auto &read : reads) {
		if(!getSeqBase(read).on_){
			continue;
		}
		++count;
		if (count == 1) {
			ret.emplace_back(getSeqBase(read));
			continue;
		}
		bool foundMatch = false;
		for (auto &clusterIter : ret) {
			if (getSeqBase(read).seq_ == clusterIter.seqBase_.seq_) {
				clusterIter.addRead(getSeqBase(read));
				foundMatch = true;
				break;
			}
		}
		if (!foundMatch) {
			ret.emplace_back(getSeqBase(read));
		}
	}

	if ("median" == repQual || "mean" == repQual || "average" == repQual) {
		std::function<uint32_t(std::vector<uint32_t>&)> qualCalcFunc =
				[](std::vector<uint32_t> & quals) {
					return round(vectorMean(quals));
				};
		if ("median" == repQual) {
			qualCalcFunc = [](std::vector<uint32_t> & quals) {
				return round(vectorMedianRef(quals));
			};
		}
		for(auto & seq : ret){
			std::vector<uint32_t> readCountsPerReads;
			uint32_t readTotal = 0;
			for(const auto & subSeq : seq.reads_){
				MetaDataInName subSeqMeta(subSeq->seqBase_.name_);
				readCountsPerReads.emplace_back(subSeqMeta.getMeta<uint32_t>("readCnt"));
				readTotal+= readCountsPerReads.back();
			}
			for(const auto qualPos : iter::range(seq.seqBase_.qual_.size())){
				std::vector<uint32_t> quals;
				quals.reserve(readTotal);
				for(const auto subSeqPos : iter::range(seq.reads_.size())){
					addOtherVec(quals, std::vector<uint32_t>(readCountsPerReads[subSeqPos], seq.reads_[subSeqPos]->seqBase_.qual_[qualPos]));
				}
				seq.seqBase_.qual_[qualPos] = qualCalcFunc(quals);
			}
		}
	} else if (repQual == "bestSeq") {
		for(auto & seq : ret){
			std::vector<uint32_t> readCountsPerReads;
			std::vector<uint32_t> bestSeqPositions;
			uint32_t maxReadCount = 0;
			for(const auto subSeqPos : iter::range(seq.reads_.size())){
				const auto & subSeq = seq.reads_[subSeqPos];
				MetaDataInName subSeqMeta(subSeq->seqBase_.name_);
				readCountsPerReads.emplace_back(subSeqMeta.getMeta<uint32_t>("readCnt"));
				if(readCountsPerReads.back() > maxReadCount){
					maxReadCount = readCountsPerReads.back();
					bestSeqPositions.clear();
					bestSeqPositions.emplace_back(subSeqPos);
				}else if(maxReadCount == readCountsPerReads.back()){
					bestSeqPositions.emplace_back(subSeqPos);
				}
			}
			if(bestSeqPositions.size() == 1){
				seq.seqBase_.qual_ = seq.reads_[bestSeqPositions.front()]->seqBase_.qual_;
			}else{
				std::vector<std::shared_ptr<readObject>> bestSeqs;
				for(const auto & best : bestSeqPositions){
					bestSeqs.push_back(seq.reads_[best]);
				}
				readVec::allSetQualCheck(bestSeqs, 30);
				readVecSorter::sortByQualCheck(bestSeqs, true);
				seq.seqBase_.qual_ = bestSeqs.front()->seqBase_.qual_;
			}
		}
	} else if (repQual == "bestQual") {
		for(auto & seq : ret){
			std::vector<uint32_t> readCountsPerReads;
			uint32_t readTotal = 0;
			for(const auto & subSeq : seq.reads_){
				MetaDataInName subSeqMeta(subSeq->seqBase_.name_);
				readCountsPerReads.emplace_back(subSeqMeta.getMeta<uint32_t>("readCnt"));
				readTotal+= readCountsPerReads.back();
			}
			for(const auto qualPos : iter::range(seq.seqBase_.qual_.size())){
				std::vector<uint32_t> quals;
				quals.reserve(readTotal);
				for(const auto subSeqPos : iter::range(seq.reads_.size())){
					quals.emplace_back(seq.reads_[subSeqPos]->seqBase_.qual_[qualPos]);
				}
				seq.seqBase_.qual_[qualPos] = vectorMaximum(quals);
			}
		}
	} else {
		std::stringstream ss;
		ss << "Unrecognized qualRep: " << repQual << std::endl;
		ss << "Needs to be median, average, bestSeq, bestQual, or worst"
				<< std::endl;
		throw std::runtime_error { ss.str() };
	}
	readVec::allUpdateName(ret);
	return ret;
}

}  // namespace

std::vector<seqInfo> seqsFromFastqText(const std::string & fastq, const SeqIOOptions & opts) {
	SeqInput reader(opts);
	std::stringstream in(fastq);
	std::vector<seqInfo> ret;
	seqInfo seq;
	while (reader.readNextFastqStream(in, SangerQualOffset, seq, opts.processed_)) {
		ret.emplace_back(seq);
	}
	readVec::handelLowerCaseBases(ret, opts.lowerCaseBases_);
	if (opts.removeGaps_) {
		readVec::removeGapsFromReads(ret);
	}
	return ret;
}

std::vector<std::shared_ptr<readObject>> readObjectsFromFastqText(const std::string & fastq, const SeqIOOptions & opts) {
	SeqInput reader(opts);
	std::stringstream in(fastq);
	std::vector<std::shared_ptr<readObject>> ret;
	seqInfo seq;
	while (reader.readNextFastqStream(in, SangerQualOffset, seq, opts.processed_)) {
		ret.emplace_back(std::make_shared<readObject>(seq));
	}
	readVec::handelLowerCaseBases(ret, opts.lowerCaseBases_);
	if (opts.removeGaps_) {
		readVec::removeGapsFromReads(ret);
	}
	return ret;
}

VecStr MipContaminationCounts::header() {
	return VecStr { "umis", "reads", "sharedUmis", "sharedReads", "removedUmis", "removedReads" };
}

VecStr MipContaminationCounts::row() const {
	return toVecStr(umis_, reads_, sharedUmis_, sharedReads_, removedUmis_, removedReads_);
}

MipContaminationTally markContaminationBarcodes(const VecStr & mipTargets,
		std::map<std::string, std::vector<std::shared_ptr<readObject>>> & readsBySample, uint32_t readCutOff) {
	//key1 = samp, key2 = mip target, val = barcodes to remove
	std::unordered_map<std::string, std::unordered_map<std::string, VecStr>> barcodesToRemove;
	//sample -> target -> barcode counts, read from the reads' meta the way the barcode tables are written
	std::unordered_map<std::string, std::unordered_map<std::string, strCounter>> barCountsByTarget;
	for (auto & samp : readsBySample) {
		for (auto & read : samp.second) {
			MetaDataInName meta(read->seqBase_.name_);
			if (!meta.containsMeta("bar") || !meta.containsMeta("mipTar")) {
				std::stringstream ss;
				ss << "Error in " << __PRETTY_FUNCTION__
						<< ", error in parsing read for meta data: bar and mipTar" << std::endl;
				ss << "Current meta data is: "
						<< njh::conToStr(getVectorOfMapKeys(meta.meta_), ",") << std::endl;
				throw std::runtime_error { ss.str() };
			}
			barCountsByTarget[meta.getMeta("mipTar")][samp.first].increaseCountByString(meta.getMeta("bar"), meta.getMeta<uint32_t>("readCnt"));
		}
	}
	for (const auto & mipName : mipTargets) {
		auto tarSearch = barCountsByTarget.find(mipName);
		if (barCountsByTarget.end() == tarSearch) {
			continue;
		}
		auto & barCounts = tarSearch->second;
		std::unordered_map<std::string, VecStr> sharedBars;
		for (const auto & sampCount : barCounts) {
			for (const auto & bars : sampCount.second.counts_) {
				sharedBars[bars.first].emplace_back(sampCount.first);
			}
		}
		for (const auto & shared : sharedBars) {
			if (shared.second.size() > 1) {
				uint32_t bestCount = 0;
				VecStr bestSamp;
				for (const auto & samp : shared.second) {
					if (barCounts[samp].counts_[shared.first] > bestCount) {
						bestCount = barCounts[samp].counts_[shared.first];
						bestSamp = {samp};
					} else if (barCounts[samp].counts_[shared.first] == bestCount) {
						bestSamp.emplace_back(samp);
					}
				}
				VecStr samplesToRemove = shared.second;
				//if the best sample has no ties get rid of all others
				//if a tie for best remove from all samples
				if (bestSamp.size() == 1) {
					removeElement(samplesToRemove, bestSamp.front());
				}
				for (const auto & samp : samplesToRemove) {
					if (barCounts[samp].counts_[shared.first] <= readCutOff) {
						barcodesToRemove[samp][mipName].emplace_back(shared.first);
					}
				}
			}
		}
	}
	MipContaminationTally ret;
	for (const auto & tar : barCountsByTarget) {
		std::unordered_map<std::string, uint32_t> samplesPerBarcode;
		for (const auto & sampCount : tar.second) {
			for (const auto & bars : sampCount.second.counts_) {
				++samplesPerBarcode[bars.first];
			}
		}
		for (const auto & sampCount : tar.second) {
			auto & counts = ret[sampCount.first][tar.first];
			std::set<std::string> removed;
			if (auto sampRemove = barcodesToRemove.find(sampCount.first); barcodesToRemove.end() != sampRemove) {
				if (auto tarRemove = sampRemove->second.find(tar.first); sampRemove->second.end() != tarRemove) {
					removed.insert(tarRemove->second.begin(), tarRemove->second.end());
				}
			}
			for (const auto & bars : sampCount.second.counts_) {
				const auto barReads = static_cast<uint32_t>(bars.second);
				++counts.umis_;
				counts.reads_ += barReads;
				if (samplesPerBarcode[bars.first] > 1) {
					++counts.sharedUmis_;
					counts.sharedReads_ += barReads;
				}
				if (njh::in(bars.first, removed)) {
					++counts.removedUmis_;
					counts.removedReads_ += barReads;
				}
			}
		}
	}
	for (const auto & samps : barcodesToRemove) {
		for (auto & read : readsBySample.at(samps.first)) {
			read->processNameForMeta();
			bool remove = false;
			auto search = samps.second.find(read->getMeta("mipTar"));
			if (search != samps.second.end()) {
				remove = njh::in(read->getMeta("bar"), search->second);
			}
			read->addMeta("remove", remove, true);
			read->resetMetaInName();
		}
	}
	return ret;
}

std::string MipSampleClusters::fastqText() const {
	std::stringstream ss;
	for (const auto & clus : clusters_) {
		clus.seqBase_.outPutFastq(ss);
	}
	return ss.str();
}

bool clusterMipSampleReads(const std::vector<std::shared_ptr<readObject>> & allReads, const MipFamSamp & mipSampName,
		const mipClusteringPars & pars, const SeqSetUpPars & seqPars, aligner & alignerObj, collapser collapserObj,
		const bfs::path & alnCacheDir, MipSampleClusters & out) {
	out = MipSampleClusters{};
	//process reads and set on_ to false if they have remove set to true
	for (const auto & read : allReads) {
		read->processNameForMeta();
		if (read->containsMeta("remove") && "true" == read->getMeta("remove")) {
			read->seqBase_.on_ = false;
		}
	}
	//now to cluster these all the barcode corrected reads;
	auto identicalClusters = collapseIdenticalReadsForBarCorrectedReads(allReads, pars.qualRep);
	//now check to see if there are any reads to cluster
	//if all of them were contamination this should be zero
	if (identicalClusters.empty()) {
		return false;
	}
	alignerObj.resetAlnCache();
	if (!alnCacheDir.empty()) {
		alignerObj.processAlnInfoInputNoCheck(alnCacheDir.string(), seqPars.debug_);
	}
	alignerObj.numberOfAlingmentsDone_ = 0;
	std::unordered_map<std::string, uint32_t> idenToIndex;
	for (const auto iPos : iter::range(identicalClusters.size())) {
		idenToIndex[identicalClusters[iPos].getStubName(true)] = iPos;
	}
	std::vector<cluster> clusters = baseCluster::convertVectorToClusterVector<cluster>(identicalClusters);
	if (clusters.size() > 1) {
		if (clusters.size() > 10) {
			collapserObj.opts_.verboseOpts_.verbose_ = seqPars.verbose_;
		} else {
			collapserObj.opts_.verboseOpts_.verbose_ = false;
		}
		readVecSorter::sort(clusters);
		auto cutOff = processRunCutoff(collapserObj.opts_.kmerOpts_.runCutOffString_,
				readVec::getTotalReadCount(clusters));
		auto currentKMaps = indexKmers(clusters, collapserObj.opts_.kmerOpts_.kLength_, cutOff,
				collapserObj.opts_.kmerOpts_.kmersByPosition_, seqPars.expandKmerPos_,
				seqPars.expandKmerSize_);
		alignerObj.kMaps_ = currentKMaps;
		std::pair<std::vector<cluster>, std::vector<cluster>> clusSplit =
				readVecSplitter::splitVectorOnReadCount(clusters, 1);
		clusters = clusSplit.first;
		collapserObj.runFullClustering(clusters, pars.iterMap,
				pars.iterMap, alignerObj, "", seqPars.ioOptions_,
				seqPars.refIoOptions_, SnapShotsOpts(false, ""));
		addOtherVec(clusters, clusSplit.second);
		collapserObj.runFullClustering(clusters, pars.iterMap,
				pars.iterMap, alignerObj, "", seqPars.ioOptions_,
				seqPars.refIoOptions_, SnapShotsOpts(false, ""));
	}
	if (!alnCacheDir.empty()) {
		alignerObj.processAlnInfoOutputNoCheck(alnCacheDir.string(), seqPars.debug_);
	}
	renameReadNames(clusters, "[samp=" + mipSampName.samp_ + ";" + "mipFam=" + mipSampName.mipFam_ + "]",
			true, true, true);
	for (auto & clus : clusters) {
		auto begReads = getBeginningClusters(clus, identicalClusters, idenToIndex);
		uint32_t readAmount = 0;
		for (auto & read : begReads) {
			read->processNameForMeta();
			readAmount += read->getMeta<uint32_t>("readCnt");
		}
		clus.appendName("_R" + estd::to_string(readAmount));
		MetaDataInName meta(clus.seqBase_.name_);
		meta.addMeta("readCnt", readAmount, true);
		meta.addMeta("barcodeCnt", clus.seqBase_.cnt_, true);
		meta.resetMetaInName(clus.seqBase_.name_);
		out.inputReads_.emplace_back(std::move(begReads));
	}
	out.clusters_ = std::move(clusters);
	out.alignmentsDone_ = alignerObj.numberOfAlingmentsDone_;
	return true;
}

void writeMipSampleClustersInfo(const std::vector<seqInfo> & clusters, std::ostream & out, bool header, const std::string & prefix) {
	if (header) {
		out << "clusterName\tbarcodes\tbarcodeFraction\treads\treadsFraction" << std::endl;
	}
	uint32_t totalReads = 0;
	uint32_t barcodeTotal = 0;
	std::vector<double> barcodes;
	std::vector<uint32_t> reads;
	for (const auto & clus : clusters) {
		MetaDataInName meta(clus.name_);
		barcodes.emplace_back(meta.getMeta<double>("barcodeCnt"));
		reads.emplace_back(meta.getMeta<uint32_t>("readCnt"));
		barcodeTotal += barcodes.back();
		totalReads += reads.back();
	}
	for (const auto pos : iter::range(clusters.size())) {
		out << prefix << clusters[pos].name_
				<< "\t" << barcodes[pos]
				<< "\t" << barcodes[pos] / static_cast<double>(barcodeTotal)
				<< "\t" << reads[pos]
				<< "\t" << reads[pos] / static_cast<double>(totalReads)
				<< std::endl;
	}
}

uint64_t maxClusterLength(const std::vector<MipSampleClustersInput> & samples) {
	uint64_t maxSize = 0;
	for (const auto & samp : samples) {
		for (const auto & seq : samp.clusters_) {
			readVec::getMaxLength(seq, maxSize);
		}
	}
	return maxSize;
}

PopClusTabs popClusterMipFamily(const std::vector<MipSampleClustersInput> & samples,
		const mipPopulationClusteringPars & pars, const SeqSetUpPars & seqPars, aligner & alignerObj,
		collapse::SampleCollapseCollection & sampColl) {
	// reading expected sequences to compare to
	std::vector<readObject> expectedSeqs;
	if (!pars.refIoOptions.firstName_.empty()) {
		uint64_t maxSize = maxClusterLength(samples);
		expectedSeqs = SeqInput::getReferenceSeq(pars.refIoOptions, maxSize);
	}
	collapser collapserObj = collapser(seqPars.colOpts_);
	collapserObj.opts_.kmerOpts_.checkKmers_ = false;
	std::vector<sampleCluster> allSamples;
	for (const auto & sampInput : samples) {
		const auto & samp = sampInput.sample_;
		if (seqPars.verbose_) {
			std::cout << "Starting: " << samp << std::endl;
		}
		std::unordered_map<std::string, collapse::SampleCollapseCollection::RepSeqs> inputSeqs;
		inputSeqs.emplace(samp, collapse::SampleCollapseCollection::RepSeqs(samp, sampInput.clusters_, false));
		sampColl.setUpSample(samp, inputSeqs, alignerObj, collapserObj, seqPars.chiOpts_);
		//exclude clusters that don't have the necessary replicate number
		//defaults to the number of input replicates if none supplied
		if (0 != pars.runsRequired) {
			sampColl.sampleCollapses_[samp]->excludeBySampNum(pars.runsRequired, false);
		} else {
			sampColl.sampleCollapses_[samp]->excludeBySampNum(
					sampColl.sampleCollapses_[samp]->input_.info_.infos_.size(), false);
		}
		if (!expectedSeqs.empty()) {
			bool oldWeighHomopolymers = alignerObj.weighHomopolymers_;
			alignerObj.weighHomopolymers_ = false;
			sampColl.sampleCollapses_[samp]->collapsed_.checkAgainstExpected(
					expectedSeqs, alignerObj, false);
			alignerObj.weighHomopolymers_ = oldWeighHomopolymers;
		}
		for (auto & clus : sampColl.sampleCollapses_[samp]->collapsed_.clusters_) {
			updateNameWithBarinfo(clus);
		}
		for (auto & clus : sampColl.sampleCollapses_[samp]->excluded_.clusters_) {
			updateNameWithBarinfo(clus);
		}
		if (!pars.keepChimeras) {
			sampColl.sampleCollapses_[samp]->excludeChimeras(false);
		}
		sampColl.sampleCollapses_[samp]->excludeFraction(pars.fracCutoff, true);
		std::string sortBy = "fraction";
		addOtherVec(allSamples, sampColl.sampleCollapses_[samp]->createOutput(false, sortBy));
		sampColl.dumpSample(samp);
		if (seqPars.verbose_) {
			std::cout << "Ending: " << samp << std::endl;
		}
	}
	if (allSamples.empty()) {
		return PopClusTabs{};
	}
	if (seqPars.verbose_) {
		std::cout << njh::bashCT::boldGreen("Pop Clustering") << std::endl;
	}
	sampColl.doPopulationClustering(allSamples, alignerObj, collapserObj, pars.popIteratorMap);
	if (seqPars.verbose_) {
		std::cout << "Ref file for " << pars.mipName << ": " << pars.previousPopFilename << std::endl;
	}
	if (!pars.previousPopFilename.empty()) {
		sampColl.addRefMetaToName(getSeqs<readObject>(pars.previousPopFilename.string()), pars.previousPopErrors);
	}
	//written and read back so the population is the same as when it's loaded from a previous run
	sampColl.dumpPopulation(false);
	if (seqPars.verbose_) {
		std::cout << njh::bashCT::boldBlack("Printing info...") << std::endl;
	}
	auto tabs = printMipSampleCollapseInfo(sampColl, true, pars.mipName);
	if (!sampColl.popCollapse_) {
		sampColl.loadInPreviousPop();
	}
	return tabs;
}

}  // namespace njhseq
