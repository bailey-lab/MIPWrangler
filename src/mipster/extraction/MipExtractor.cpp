/*
 * MipExtractor.cpp
 *
 *  Created on: Sep 9, 2017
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

#include "MipExtractor.hpp"
#include "ArmDimerDetector.hpp"
#include "mipster/info.h"
#include "mipster/mipUtils/MipNameSorter.hpp"

#include <SeekDeep/objects/IlluminaUtils/PairedReadProcessor.hpp>

namespace njhseq {


MipExtractor::MipExtractor(){};
MipExtractor::MipExtractor(bool verbose): verbose_(verbose){};


MipExtractor::SplitHalfLayout MipExtractor::splitHalfLayout(const PairedRead & seq, const Mip & parent) {
	SplitHalfLayout ret;
	const auto extPositions = parent.getPossibleExtArmPos(seq.seqBase_);
	if (extPositions.empty()) {
		return ret;
	}
	const auto ligPositions = parent.getPossibleLigArmPos(seq.mateSeqBase_);
	if (ligPositions.empty()) {
		return ret;
	}
	ret.found_ = true;
	ret.armEnd_ = extPositions.front().pos_ + parent.extentionArmMotObj_.size();
	ret.ligStart_ = ligPositions.front().pos_;
	ret.ligEnd_ = std::min<size_t>(len(seq.mateSeqBase_), ret.ligStart_ + parent.ligationArmMotObj_.size() + parent.ligBarcodeLen_);
	return ret;
}

bool MipExtractor::splitHalfPart(const PairedRead & seq, const Mip & parent, const SplitHalfLayout & layout,
		uint32_t readNum, uint32_t cut, size_t & partStart, size_t & partLen) {
	const uint32_t usedByArms = 1 == readNum ? parent.extBarcodeLen_ + parent.extentionArmMotObj_.size() : parent.ligBarcodeLen_ + parent.ligationArmMotObj_.size();
	partLen = cut > usedByArms ? cut - usedByArms : 0;
	const bool longEnough = 1 == readNum ? layout.armEnd_ + partLen <= len(seq.seqBase_) : partLen <= layout.ligStart_;
	if (0 == partLen || !longEnough) {
		return false;
	}
	partStart = 1 == readNum ? layout.armEnd_ : layout.ligStart_ - partLen;
	return true;
}

void MipExtractor::findPossibleArms(const PairedRead & seq, const std::vector<const Mip *> & targetMips,
		PossibleArms & possibleArms, PossibleExtArms & possibleExtArms) {
	possibleArms.clear();
	possibleExtArms.clear();
	for (const auto * mipPtr : targetMips) {
		const auto & mip = *mipPtr;
		if (!mip.hasPossibleExtArm(seq.seqBase_.seq_)) {
			continue;
		}
		auto armPosMotif = mip.getPossibleExtArmPos(seq.seqBase_);
		if (!armPosMotif.empty()) {
			possibleExtArms.emplace(mip.name_, armPosMotif);
			auto ligArmPosMotif = mip.getPossibleLigArmPos(seq.mateSeqBase_);
			if(!ligArmPosMotif.empty()){
				possibleArms.emplace(mip.name_, std::make_pair(armPosMotif, ligArmPosMotif));
			}
		}
	}
}

std::pair<uint32_t, uint32_t> MipExtractor::bestArmScores(const PossibleArms::mapped_type & possible) {
	uint32_t bestExtScore = 0;
	uint32_t bestLigScore = 0;
	for(const auto & ext : possible.first){
		bestExtScore = std::max(bestExtScore, ext.score_);
	}
	for(const auto & lig : possible.second){
		bestLigScore = std::max(bestLigScore, lig.score_);
	}
	return std::make_pair(bestExtScore, bestLigScore);
}

VecStr MipExtractor::bestArmMatches(const PossibleArms & possibleArms) {
	uint32_t bestScore = 0;
	VecStr bestMips;
	for(const auto & possible : possibleArms){
		auto scores = bestArmScores(possible.second);
		uint32_t currentScore = scores.first + scores.second;
		if (currentScore > bestScore) {
			bestScore = currentScore;
			bestMips.clear();
			bestMips.emplace_back(possible.first);
		} else if (0 != currentScore && currentScore == bestScore) {
			bestMips.emplace_back(possible.first);
		}
	}
	return bestMips;
}

namespace {

/**@brief stitch a pair that was assigned to mip and run the quality checks on the stitched read
 *
 * Failed reads get meta data added to their names saying why they failed, passed reads get their barcodes added
 */
MipExtractor::AssignedPairOutcome processAssignedPair(PairedRead & seq, const Mip & mip,
		PairedReadProcessor & pProcessor,
		PairedReadProcessor::ProcessedResultsCounts & counts,
		aligner & alignerObjForStitching, const QualFilteringPars & qFilPars) {
	MipExtractor::AssignedPairOutcome ret;
	++counts.total;
	auto stitchedRes = pProcessor.processPairedEnd(seq, counts, alignerObjForStitching);
	ret.status_ = stitchedRes.status_;
	//no overlap (allowed or not) leaves nothing stitched, these mips need the R1/R2 split analysis
	if (njh::notIn(stitchedRes.status_, mip.allowableStatuses) || nullptr == stitchedRes.combinedSeq_) {
		ret.eCase_ = SinlgeMipExtractInfo::extractCase::BADSTITCH;
		ret.stitchFailed_ = true;
		MetaDataInName failedStitchingMeta;
		failedStitchingMeta.addMeta("failedStitchCase", PairedReadProcessor::getOverlapStatusStr(stitchedRes.status_));
		seq.seqBase_.name_.append(failedStitchingMeta.createMetaName());
		seq.mateSeqBase_.name_.append(failedStitchingMeta.createMetaName());
		return ret;
	}
	ret.stitched_ = stitchedRes.combinedSeq_;
	if (mip.getPossibleExtArmPos(*ret.stitched_).empty()) {
		MetaDataInName failedQcMeta;
		failedQcMeta.addMeta("failed", "ArmsNoLongerMatch");
		ret.stitched_->name_.append(failedQcMeta.createMetaName());
		ret.eCase_ = SinlgeMipExtractInfo::extractCase::BADSTITCH;
		ret.armsNoLongerMatch_ = true;
		return ret;
	}
	ret.eCase_ = mip.checkRead(*ret.stitched_, qFilPars);
	const auto failedQaulifierName = MipExtractionStats::getNameForCase(ret.eCase_);
	if (!failedQaulifierName.empty()) {
		MetaDataInName failedQcMeta;
		failedQcMeta.addMeta("failed", '_' == failedQaulifierName.front() ? failedQaulifierName.substr(1) : failedQaulifierName);
		ret.stitched_->name_.append(failedQcMeta.createMetaName());
		return ret;
	}
	BarcodeInfo barInfo = mip.determineExtBarcode(*ret.stitched_);
	mip.determineLigBarcode(*ret.stitched_, barInfo);
	MetaDataInName barMeta;
	barMeta.addMeta("extBar", barInfo.extBar_);
	if (!barInfo.ligBar_.empty()) {
		barMeta.addMeta("ligBar", barInfo.ligBar_);
	}
	barMeta.addMeta("fullBar_", barInfo.fullBar_);
	ret.stitched_->name_.append(barMeta.createMetaName());
	ret.passed_ = true;
	return ret;
}

/**@brief Make one half (R1 or R2) of a pair of a mip that can't be stitched, as a read laid out like a stitched one
 *
 * The extension barcode and arm come from R1 and the ligation arm and barcode from R2 (as the mate, reverse
 * complemented), so the barcodes and arm trimming work as for stitched reads. In between goes a fixed length
 * stretch: R1 right after the extension arm, or R2 right before the ligation arm, so every read of the half covers
 * the same bases. The halves then get the same quality checks as stitched reads.
 */
struct SplitHalf {
	SinlgeMipExtractInfo::extractCase eCase_{SinlgeMipExtractInfo::extractCase::NONE};
	std::shared_ptr<seqInfo> read_; //!< nullptr when the half couldn't be made
	bool passed_ = false;
};

SplitHalf makeSplitHalf(const PairedRead & seq, const Mip & parent, const Mip & half, uint32_t readNum,
		uint32_t splitReadLength, const QualFilteringPars & qFilPars) {
	SplitHalf ret;
	const auto & r1 = seq.seqBase_;
	const auto & mate = seq.mateSeqBase_;
	const auto layout = MipExtractor::splitHalfLayout(seq, parent);
	if (!layout.found_) {
		ret.eCase_ = SinlgeMipExtractInfo::extractCase::BADREVERSE;
		return ret;
	}
	size_t partStart = 0;
	size_t partLen = 0;
	if (!MipExtractor::splitHalfPart(seq, parent, layout, readNum, parent.splitCut(readNum, splitReadLength), partStart, partLen)) {
		ret.eCase_ = SinlgeMipExtractInfo::extractCase::MINLENBAD;
		return ret;
	}
	const size_t armEnd = layout.armEnd_;
	const size_t ligStart = layout.ligStart_;
	const size_t ligEnd = layout.ligEnd_;
	const auto & partSource = 1 == readNum ? r1 : mate;
	std::string bases = r1.seq_.substr(0, armEnd) + partSource.seq_.substr(partStart, partLen) + mate.seq_.substr(ligStart, ligEnd - ligStart);
	std::vector<uint8_t> quals(r1.qual_.begin(), r1.qual_.begin() + armEnd);
	quals.insert(quals.end(), partSource.qual_.begin() + partStart, partSource.qual_.begin() + partStart + partLen);
	quals.insert(quals.end(), mate.qual_.begin() + ligStart, mate.qual_.begin() + ligEnd);
	ret.read_ = std::make_shared<seqInfo>(r1.name_, bases, quals);
	ret.eCase_ = half.checkRead(*ret.read_, qFilPars);
	const auto failedQaulifierName = MipExtractionStats::getNameForCase(ret.eCase_);
	if (!failedQaulifierName.empty()) {
		MetaDataInName failedQcMeta;
		failedQcMeta.addMeta("failed", '_' == failedQaulifierName.front() ? failedQaulifierName.substr(1) : failedQaulifierName);
		ret.read_->name_.append(failedQcMeta.createMetaName());
		return ret;
	}
	BarcodeInfo barInfo = half.determineExtBarcode(*ret.read_);
	half.determineLigBarcode(*ret.read_, barInfo);
	MetaDataInName barMeta;
	barMeta.addMeta("extBar", barInfo.extBar_);
	if (!barInfo.ligBar_.empty()) {
		barMeta.addMeta("ligBar", barInfo.ligBar_);
	}
	barMeta.addMeta("fullBar_", barInfo.fullBar_);
	ret.read_->name_.append(barMeta.createMetaName());
	ret.passed_ = true;
	return ret;
}

/**@brief The legacy outputs, a fastq per mip target in the sample's extraction directory plus the filtered off reads
 *
 */
class LegacyFileSink : public MipExtractor::StitchedReadSink {
public:
	LegacyFileSink(const std::vector<SeqIOOptions> & sampleIOOpts,
			const SampleDirectoryMaster & sampDirMaster, const VecStr & allMipTargets,
			const mipIllumArmExtractionPars & pars) :
			pars_(pars) {
		bfs::path filteredOffDir = njh::files::makeDir(sampDirMaster.extractDir_.string(), njh::files::MkdirPar("filteredOff"));
		mipOuts_.setOpenLimit(pars.fileOpenLimit_/2);
		mipOuts_.setCacheLimit(pars.seqOutCacheLimit_);
		mipStitchedOuts_.setOpenLimit(pars.fileOpenLimit_/2);
		mipStitchedOuts_.setCacheLimit(pars.seqOutCacheLimit_);
		mipOuts_.addReader("indeterminate",
				SeqIOOptions(njh::files::make_path(filteredOffDir, "indeterminate").string(),  sampleIOOpts.front().outFormat_, sampleIOOpts.front().out_));
		mipOuts_.addReader("unmatchedReads",
				SeqIOOptions(njh::files::make_path(filteredOffDir, "unmatchedReads").string(), sampleIOOpts.front().outFormat_, sampleIOOpts.front().out_));
		mipOuts_.addReader("smallFragment",
				SeqIOOptions(njh::files::make_path(filteredOffDir, "smallFragment").string(),  sampleIOOpts.front().outFormat_, sampleIOOpts.front().out_));
		auto forStitchedOut = sampleIOOpts.front().out_;
		forStitchedOut.outExtention_ = ".fastq.gz";
		for (const auto & mip : allMipTargets) {
			bfs::path mipDirectory = njh::files::makeDir(sampDirMaster.extractDir_.string(), njh::files::MkdirPar(mip));
			mipOuts_.addReader(mip,
					SeqIOOptions(njh::files::make_path(sampDirMaster.extractDir_.string(), mip, mip),
							sampleIOOpts.front().outFormat_, sampleIOOpts.front().out_));
			mipOuts_.addReader(mip + "_filteredOff",
					SeqIOOptions(njh::files::make_path(mipDirectory, mip + "_filteredOff" ),
							sampleIOOpts.front().outFormat_, sampleIOOpts.front().out_) );
			if(pars.writeOutInitialExtractedPairs){
				mipOuts_.addReader(mip + "_initial",
						SeqIOOptions(njh::files::make_path(mipDirectory, mip + "_initial" ),
								sampleIOOpts.front().outFormat_, sampleIOOpts.front().out_) );
			}
			mipStitchedOuts_.addReader(mip,
					SeqIOOptions(njh::files::make_path(sampDirMaster.extractDir_.string(), mip, mip),
							SeqIOOptions::outFormats::FASTQGZ, forStitchedOut));
			mipStitchedOuts_.addReader(mip + "_filteredOff",
					SeqIOOptions(njh::files::make_path(mipDirectory, mip + "_filteredOff" ),
							SeqIOOptions::outFormats::FASTQGZ, forStitchedOut) );
		}
	}

	void unmatched(const PairedRead & seq) override {
		mipOuts_.add("unmatchedReads", seq);
	}
	void indeterminate(const PairedRead & seq) override {
		if(pars_.writeOutFilteredReads){
			mipOuts_.add("indeterminate", seq);
		}
	}
	void initialPair(const std::string & mipName, const PairedRead & seq) override {
		if(pars_.writeOutInitialExtractedPairs){
			mipOuts_.add(mipName + "_initial", seq);
		}
	}
	void failedStitch(const std::string & mipName, const PairedRead & seq) override {
		if(pars_.writeOutFilteredReads){
			mipOuts_.add(mipName + "_filteredOff", seq);
		}
	}
	void stitched(const std::string & mipName, const seqInfo & read, bool passed) override {
		if(passed){
			mipStitchedOuts_.add(mipName, read);
		}else if(pars_.writeOutFilteredReads){
			mipStitchedOuts_.add(mipName + "_filteredOff", read);
		}
	}
	void close() {
		mipOuts_.closeOutAll();
		mipStitchedOuts_.closeOutAll();
	}
private:
	const mipIllumArmExtractionPars & pars_;
	MultiSeqOutCache<PairedRead> mipOuts_;
	MultiSeqOutCache<seqInfo> mipStitchedOuts_;
};

}  // namespace

MipExtractor::AssignedPairOutcome MipExtractor::stitchAssignedPair(PairedRead & seq, const Mip & mip,
		PairedReadProcessor & pProcessor,
		PairedReadProcessor::ProcessedResultsCounts & counts,
		aligner & alignerObjForStitching, const QualFilteringPars & qFilPars) {
	return processAssignedPair(seq, mip, pProcessor, counts, alignerObjForStitching, qFilPars);
}


MipExtractor::StitchExtractionResults MipExtractor::extractStitchToSink(
		const std::vector<SeqIOOptions> & sampleIOOpts,
		const MipCollection & mips,
		const VecStr & allMipTargets,
		aligner & alignerObjForFamilyDet,
		aligner & alignerObjForStitching,
		const mipIllumArmExtractionPars & pars,
		StitchedReadSink & sink) {
	StitchExtractionResults ret(pars.sampleName);
	PairedReadProcessor pProcessor(pars.processPairPars_);
	ret.stats_.minCaptureLength_ = pars.minCaptureLength;
	if (pars.qFilPars_.checkingQFrac_) {
		ret.stats_.qualCheckStr = "failed_q"
				+ estd::to_string(pars.qFilPars_.qualCheck_) + "<"
				+ estd::to_string(pars.qFilPars_.qualCheckCutOff_);
	} else if (pars.qFilPars_.checkingQWindow) {
		ret.stats_.qualCheckStr = "failed_qW" + pars.qFilPars_.qualWindow_;
	} else {
		ret.stats_.qualCheckStr = "failed_quality(noneDone)";
	}
	for (const auto & mip : allMipTargets) {
		ret.pairStitchingCounts_[mip] = PairedReadProcessor::ProcessedResultsCounts{};
	}
	//reads are only assigned to real mips, never to the R1/R2 halves of the ones that can't be stitched
	VecStr assignableTargets;
	for (const auto & mKey : allMipTargets) {
		if (!mips.isSplitTarget(mKey)) {
			assignableTargets.emplace_back(mKey);
		}
	}
	std::unique_ptr<ArmDimerDetector> dimerDetector;
	if (!pars.noArmDimerCheck) {
		dimerDetector = std::make_unique<ArmDimerDetector>(mips, assignableTargets, pars.armDimerMaxInsert, pars.armDimerAllowableErrors, pars.armDimerMaxOverlap);
	}
	std::vector<const Mip *> targetMips;
	targetMips.reserve(assignableTargets.size());
	for (const auto & mKey : assignableTargets) {
		targetMips.emplace_back(&mips.mips_.at(mKey));
	}
	for(const auto & sampleIOOpt : sampleIOOpts){
		SeqIO readerOpt(sampleIOOpt);
		readerOpt.openIn();
		if (verbose_) {
			std::cout << sampleIOOpt.firstName_ << std::endl;
		}
		PairedRead seq;
		uint32_t readCount = 1;
		while (readerOpt.readNextRead(seq)) {
			if (readCount % 100 == 0 && verbose_) {
				std::cout << "\r" << "currently on " << readCount;
				std::cout.flush();
			}
			++readCount;
			++ret.totalPairs_;
			//get length and resize aligner vector if needed
			uint64_t maxLen = alignerObjForFamilyDet.parts_.maxSize_;
			readVec::getMaxLength(seq, maxLen);
			if (maxLen > alignerObjForFamilyDet.parts_.maxSize_) {
				alignerObjForFamilyDet.parts_.setMaxSize(maxLen);
			}
			if (maxLen > alignerObjForStitching.parts_.maxSize_) {
				alignerObjForStitching.parts_.setMaxSize(maxLen);
			}
			//ordered by mip name so ties and the fallback for reads with only an extension arm match are the same on every platform
			PossibleArms possibleArms;
			PossibleExtArms possibleExtArms;
			findPossibleArms(seq, targetMips, possibleArms, possibleExtArms);
			//determine which mip the pair belongs to
			const Mip * assigned = nullptr;
			Mip bestInFamily;
			if(possibleArms.empty()){
				if(possibleExtArms.empty()){
					ret.stats_.increaseUnmatched();
					sink.unmatched(seq);
				}else if(possibleExtArms.size() == 1){
					//only the extension arm matched, the ligation arm check in the qc will fail it if it's bad
					assigned = &mips.mips_.at(possibleExtArms.begin()->first);
				}else{
					const auto & initialMip = mips.mips_.at(possibleExtArms.begin()->first);
					bestInFamily = mips.determineBestMipInFamily(seq, initialMip, alignerObjForFamilyDet);
					assigned = &bestInFamily;
				}
			} else if (1 == possibleArms.size()) {
				assigned = &mips.mips_.at(possibleArms.begin()->first);
			} else {
				//multiple possible matches
				const auto bestMips = bestArmMatches(possibleArms);
				if(bestMips.size() == 1){
					assigned = &mips.mips_.at(bestMips.front());
				}else if(bestMips.size() > 1){
					//too many matches found
					ret.stats_.increaseIndeterminate();
					MetaDataInName indeterminateMeta;
					uint32_t bestCount = 0;
					for(const auto & best : bestMips){
						auto scores = bestArmScores(possibleArms.at(best));
						indeterminateMeta.addMeta("match_" + estd::to_string(bestCount)+ "_name",     best);
						indeterminateMeta.addMeta("match_" + estd::to_string(bestCount)+ "_extScore", scores.first);
						indeterminateMeta.addMeta("match_" + estd::to_string(bestCount)+ "_ligScore", scores.second);
						++bestCount;
					}
					seq.seqBase_.name_.append(indeterminateMeta.createMetaName() );
					seq.mateSeqBase_.name_.append(indeterminateMeta.createMetaName() );
					sink.indeterminate(seq);
				}else{
					std::stringstream ss;
					ss << __PRETTY_FUNCTION__ << std::endl;
					ss << "Best Mips vector is empty, which shouldn't be able to happen" << std::endl;
					ss << "For : " << sampleIOOpt.firstName_ << std::endl;
					throw std::runtime_error{ss.str()};
				}
			}
			if(nullptr != assigned){
				sink.initialPair(assigned->name_, seq);
				if (dimerDetector) {
					//the extension arm position found when assigning the pair, when there is one for this mip
					size_t extArmPos = std::numeric_limits<size_t>::max();
					if (auto found = possibleExtArms.find(assigned->name_); possibleExtArms.end() != found && !found->second.empty()) {
						extArmPos = found->second.front().pos_;
					}
					const auto dimer = dimerDetector->detect(seq, *assigned, extArmPos);
					if (dimer.isDimer()) {
						MetaDataInName dimerMeta;
						dimerMeta.addMeta("armDimer", dimer.ligationArmMip_);
						dimerMeta.addMeta("armDimerInsert", dimer.insert_);
						seq.seqBase_.name_.append(dimerMeta.createMetaName());
						seq.mateSeqBase_.name_.append(dimerMeta.createMetaName());
						++ret.armDimers_[assigned->name_][dimer.ligationArmMip_];
						ret.stats_.increaseCount(assigned->name_, SinlgeMipExtractInfo::extractCase::ARMDIMER);
						sink.armDimer(assigned->name_, seq);
						continue;
					}
				}
				if (mips.hasSplitTargets(assigned->name_)) {
					const auto & halves = mips.splitTargetsOf_.at(assigned->name_);
					for (const uint32_t readNum : { 1U, 2U }) {
						const auto & half = mips.mips_.at(1 == readNum ? halves.first : halves.second);
						++ret.pairStitchingCounts_[half.name_].total;
						auto halfRes = makeSplitHalf(seq, *assigned, half, readNum, pars.splitReadLength, pars.qFilPars_);
						ret.stats_.increaseCount(half.name_, halfRes.eCase_);
						if (nullptr == halfRes.read_) {
							sink.failedStitch(half.name_, seq);
						} else {
							sink.stitched(half.name_, *halfRes.read_, halfRes.passed_);
						}
					}
					continue;
				}
				if (sink.deferAssignedPair(assigned->name_, seq)) {
					continue;
				}
				auto outcome = processAssignedPair(seq, *assigned, pProcessor,
						ret.pairStitchingCounts_[assigned->name_], alignerObjForStitching, pars.qFilPars_);
				if(outcome.stitchFailed_){
					sink.failedStitch(assigned->name_, seq);
				}else{
					sink.stitched(assigned->name_, *outcome.stitched_, outcome.passed_);
				}
				ret.stats_.increaseCount(assigned->name_, outcome.eCase_);
			}
		}
		if (verbose_) {
			std::cout << std::endl;
		}
	}
	return ret;
}

void MipExtractor::extractFilterSampleForMipsPairedStitch(const std::vector<SeqIOOptions> & sampleIOOpts,
		const SetUpMaster & mipMaster,
		aligner & alignerObjForFamilyDet,
		aligner & alignerObjForStitching,
		const mipIllumArmExtractionPars & pars){

	njh::stopWatch watch;
	SampleDirectoryMaster sampDirMaster(mipMaster.directoryMaster_, MipFamSamp("", pars.sampleName));
	sampDirMaster.createExtractDirectory(pars.overWriteDirs);
	alignerObjForStitching.numberOfAlingmentsDone_ = 0;
	alignerObjForFamilyDet.resetAlnCache();
	alignerObjForFamilyDet.processAlnInfoInputNoCheck(sampDirMaster.extractAlnCacheDir_.string(), verbose_);

	VecStr allMipTargets = mipMaster.getAllMipTargets();
	LegacyFileSink sink(sampleIOOpts, sampDirMaster, allMipTargets, pars);
	auto results = extractStitchToSink(sampleIOOpts, *mipMaster.mips_, allMipTargets,
			alignerObjForFamilyDet, alignerObjForStitching, pars, sink);
	sink.close();
	auto & allExtractStats = results.stats_;
	auto & pairStitchingCounts = results.pairStitchingCounts_;

	table extractionInfoTabByTarget = allExtractStats.outputContentsJustTargets(*mipMaster.mips_);
	extractionInfoTabByTarget.outPutContents(
			TableIOOpts(OutOptions(sampDirMaster.extractDir_.string() + "extractInfoByTarget.txt", ".txt"), "\t", extractionInfoTabByTarget.hasHeader_));

	table extractionInfoTabSummary = allExtractStats.outputContentsSummary(*mipMaster.mips_);
	extractionInfoTabSummary.outPutContents(
			TableIOOpts(OutOptions(sampDirMaster.extractDir_.string() + "extractInfoSummary.txt", ".txt"), "\t", extractionInfoTabSummary.hasHeader_));



	VecStr stitchResultsColNames{"Sample", "mipTarget", "mipFamily", "total", "r1EndsInR2", "r1BeginsInR2", "OverlapFail", "PerfectOverlap"};
	table stitchInfoByTarget(stitchResultsColNames);
	//std::cout << __PRETTY_FUNCTION__ << " " << __LINE__ << std::endl;
	auto mipNameKeys = getVectorOfMapKeys(pairStitchingCounts);
	MipNameSorter::sort(mipNameKeys);
	for(const auto & mipKey : mipNameKeys){
		// get amount extracted
		const auto & mip = mipMaster.mips_->mips_.at(mipKey);
		uint32_t amountExtracted = 0;
		if(njh::in(PairedReadProcessor::ReadPairOverLapStatus::R1ENDSINR2, mip.allowableStatuses)) {
			amountExtracted += pairStitchingCounts[mipKey].r1EndsInR2Combined;
		}
		if(njh::in(PairedReadProcessor::ReadPairOverLapStatus::PERFECTOVERLAP, mip.allowableStatuses)) {
			amountExtracted += pairStitchingCounts[mipKey].perfectOverlapCombined;
		}
		if(njh::in(PairedReadProcessor::ReadPairOverLapStatus::R1BEGINSINR2, mip.allowableStatuses)) {
			amountExtracted += pairStitchingCounts[mipKey].r1BeginsInR2Combined;
		}

		if(0 == amountExtracted && !pars.keepIntermediateFiles){
			auto extractionDirForMipKey = njh::files::make_path(sampDirMaster.extractDir_, mipKey);
			if(bfs::exists(extractionDirForMipKey)){
				removeIntermediateDir(extractionDirForMipKey);
			}
		}
		stitchInfoByTarget.addRow(pars.sampleName,
				mipKey,
				mipMaster.mips_->getFamilyForTarget(mipKey),
				pairStitchingCounts[mipKey].total,
				getPercentageString(pairStitchingCounts[mipKey].r1EndsInR2Combined,pairStitchingCounts[mipKey].total),
				getPercentageString(pairStitchingCounts[mipKey].r1BeginsInR2Combined,pairStitchingCounts[mipKey].total),
				getPercentageString(pairStitchingCounts[mipKey].overlapFail,pairStitchingCounts[mipKey].total),
				getPercentageString(pairStitchingCounts[mipKey].perfectOverlapCombined,pairStitchingCounts[mipKey].total));
	}
	//std::cout << __PRETTY_FUNCTION__ << " " << __LINE__ << std::endl;
	stitchInfoByTarget.outPutContents(
			TableIOOpts(OutOptions(sampDirMaster.extractDir_.string() + "stitchInfoByTarget.txt", ".txt"), "\t", stitchInfoByTarget.hasHeader_));

	table armDimers(VecStr{"Sample", "mipTarget", "ligationArmMip", "pairs"});
	for (const auto & dimers : results.armDimers_) {
		for (const auto & ligArm : dimers.second) {
			armDimers.addRow(pars.sampleName, dimers.first, ligArm.first, ligArm.second);
		}
	}
	armDimers.outPutContents(
			TableIOOpts(OutOptions(sampDirMaster.extractDir_.string() + "armDimersByTarget.txt", ".txt"), "\t", armDimers.hasHeader_));

	std::ofstream sampLog;
	openTextFile(sampLog, sampDirMaster.extractDir_.string() + "log.txt", ".txt", false, true);
	sampLog << "Ran on: " << njh::getCurrentDate() << std::endl;
	sampLog << "Number of Alignments Done: "
			<< alignerObjForFamilyDet.numberOfAlingmentsDone_ << "\n";
	sampLog << "Number of Alignments Done For Stitching: "
			<< alignerObjForStitching.numberOfAlingmentsDone_ << "\n";
	sampLog << "Run Time: " << watch.timeLapFormatted(6) << std::endl;
	if(pars.cacheAlignments){
		alignerObjForFamilyDet.processAlnInfoOutputNoCheck(sampDirMaster.extractAlnCacheDir_.string(), verbose_);
	}
	//std::cout << __PRETTY_FUNCTION__ << " " << __LINE__ << std::endl;
}


void MipExtractor::extractFilterSampleForMipsPaired(const std::vector<SeqIOOptions> & sampleIOOpts,
		const SetUpMaster & mipMaster,
		aligner & alignerObjForFamilyDet,
		const mipIllumArmExtractionPars & pars) {

	njh::stopWatch watch;
	//std::cout << "On Thread: " << std::this_thread::get_id() << std::endl;
	SampleDirectoryMaster sampDirMaster(mipMaster.directoryMaster_, MipFamSamp("", pars.sampleName));
	sampDirMaster.createExtractDirectory(pars.overWriteDirs);
	alignerObjForFamilyDet.resetAlnCache();
	alignerObjForFamilyDet.processAlnInfoInputNoCheck(sampDirMaster.extractAlnCacheDir_.string(), verbose_);
	//set up sub directories
	bfs::path filteredOffDir = njh::files::makeDir(sampDirMaster.extractDir_.string(), njh::files::MkdirPar("filteredOff"));

	//create out files
	MultiSeqOutCache<PairedRead> mipOuts;
	mipOuts.setOpenLimit(pars.fileOpenLimit_);

	mipOuts.addReader("indeterminate",
			SeqIOOptions(njh::files::make_path(filteredOffDir, "indeterminate").string(),  sampleIOOpts.front().outFormat_, sampleIOOpts.front().out_));
	mipOuts.addReader("unmatchedReads",
			SeqIOOptions(njh::files::make_path(filteredOffDir, "unmatchedReads").string(), sampleIOOpts.front().outFormat_, sampleIOOpts.front().out_));
	mipOuts.addReader("smallFragment",
			SeqIOOptions(njh::files::make_path(filteredOffDir, "smallFragment").string(),  sampleIOOpts.front().outFormat_, sampleIOOpts.front().out_));
	VecStr filterOutNames = { "_failedQuality", "_failedLigation", "_failedMinLen", "_containsNs" };

	VecStr allMipTargets = mipMaster.getAllMipTargets();
	for (const auto & mip : allMipTargets) {
		mipOuts.addReader(mip,
				SeqIOOptions(
						njh::files::make_path(sampDirMaster.extractDir_.string(), mip),
						sampleIOOpts.front().outFormat_, sampleIOOpts.front().out_));
		mipOuts.addReader(mip + "_filteredOff",
				SeqIOOptions(
						njh::files::make_path(filteredOffDir, mip
								+ "_filteredOff" ), sampleIOOpts.front().outFormat_,
										sampleIOOpts.front().out_) );
	}

	MipExtractionStats allExtractStats(pars.sampleName);
	allExtractStats.minCaptureLength_ = pars.minCaptureLength;
	if (pars.qFilPars_.checkingQFrac_) {
		allExtractStats.qualCheckStr = "failed_q"
				+ estd::to_string(pars.qFilPars_.qualCheck_) + "<"
				+ estd::to_string(pars.qFilPars_.qualCheckCutOff_);
	} else if (pars.qFilPars_.checkingQWindow) {
		allExtractStats.qualCheckStr = "failed_qW" + pars.qFilPars_.qualWindow_;
	} else {
		allExtractStats.qualCheckStr = "failed_quality(noneDone)";
	}

	for(const auto & sampleIOOpt : sampleIOOpts){
		//read in reads
		SeqIO readerOpt(sampleIOOpt);
		readerOpt.openIn();
		if (verbose_) {
			std::cout << sampleIOOpt.firstName_ << std::endl;
		}
		PairedRead seq;
		uint32_t readCount = 1;
		while (readerOpt.readNextRead(seq)) {
			if (readCount % 100 == 0 && verbose_) {
				std::cout << "\r" << "currently on " << readCount;
				std::cout.flush();
			}
			++readCount;
			//get length and resize aligner vector if needed
			uint64_t maxLen = alignerObjForFamilyDet.parts_.maxSize_;
			readVec::getMaxLength(seq, maxLen);
			if (maxLen > alignerObjForFamilyDet.parts_.maxSize_) {
				alignerObjForFamilyDet.parts_.setMaxSize(maxLen);
			}
			// bool found = false;
			//ordered by mip name so ties and the fallback for reads with only an extension arm match are the same on every platform
			std::map<std::string, std::pair<std::vector<Mip::ArmPosScore>, std::vector<Mip::ArmPosScore>>> possibleArms;
			std::map<std::string, std::vector<Mip::ArmPosScore>> possibleExtArms;
			for (const auto & mKey : allMipTargets) {
				const auto & mip = mipMaster.mips_->mips_.at(mKey);
				//check arm
				auto armPosMotif = mip.getPossibleExtArmPos(seq.seqBase_);
				//if found arm and at the right position continue on;
				if (!armPosMotif.empty()) {
					// found = true;
					possibleExtArms.emplace(mip.name_, armPosMotif);
					auto ligArmPosMotif = mip.getPossibleLigArmPos(seq.mateSeqBase_);
					if(!ligArmPosMotif.empty()){
						possibleArms.emplace(mip.name_, std::make_pair(armPosMotif, ligArmPosMotif));
					}
				}
			}
			if(possibleArms.empty()){
				if(possibleExtArms.empty()){
					//no matches found
					allExtractStats.increaseUnmatched();
					if(pars.writeOutFilteredReads){
						mipOuts.add("unmatchedReads", seq);
					}
				}else if(possibleExtArms.size() == 1){
					const auto & mip = mipMaster.mips_->mips_.at(possibleExtArms.begin()->first);
					//quality control
					SinlgeMipExtractInfo::extractCase eCase = mip.checkRead(seq, pars.qFilPars_);
					std::string failedQaulifierName = MipExtractionStats::getNameForCase(eCase);
					if("" != failedQaulifierName){
						MetaDataInName failedQcMeta;
						failedQcMeta.addMeta("failed", '_' == failedQaulifierName.front()? failedQaulifierName.substr(1) : failedQaulifierName);
						seq.seqBase_.name_.append(failedQcMeta.createMetaName());
						seq.mateSeqBase_.name_.append(failedQcMeta.createMetaName());
						failedQaulifierName = "_filteredOff";
					}else{
						BarcodeInfo barInfo = mip.determineExtBarcode(seq.seqBase_);
						mip.determineLigBarcode(seq.mateSeqBase_, barInfo);
						MetaDataInName barMeta;
						barMeta.addMeta("extBar", barInfo.extBar_);
						if ("" != barInfo.ligBar_) barMeta.addMeta("ligBar", barInfo.ligBar_);
						barMeta.addMeta("fullBar_", barInfo.fullBar_);
						seq.seqBase_.name_.append(barMeta.createMetaName());
						seq.mateSeqBase_.name_.append(barMeta.createMetaName());
					}
					//log and write read
					mipOuts.add(mip.name_ + failedQaulifierName, seq);
					allExtractStats.increaseCount(mip.name_, eCase);
				}else{
					const auto & mip = mipMaster.mips_->mips_.at(possibleExtArms.begin()->first);
					auto currentMip = mipMaster.mips_->determineBestMipInFamily(seq, mip, alignerObjForFamilyDet);
					//quality control
					SinlgeMipExtractInfo::extractCase eCase = currentMip.checkRead(seq, pars.qFilPars_);

					std::string failedQaulifierName = MipExtractionStats::getNameForCase(
							eCase);
					if("" != failedQaulifierName){
						MetaDataInName failedQcMeta;
						failedQcMeta.addMeta("failed", '_' == failedQaulifierName.front()? failedQaulifierName.substr(1) : failedQaulifierName);
						seq.seqBase_.name_.append(failedQcMeta.createMetaName());
						seq.mateSeqBase_.name_.append(failedQcMeta.createMetaName());
						failedQaulifierName = "_filteredOff";
					}else{
						BarcodeInfo barInfo = mip.determineExtBarcode(seq.seqBase_);
						mip.determineLigBarcode(seq.mateSeqBase_, barInfo);
						MetaDataInName barMeta;
						barMeta.addMeta("extBar", barInfo.extBar_);
						if ("" != barInfo.ligBar_) barMeta.addMeta("ligBar", barInfo.ligBar_);
						barMeta.addMeta("fullBar", barInfo.fullBar_);
						seq.seqBase_.name_.append(barMeta.createMetaName());
						seq.mateSeqBase_.name_.append(barMeta.createMetaName());
					}
					//log and write read
					mipOuts.add(currentMip.name_ + failedQaulifierName, seq);
					allExtractStats.increaseCount(currentMip.name_, eCase);
				}
			} else if (1 == possibleArms.size()) {
				//only one possible match
				const auto & mip = mipMaster.mips_->mips_.at(possibleArms.begin()->first);


				//quality control
				SinlgeMipExtractInfo::extractCase eCase = mip.checkRead(seq, pars.qFilPars_);

				std::string failedQaulifierName = MipExtractionStats::getNameForCase(eCase);
				if("" != failedQaulifierName){
					MetaDataInName failedQcMeta;
					failedQcMeta.addMeta("failed", '_' == failedQaulifierName.front()? failedQaulifierName.substr(1) : failedQaulifierName);
					seq.seqBase_.name_.append(failedQcMeta.createMetaName());
					seq.mateSeqBase_.name_.append(failedQcMeta.createMetaName());
					failedQaulifierName = "_filteredOff";
				} else {
					BarcodeInfo barInfo = mip.determineExtBarcode(seq.seqBase_);
					mip.determineLigBarcode(seq.mateSeqBase_, barInfo);
					MetaDataInName barMeta;
					barMeta.addMeta("extBar", barInfo.extBar_);
					if ("" != barInfo.ligBar_) barMeta.addMeta("ligBar", barInfo.ligBar_);
					barMeta.addMeta("fullBar_", barInfo.fullBar_);
					seq.seqBase_.name_.append(barMeta.createMetaName());
					seq.mateSeqBase_.name_.append(barMeta.createMetaName());
				}
				//log and write read
				mipOuts.add(mip.name_ + failedQaulifierName, seq);
				allExtractStats.increaseCount(mip.name_, eCase);
			} else {
				//multiple possible matches
				uint32_t bestScore = 0;
				std::vector<std::string> bestMips;
				for(const auto & possible : possibleArms){
					uint32_t bestExtScore = 0;
					uint32_t bestLigScore = 0;
					for(const auto & ext : possible.second.first){
						if(ext.score_ > bestExtScore){
							bestExtScore = ext.score_;
						}
					}
					for(const auto & lig : possible.second.second){
						if(lig.score_ > bestLigScore){
							bestLigScore = lig.score_;
						}
					}
					uint32_t currentScore = bestLigScore + bestExtScore;
					if (currentScore > bestScore) {
						bestScore = currentScore;
						bestMips.clear();
						bestMips.emplace_back(possible.first);
					} else if (0 != currentScore && currentScore == bestScore) {
						bestMips.emplace_back(possible.first);
					}
				}
				if(bestMips.size() == 1){
					const auto & mip = mipMaster.mips_->mips_.at(bestMips.front());

					//quality control
					SinlgeMipExtractInfo::extractCase eCase = mip.checkRead(seq, pars.qFilPars_);

					std::string failedQaulifierName = MipExtractionStats::getNameForCase(eCase);
					if("" != failedQaulifierName){
						MetaDataInName failedQcMeta;
						failedQcMeta.addMeta("failed", '_' == failedQaulifierName.front()? failedQaulifierName.substr(1) : failedQaulifierName);
						seq.seqBase_.name_.append(failedQcMeta.createMetaName());
						seq.mateSeqBase_.name_.append(failedQcMeta.createMetaName());
						failedQaulifierName = "_filteredOff";
					}else{
						BarcodeInfo barInfo = mip.determineExtBarcode(seq.seqBase_);
						mip.determineLigBarcode(seq.mateSeqBase_, barInfo);
						MetaDataInName barMeta;
						barMeta.addMeta("extBar", barInfo.extBar_);
						if ("" != barInfo.ligBar_) barMeta.addMeta("ligBar", barInfo.ligBar_);
						barMeta.addMeta("fullBar_", barInfo.fullBar_);
						seq.seqBase_.name_.append(barMeta.createMetaName());
						seq.mateSeqBase_.name_.append(barMeta.createMetaName());
					}
					//log and write read
					mipOuts.add(mip.name_ + failedQaulifierName, seq);
					allExtractStats.increaseCount(mip.name_, eCase);
				}else if(bestMips.size() > 1){
					//too many matches found
					allExtractStats.increaseIndeterminate();
					MetaDataInName indeterminateMeta;
					uint32_t bestCount = 0;
					for(const auto & best : bestMips){
						const auto & possible = possibleArms.at(best);
						uint32_t bestExtScore = 0;
						uint32_t bestLigScore = 0;

						for(const auto & ext : possible.first){
							if(ext.score_ > bestExtScore){
								bestExtScore = ext.score_;
							}
						}
						for(const auto & lig : possible.second){
							if(lig.score_ > bestLigScore){
								bestLigScore = lig.score_;
							}
						}
						indeterminateMeta.addMeta("match_" + estd::to_string(bestCount)+ "_name",     best);
						indeterminateMeta.addMeta("match_" + estd::to_string(bestCount)+ "_extScore", bestExtScore);
						indeterminateMeta.addMeta("match_" + estd::to_string(bestCount)+ "_ligScore", bestLigScore);
						++bestCount;
					}
					seq.seqBase_.name_.append(indeterminateMeta.createMetaName() );
					seq.mateSeqBase_.name_.append(indeterminateMeta.createMetaName() );
					mipOuts.add("indeterminate", seq);
				}else{
					std::stringstream ss;
					ss << __PRETTY_FUNCTION__ << std::endl;
					ss << "Best Mips vector is empty, which shouldn't be able to happen" << std::endl;
					ss << "For : " << sampleIOOpt.firstName_ << std::endl;
					throw std::runtime_error{ss.str()};
				}
			}
		}
		if (verbose_) {
			std::cout << std::endl;
		}
	}


	mipOuts.closeOutAll();


	table extractionInfoTabByTarget = allExtractStats.outputContentsJustTargets(*mipMaster.mips_);
	extractionInfoTabByTarget.outPutContents(
			TableIOOpts(OutOptions(sampDirMaster.extractDir_.string() + "extractInfoByTarget.txt", ".txt"), "\t", extractionInfoTabByTarget.hasHeader_));

	table extractionInfoTabSummary = allExtractStats.outputContentsSummary(*mipMaster.mips_);
	extractionInfoTabSummary.outPutContents(
			TableIOOpts(OutOptions(sampDirMaster.extractDir_.string() + "extractInfoSummary.txt", ".txt"), "\t", extractionInfoTabSummary.hasHeader_));

	std::ofstream sampLog;
	openTextFile(sampLog, sampDirMaster.extractDir_.string() + "log.txt", ".txt", false, true);
	sampLog << "Ran on: " << njh::getCurrentDate() << std::endl;
	sampLog << "Number of Alignments Done: "
			<< alignerObjForFamilyDet.numberOfAlingmentsDone_ << "\n";
	sampLog << "Run Time: " << watch.timeLapFormatted(6) << std::endl;
	if(pars.cacheAlignments){
		alignerObjForFamilyDet.processAlnInfoOutputNoCheck(sampDirMaster.extractAlnCacheDir_.string(), verbose_);
	}
}


} /* namespace njhseq */
