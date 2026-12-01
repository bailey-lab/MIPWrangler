/*
 * MipCollection.cpp
 *
 *  Created on: Jan 17, 2016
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
#include "MipCollection.hpp"
#include "mipster/mipUtils.h"
#include <unordered_map>

namespace njhseq {

void MipCollection::setAllAllowableArmError(uint32_t allowableArmError){
	for(auto & mip : mips_){
		mip.second.setAllowableErrorInArm(allowableArmError);
	}
}

void MipCollection::setAllWiggleRoomInArm(uint32_t wiggleRoom){
	for(auto & mip : mips_){
		mip.second.setWiggleRoomInArm(wiggleRoom);
	}
}

void MipCollection::setAllMinCaptureLength(uint32_t min_capture_length, bool force){
	for(auto & mip : mips_){
		//only set if not already set or if it's being forced
		if(std::numeric_limits<uint32_t>::max() == mip.second.min_capture_length_  || force){
			mip.second.setMinCaptureLength(min_capture_length);
		}
	}
}


VecStr MipCollection::getMipsForFamily(const VecStr & families) const{
	VecStr ret;
	for(const auto & family : families){
		addOtherVec(ret, getMipsForFamily(family));
	}
	MipNameSorter::sort(ret);
	return ret;
}

VecStr MipCollection::getMipFamsForRegion(const std::string & region) const{
	std::set<std::string> retSet;
	for(const auto & m : mips_){
		if(region  == m.second.regionGroup_){
			retSet.insert(m.second.familyName_);
		}
	}
	VecStr ret(retSet.begin(), retSet.end());
	MipNameSorter::sort(ret);
	return ret;
}


VecStr MipCollection::getMipTarsForRegion(const std::string & region) const{
	VecStr ret;
	for(const auto & m : mips_){
		if(region  == m.second.regionGroup_){
			ret.emplace_back(m.first);
		}
	}
	MipNameSorter::sort(ret);
	return ret;
}


VecStr MipCollection::getMipTarsForRegions(const VecStr & regions) const{
	VecStr ret;
	for(const auto & region : regions){
		addOtherVec(ret, getMipTarsForRegion(region));
	}
	MipNameSorter::sort(ret);
	return ret;
}

VecStr MipCollection::getMipFamsForRegions(const VecStr & regions) const{
	VecStr ret;
	for(const auto & region : regions){
		addOtherVec(ret, getMipFamsForRegion(region));
	}
	MipNameSorter::sort(ret);
	return ret;
}

VecStr MipCollection::getMipTars() const{
	auto ret = getVectorOfMapKeys(mips_);
	MipNameSorter::sort(ret);
	return ret;
}

VecStr MipCollection::getMipRegions() const {
	std::set<std::string> locSet;
	for (const auto & m : mips_) {
		locSet.insert(m.second.regionGroup_);
	}
	VecStr ret { locSet.begin(), locSet.end() };
	MipNameSorter::sortByRegion(ret);
	return ret;
}

VecStr MipCollection::getMipFamilies() const {
	VecStr ret = mipFamilies_;
	MipNameSorter::sortByRegion(ret);
	return ret;
}

VecStr MipCollection::getMipRegionsForFams(const VecStr & mipFams) const{
	std::set<std::string> locSet;
	for (const auto & m : mips_) {
		if(njh::in(m.second.familyName_, mipFams)){
			locSet.insert(m.second.regionGroup_);
		}
	}
	VecStr ret{ locSet.begin(), locSet.end() };
	MipNameSorter::sortByRegion(ret);
	return ret;
}


table MipCollection::readArmsTables(const bfs::path & mipArmIdFiles, VecStr & rowSources) {
	VecStr neededColumns = { "mip_id", "extension_arm", "ligation_arm",
			"mip_family", "extension_barcode_length", "ligation_barcode_length",
			"gene_name", "mipset"};
	auto fnps = njh::tokenizeString(mipArmIdFiles.string(), ",");
	std::vector<table> tabs;
	VecStr allColumns;
	for (const auto & fnp : fnps) {
		tabs.emplace_back(table(fnp, "whitespace", true));
		tabs.back().checkForColumnsThrow(neededColumns, njh::pasteAsStr(__PRETTY_FUNCTION__, ", for ", fnp));
		for (const auto & col : tabs.back().columnNames_) {
			if (!njh::in(col, allColumns)) {
				allColumns.emplace_back(col);
			}
		}
	}
	table ret(allColumns);
	rowSources.clear();
	for (const auto tabPos : iter::range(tabs.size())) {
		const auto & tab = tabs[tabPos];
		for (const auto & row : tab.content_) {
			VecStr newRow;
			for (const auto & col : allColumns) {
				newRow.emplace_back(tab.containsColumn(col) ? row[tab.getColPos(col)] : std::string(""));
			}
			ret.addRow(newRow);
			rowSources.emplace_back(fnps[tabPos]);
		}
	}
	return ret;
}

void MipCollection::writeCombinedArmsTable(const bfs::path & mipArmIdFiles, const OutOptions & outOpts) {
	VecStr rowSources;
	auto tab = readArmsTables(mipArmIdFiles, rowSources);
	OutputStream out(outOpts);
	tab.outPutContents(out, "\t");
}

MipCollection::MipCollection(const bfs::path & mipArmIdFile,
		uint32_t allowableArmError) :mipArmIdFnp_(mipArmIdFile),
		allowableArmError_(allowableArmError) {
	VecStr allowableOverlapStatuses{"perfectoverlap", "r1beginsinr2", "r1endsinr2", "nooverlap"};
	//several arms tables (combined panels) can be given separated by commas
	VecStr rowSources;
	table mipInfo = readArmsTables(mipArmIdFile, rowSources);
	bool hasOverlapStatusesCol = mipInfo.containsColumn("pairOverlapStatusesAllowed");
	bool hasMinCapLengthCol = mipInfo.containsColumn("min_capture_length");
	std::unordered_map<std::string, std::string> mipArmsPairs; //arm pair to the mip_id that had it
	std::unordered_map<std::string, std::string> mipSources; //mip_id to the table it came from
	for (const auto & rowPos : iter::range(mipInfo.content_.size())) {
		const auto & row = mipInfo.content_[rowPos];
		if(std::all_of(row.begin(), row.end(), [](const std::string & col){ return "" == col;})){
			continue;
		}
		auto currentMipName = row[mipInfo.getColPos("mip_id")];
		auto currentMipPair = njh::pasteAsStr(row[mipInfo.getColPos("ligation_arm")], "--", row[mipInfo.getColPos("extension_arm")]);
		if(njh::in(currentMipPair, mipArmsPairs)){
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error: " << currentMipName << " (" << rowSources[rowPos] << ") and "
					<< mipArmsPairs[currentMipPair] << " (" << mipSources[mipArmsPairs[currentMipPair]] << ") have the same ligation and extension arms (" << currentMipPair
					<< "), reads can't be assigned between them, remove or merge one of them" << "\n";
			throw std::runtime_error{ss.str()};
		}
		if(njh::in(currentMipName, mips_)){
			std::stringstream ss;
			ss << "Error in: " << __PRETTY_FUNCTION__ <<  ": " << currentMipName << " is in both " << mipSources[currentMipName] << " and " << rowSources[rowPos] << std::endl;
			throw std::runtime_error{ss.str()};
		}
		mipArmsPairs.emplace(currentMipPair, currentMipName);
		mipSources.emplace(currentMipName, rowSources[rowPos]);
		mips_[row[mipInfo.getColPos("mip_id")]] = Mip(
				estd::stou(
						row[mipInfo.getColPos("extension_barcode_length")]),
						estd::stou(
						row[mipInfo.getColPos("ligation_barcode_length")]),
				row[mipInfo.getColPos("ligation_arm")],
				row[mipInfo.getColPos("extension_arm")],
				row[mipInfo.getColPos("mip_id")],
				row[mipInfo.getColPos("mip_family")],
				row[mipInfo.getColPos("gene_name")],
				row[mipInfo.getColPos("mipset")]);
		mips_[row[mipInfo.getColPos("mip_id")]].setAllowableErrorInArm(allowableArmError);
		if (hasMinCapLengthCol && !row[mipInfo.getColPos("min_capture_length")].empty()) {
			mips_[row[mipInfo.getColPos("mip_id")]].setMinCaptureLength(
					njh::StrToNumConverter::stoToNum<uint32_t>(
							row[mipInfo.getColPos("min_capture_length")]));
		}
		//fixed cut lengths for the R1/R2 halves of a mip that isn't stitched, an empty or NA cell keeps the run's default
		for (const auto & colMember : std::vector<std::pair<std::string, uint32_t Mip::*>>{
				{ "split_r1_length", &Mip::splitR1Length_ }, { "split_r2_length", &Mip::splitR2Length_ } }) {
			if (!mipInfo.containsColumn(colMember.first)) {
				continue;
			}
			const auto & cell = row[mipInfo.getColPos(colMember.first)];
			if (cell.empty() || "na" == njh::strToLowerRet(cell)) {
				continue;
			}
			if (!std::all_of(cell.begin(), cell.end(), ::isdigit) || 0 == njh::StrToNumConverter::stoToNum<uint32_t>(cell)) {
				throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, ", colMember.first, " for ", currentMipName,
						" should be a positive whole number (read bases, barcode and arm included) or empty, not ", cell) };
			}
			mips_[currentMipName].*(colMember.second) = njh::StrToNumConverter::stoToNum<uint32_t>(cell);
		}
		const auto overlapStatusesCell = hasOverlapStatusesCol ? njh::strToLowerRet(row[mipInfo.getColPos("pairOverlapStatusesAllowed")]) : std::string("");
		//an empty or NA cell keeps the default (r1endsinr2)
		if (hasOverlapStatusesCol && !overlapStatusesCell.empty() && "na" != overlapStatusesCell) {
			auto overlapStatusesOriginal = tokenizeString(row[mipInfo.getColPos("pairOverlapStatusesAllowed")], ",");

			auto overlapStatuses = overlapStatusesOriginal;
			njh::for_each(overlapStatuses, [](std::string & status) {njh::strToLower(status);});
			VecStr notRecStatus;
			for(const auto & status : iter::enumerate(overlapStatuses)) {
				if(njh::notIn(status.element, allowableOverlapStatuses)) {
					notRecStatus.emplace_back(overlapStatusesOriginal[status.index]);
				}
			}
			if(!notRecStatus.empty()) {
				std::stringstream ss;
				ss << __PRETTY_FUNCTION__ << ", error " << "unrecognized statuses: " << njh::conToStr(overlapStatusesOriginal) << "\n";
				ss << "options are (not case sensitive): " << njh::conToStr(allowableOverlapStatuses, ",") << "\n";
				throw std::runtime_error { ss.str() };
			}
			//no overlap means the reads can't be stitched, so it can't be listed with statuses that stitch
			if (njh::in(std::string("nooverlap"), overlapStatuses) && overlapStatuses.size() > 1) {
				throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error for ", currentMipName, ", NoOverlap can't be combined with other statuses: ",
						row[mipInfo.getColPos("pairOverlapStatusesAllowed")]) };
			}
			//the listed statuses replace the default
			mips_[row[mipInfo.getColPos("mip_id")]].allowableStatuses.clear();
			if(njh::in(std::string("nooverlap"), overlapStatuses)) {
				mips_[row[mipInfo.getColPos("mip_id")]].allowableStatuses.emplace_back(PairedReadProcessor::ReadPairOverLapStatus::NOOVERLAP);
			}
			if(njh::in(std::string("perfectoverlap"), overlapStatuses)) {
				mips_[row[mipInfo.getColPos("mip_id")]].allowableStatuses.emplace_back(PairedReadProcessor::ReadPairOverLapStatus::PERFECTOVERLAP);
			}
			if(njh::in(std::string("r1beginsinr2"), overlapStatuses)) {
				mips_[row[mipInfo.getColPos("mip_id")]].allowableStatuses.emplace_back(PairedReadProcessor::ReadPairOverLapStatus::R1BEGINSINR2);
			}
			if(njh::in(std::string("r1endsinr2"), overlapStatuses)) {
				mips_[row[mipInfo.getColPos("mip_id")]].allowableStatuses.emplace_back(PairedReadProcessor::ReadPairOverLapStatus::R1ENDSINR2);
			}
		}
	}
	// mips that can't be stitched are analysed as R1 and R2 halves
	VecStr splitParents;
	for (const auto & mip : mips_) {
		if (1 == mip.second.allowableStatuses.size() && PairedReadProcessor::ReadPairOverLapStatus::NOOVERLAP == mip.second.allowableStatuses.front()) {
			splitParents.emplace_back(mip.first);
		}
	}
	for (const auto & parentName : splitParents) {
		const auto parent = mips_.at(parentName);
		std::pair<std::string, std::string> halves;
		for (const uint32_t readNum : { 1U, 2U }) {
			Mip half = parent;
			half.name_ = splitTargetName(parent.name_, readNum);
			half.familyName_ = njh::pasteAsStr(parent.familyName_, "-R", readNum);
			half.allowableStatuses = { PairedReadProcessor::ReadPairOverLapStatus::R1ENDSINR2 };
			if (njh::in(half.name_, mips_)) {
				throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, ", half.name_,
						" is in the arms table but is also the name of a split half of ", parentName) };
			}
			(1 == readNum ? halves.first : halves.second) = half.name_;
			splitParentOf_[half.name_] = std::make_pair(parentName, readNum);
			mips_.emplace(half.name_, half);
		}
		splitTargetsOf_[parentName] = halves;
	}
	std::set<std::string> mipFamilies;
	for (const auto & mip : mips_) {
		mipFamilies.insert(mip.second.familyName_);
		mipNamesForFamily_[mip.second.familyName_].emplace_back(mip.second.name_);
	}
	mipFamilies_ = VecStr(mipFamilies.begin(), mipFamilies.end());
}

std::string MipCollection::splitTargetName(const std::string & name, uint32_t readNum) {
	const std::string suffix = njh::pasteAsStr("-R", readNum);
	if (njh::endsWith(name, "_ref")) {
		return name.substr(0, name.size() - 4) + suffix + "_ref";
	}
	return name + suffix;
}

bool MipCollection::isSplitTarget(const std::string & mipTar) const {
	return splitParentOf_.end() != splitParentOf_.find(mipTar);
}

bool MipCollection::hasSplitTargets(const std::string & mipTar) const {
	return splitTargetsOf_.end() != splitTargetsOf_.find(mipTar);
}

uint32_t MipCollection::setSplitCutLengths(const bfs::path & cutsFnp) {
	table cuts(cutsFnp, "\t", true);
	cuts.checkForColumnsThrow(VecStr { "mip_id", "r1Cut", "r2Cut" }, njh::pasteAsStr(__PRETTY_FUNCTION__, ", for ", cutsFnp));
	uint32_t set = 0;
	for (const auto & row : cuts) {
		const auto & mipName = row[cuts.getColPos("mip_id")];
		if (!njh::in(mipName, mips_)) {
			throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, ", mipName, " in ", cutsFnp, " isn't in the arms table ", mipArmIdFnp_) };
		}
		auto search = splitTargetsOf_.find(mipName);
		if (splitTargetsOf_.end() == search) {
			continue;
		}
		for (const auto & colMember : std::vector<std::pair<std::string, uint32_t Mip::*>>{
				{ "r1Cut", &Mip::splitR1Length_ }, { "r2Cut", &Mip::splitR2Length_ } }) {
			const auto cut = njh::StrToNumConverter::stoToNum<uint32_t>(row[cuts.getColPos(colMember.first)]);
			//a cut from the arms table stays
			if (0 == cut || 0 != mips_.at(mipName).*(colMember.second)) {
				continue;
			}
			for (const auto & name : { mipName, search->second.first, search->second.second }) {
				mips_.at(name).*(colMember.second) = cut;
			}
			++set;
		}
	}
	return set;
}

VecStr MipCollection::getExtractionMipTars() const {
	VecStr ret;
	for (const auto & mip : mips_) {
		if (!isSplitTarget(mip.first)) {
			ret.emplace_back(mip.first);
		}
	}
	MipNameSorter::sort(ret);
	return ret;
}

VecStr MipCollection::addSplitFamilies(const VecStr & families) const {
	VecStr ret;
	std::set<std::string> seen;
	auto add = [&](const std::string & fam) {
		if (seen.emplace(fam).second) {
			ret.emplace_back(fam);
		}
	};
	for (const auto & fam : families) {
		add(fam);
		for (const auto & mipName : getMipsForFamily(fam)) {
			auto search = splitTargetsOf_.find(mipName);
			if (splitTargetsOf_.end() != search) {
				add(mips_.at(search->second.first).familyName_);
				add(mips_.at(search->second.second).familyName_);
			}
		}
	}
	return ret;
}

VecStr MipCollection::removeSplitFamilies(const VecStr & families) const {
	VecStr ret;
	for (const auto & fam : families) {
		const auto mipNames = getMipsForFamily(fam);
		if (mipNames.empty() || !std::all_of(mipNames.begin(), mipNames.end(), [this](const std::string & mipName) { return isSplitTarget(mipName); })) {
			ret.emplace_back(fam);
		}
	}
	return ret;
}


VecStr MipCollection::getMipsForFamily(const std::string & family)const{
	VecStr ret;
	auto search = mipNamesForFamily_.find(family);
	if(search != mipNamesForFamily_.end()){
		ret = search->second;
	}
	MipNameSorter::sort(ret);
	return ret;
}

std::string MipCollection::getFamilyForTarget(const std::string & mipTarget) const{
	std::string ret = "";
	auto search = mips_.find(mipTarget);
	if(search != mips_.end()){
		ret = search->second.familyName_;
	}else{
		std::stringstream ss;
		ss << "Error in : " << __PRETTY_FUNCTION__ << ", couldn't find mip name: " << mipTarget  << std::endl;
		throw std::runtime_error{ss.str()};
	}
	return ret;
}

Mip MipCollection::determineBestMipInFamily(const seqInfo & read, Mip mip,
		aligner & alignerObjForGroupDet) const{
	// if part of a mip family which could have multiple mips
	// with same extraction arm, find best fitting ligatiion arm;
	if (mipNamesForFamily_.at(mip.familyName_).size() > 1) {
		double bestScore = 0.0;
		seqInfo backSeq;
		uint32_t sizeOfBackSeq = 2
				* (mip.ligationArm_.size() + mip.ligBarcodeLen_ + mip.wiggleRoomArm_);
		if (sizeOfBackSeq < read.seq_.size()) {
			backSeq = read.getSubRead(
					read.seq_.size() - sizeOfBackSeq);
		} else {
			backSeq = read;
		}
		for (const auto & mipName : mipNamesForFamily_.at(mip.familyName_)) {
			const auto & otherMip = mips_.at(mipName);
			alignerObjForGroupDet.alignCacheLocal(backSeq, otherMip.ligationArmObj_);
			//normalize score to arm length
			double currentScore = alignerObjForGroupDet.parts_.score_
					/ static_cast<double>(len(otherMip.ligationArmObj_));
			auto armPosMotifCurrent = otherMip.getPossibleExtArmPos(read);
			auto ligArmPosMotifCurrent = otherMip.getPossibleLigArmPos(read);
			//ensure that even if the ligation arm is better that the extension arm still fits
			//this could happen if there was a chimeric event that switched arms
			if (!armPosMotifCurrent.empty()
					&& !ligArmPosMotifCurrent.empty()) {
				if (currentScore > bestScore) {
					bestScore = currentScore;
					mip = mips_.at(mipName);
				}
			}
		}
	}
	return mip;
}

Mip MipCollection::determineBestMipInFamily(const PairedRead & seq, Mip mip,
		aligner & alignerObjForGroupDet) const{
	// if part of a mip family which could have multiple mips
	// with same extraction arm, find best fitting ligatiion arm;
	if (mipNamesForFamily_.at(mip.familyName_).size() > 1) {
		double bestScore = 0.0;
		seqInfo backSeq;
		uint32_t sizeOfBackSeq = 2
				* (mip.ligationArm_.size() + mip.ligBarcodeLen_ + mip.wiggleRoomArm_);
		if (sizeOfBackSeq < seq.mateSeqBase_.seq_.size()) {
			backSeq = seq.mateSeqBase_.getSubRead(
					seq.mateSeqBase_.seq_.size() - sizeOfBackSeq);
		} else {
			backSeq = seq.mateSeqBase_;
		}
		for (const auto & mipName : mipNamesForFamily_.at(mip.familyName_)) {
			const auto & otherMip = mips_.at(mipName);
			alignerObjForGroupDet.alignCacheLocal(backSeq, otherMip.ligationArmObj_);
			//normalize score to arm length
			double currentScore = alignerObjForGroupDet.parts_.score_
					/ static_cast<double>(len(otherMip.ligationArmObj_));
			auto armPosMotifCurrent = otherMip.getPossibleExtArmPos(seq.seqBase_);
			auto ligArmPosMotifCurrent = otherMip.getPossibleLigArmPos(seq.mateSeqBase_);
			//ensure that even if the ligation arm is better that the extension arm still fits
			//this could happen if there was a chimeric event that switched arms
			if (!armPosMotifCurrent.empty()
					&& !ligArmPosMotifCurrent.empty()) {
				if (currentScore > bestScore) {
					bestScore = currentScore;
					mip = mips_.at(mipName);
				}
			}
		}
	}
	return mip;
}

bool MipCollection::hasMipFamily(const std::string & mipFam) const {
	return njh::in(mipFam, mipFamilies_);
}

bool MipCollection::hasMipTarget(const std::string & mipTar) const {
	return njh::in(mipTar, mips_);
}


void MipCollection::writeMipArmsFile(const OutOptions & outOpts) const {
	OutputStream out(outOpts	);
	bool writeMinCaptureLength = true;
	bool writeSplitLengths = false;
	for(const auto & mip : mips_) {
		if(std::numeric_limits<uint32_t>::max() == mip.second.min_capture_length_) {
			writeMinCaptureLength = false;
		}
		if (0 != mip.second.splitR1Length_ || 0 != mip.second.splitR2Length_) {
			writeSplitLengths = true;
		}
	}
	out << "mip_id"
	<< "\t" << "mip_family"
	<< "\t" << "gene_name"
	<< "\t" << "mipset"
	<< "\t" << "extension_arm"
	<< "\t" << "ligation_arm"
	<< "\t" << "extension_barcode_length"
	<< "\t" << "ligation_barcode_length"
	<< "\t" << "pairOverlapStatusesAllowed";
	if(writeMinCaptureLength) {
		out << "\t" << "min_capture_length";
	}
	if (writeSplitLengths) {
		out << "\t" << "split_r1_length" << "\t" << "split_r2_length";
	}
	out << std::endl;
	auto mipNames = getExtractionMipTars();
	for (const auto & mipName : mipNames) {
		const auto & mip = *mips_.find(mipName);
		VecStr overlaps;
		if(mip.second.allowableStatuses.empty()) {
			overlaps.emplace_back("R1ENDSINR2");
		} else {
			for(const auto & stat : mip.second.allowableStatuses) {
				overlaps.emplace_back(PairedReadProcessor::getOverlapStatusStr(stat));
			}
		}
		out << mip.second.name_
				<< "\t" << mip.second.familyName_
				<< "\t" << mip.second.regionGroup_
				<< "\t" << mip.second.mipSet_
				<< "\t" << mip.second.extentionArm_
				<< "\t" << mip.second.ligationArm5_to_3prime_ //as written in arms tables, ligationArm_ is its reverse complement
				<< "\t" << mip.second.extBarcodeLen_
				<< "\t" << mip.second.ligBarcodeLen_
				<< "\t" << njh::conToStr(overlaps, ",");
		if (writeMinCaptureLength) {
			out << "\t" << mip.second.min_capture_length_;
		}
		if (writeSplitLengths) {
			auto cell = [](uint32_t cut) { return 0 == cut ? std::string("") : estd::to_string(cut); };
			out << "\t" << cell(mip.second.splitR1Length_) << "\t" << cell(mip.second.splitR2Length_);
		}
		out << std::endl;
	}
}


}  // namespace njhseq

