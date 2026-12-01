/*
 * BarcodeCorrector.cpp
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

#include "BarcodeCorrector.hpp"
#include "mipster/filtering/filtering.hpp"
#include <random>

namespace njhseq {

/**@brief A seed for down sampling that only depends on the given seed, sample and target (std::hash differs between platforms, FNV-1a doesn't)
 */
uint64_t stableDownSampleSeed(uint64_t seed, const std::string & sample, const std::string & target){
	uint64_t hash = 14695981039346656037ULL;
	auto add = [&hash](const std::string & str){
		for(const auto c : str){
			hash ^= static_cast<uint8_t>(c);
			hash *= 1099511628211ULL;
		}
		hash ^= 0xff;
		hash *= 1099511628211ULL;
	};
	add(estd::to_string(seed));
	add(sample);
	add(target);
	return hash;
}

void emitBarcodeConsensus(const MippedRead & correctedRead, const std::string & mipName,
		const std::string & mipFamily, const std::string & sampleName,
		BarcodeFilterStats::BarcodeFilterStat & tarStat, uint32_t & mipCorrectedNumber,
		const std::function<void(const std::shared_ptr<MippedRead> &, double)> & onConsensus) {
	tarStat.final_ += correctedRead.seqBase_.cnt_;
	tarStat.barCoverage_.push_back(std::round(correctedRead.seqBase_.cnt_));
	std::shared_ptr<MippedRead> topRead = std::make_shared<MippedRead>(
			seqInfo(correctedRead.seqBase_.name_, correctedRead.seqBase_.seq_,
					correctedRead.seqBase_.qual_));
	topRead->barInfo_ = std::make_shared<BarcodeInfo>(*(correctedRead.barInfo_));
	topRead->seqBase_.name_ = njh::pasteAsStr(mipCorrectedNumber,
			"[samp=", sampleName, ";",
			"mipTar=", mipName, ";",
			"mipFam=", mipFamily, ";",
			"bar=", topRead->barInfo_->fullBar_, ";",
			"readCnt=", correctedRead.seqBase_.cnt_, "]");
	topRead->updateName();
	topRead->appendName("_R" + estd::to_string(correctedRead.seqBase_.cnt_));
	++mipCorrectedNumber;
	onConsensus(topRead, correctedRead.seqBase_.cnt_);
}

BarcodeFilterStats::BarcodeFilterStat correctBarcodesForTarget(
		const MippedReadVisitor & forEachRead, const Mip & mip,
		const std::string & mipFamily, aligner & alignerObj,
		const SeqSetUpPars & setUpPars, const mipBarcodeCorrectionPars & pars,
		uint32_t & mipCorrectedNumber,
		const std::function<void(const std::shared_ptr<MippedRead> &, double)> & onConsensus) {
	const auto & mipName = mip.name_;
	BarcodeFilterStats::BarcodeFilterStat tarStat(mipName, mipFamily);
	//first pass: count the reads in each extension barcode family
	std::map<std::string, uint32_t> extBarReadCounts;
	{
		forEachRead([&](MippedRead & seq){
			++tarStat.initial_;
			++extBarReadCounts[mip.determineExtBarcode(seq.seqBase_).extBar_];
		});
	}
	//down sample by whole barcode families, so the families that are kept keep all their reads;
	//families are taken in a random order (seeded by the seed, sample and target so it's reproducible)
	//until at least downSampleAmount_ reads are kept
	std::unordered_set<std::string> extBarsKept;
	const bool downSampling = !pars.doNotDownSample_ && tarStat.initial_ > pars.downSampleAmount_;
	if (downSampling) {
		std::vector<std::pair<std::string, uint32_t>> fams(extBarReadCounts.begin(), extBarReadCounts.end());
		std::mt19937_64 gen(stableDownSampleSeed(pars.seed_, pars.sampleName, mipName));
		std::shuffle(fams.begin(), fams.end(), gen);
		uint64_t kept = 0;
		for (const auto & fam : fams) {
			if (kept >= pars.downSampleAmount_) {
				tarStat.downSampledOut_ += fam.second;
			} else {
				kept += fam.second;
				extBarsKept.emplace(fam.first);
			}
		}
	}

	//key1 ext bar, key2 lig bar, sorted so the barcodes are processed in the same order on every platform
	std::map<std::string,
			std::map<std::string,
					std::vector<std::shared_ptr<MippedRead>>> >sameBarcodes;
	uint32_t readCount = 0;
	//determine barcodes
	{
		forEachRead([&](MippedRead & seq){
			++readCount;
			if (setUpPars.debug_) {
				std::cout << "\rCurrently on " << readCount << " of " << tarStat.initial_
									<< " for " << mipName;
				std::cout.flush();
			}
			//this will both determine the barcodes and trim off the barcodes and the arms
			seq.barInfo_ = std::make_shared<BarcodeInfo>(mip.determineBarcodesTrim(seq.seqBase_));
			if(downSampling && !njh::in(seq.barInfo_->extBar_, extBarsKept)){
				return;
			}
			sameBarcodes[seq.barInfo_->extBar_][seq.barInfo_->ligBar_].push_back(std::make_shared<MippedRead>(seq));
		});
	}
	if (setUpPars.debug_) {
		std::cout << std::endl;
	}
	std::vector<std::vector<std::shared_ptr<MippedRead>>>readsPerBarcode;
	for (const auto & extBar : sameBarcodes) {
		if (setUpPars.debug_) {
			std::cout << "Currently on extension barcode: " << extBar.first
					<< " which has " << extBar.second.size() << " ligation barcode(s)"
					<< std::endl;
		}
		// if all second barcodes are the same just emplace the reads
		filterOnMultipleLigBar(extBar.second, readsPerBarcode, tarStat);
	}
	for (const auto & barReads : readsPerBarcode) {
		auto correctedRead = filterWithBarcodeCoverage(barReads, alignerObj,
				setUpPars, pars, tarStat);
		emitBarcodeConsensus(*correctedRead, mipName, mipFamily, pars.sampleName, tarStat, mipCorrectedNumber, onConsensus);
		if (setUpPars.debug_) {
			std::cout << "Done Adding barcode: "
					<< correctedRead->barInfo_->fullBar_ << std::endl;
		}
	}
	return tarStat;
}

}  // namespace njhseq
