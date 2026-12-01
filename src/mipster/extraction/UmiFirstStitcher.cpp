/*
 * UmiFirstStitcher.cpp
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

#include "UmiFirstStitcher.hpp"
#include "mipster/filtering/filtering.hpp"

#include <array>
#include <limits>
#include <numeric>
#include <random>

namespace njhseq {

void UmiStitchCounts::add(const UmiStitchCounts & other) {
	groupedPairs_ += other.groupedPairs_;
	umis_ += other.umis_;
	singletonUmis_ += other.singletonUmis_;
	consensusUmis_ += other.consensusUmis_;
	consensusPairs_ += other.consensusPairs_;
	inconsistentPairs_ += other.inconsistentPairs_;
	inconsistentPassed_ += other.inconsistentPassed_;
	fallbackUmis_ += other.fallbackUmis_;
	fallbackPairs_ += other.fallbackPairs_;
	consensusFailedUmis_ += other.consensusFailedUmis_;
	ungroupedPairs_ += other.ungroupedPairs_;
	ungroupedPassedDropped_ += other.ungroupedPassedDropped_;
	stitches_ += other.stitches_;
}

Json::Value UmiStitchCounts::toJson() const {
	Json::Value ret;
	ret["groupedPairs"] = njh::json::toJson(groupedPairs_);
	ret["umis"] = njh::json::toJson(umis_);
	ret["singletonUmis"] = njh::json::toJson(singletonUmis_);
	ret["consensusUmis"] = njh::json::toJson(consensusUmis_);
	ret["consensusPairs"] = njh::json::toJson(consensusPairs_);
	ret["inconsistentPairs"] = njh::json::toJson(inconsistentPairs_);
	ret["inconsistentPassed"] = njh::json::toJson(inconsistentPassed_);
	ret["fallbackUmis"] = njh::json::toJson(fallbackUmis_);
	ret["fallbackPairs"] = njh::json::toJson(fallbackPairs_);
	ret["consensusFailedUmis"] = njh::json::toJson(consensusFailedUmis_);
	ret["ungroupedPairs"] = njh::json::toJson(ungroupedPairs_);
	ret["ungroupedPassedDropped"] = njh::json::toJson(ungroupedPassedDropped_);
	ret["stitches"] = njh::json::toJson(stitches_);
	return ret;
}

UmiPairRecord::UmiPairRecord(const PairedRead & pair) :
		r1Len_(static_cast<uint16_t>(pair.seqBase_.seq_.size())),
		mateLen_(static_cast<uint16_t>(pair.mateSeqBase_.seq_.size())),
		mateRComplemented_(pair.mateRComplemented_) {
	if (pair.seqBase_.seq_.size() > std::numeric_limits<uint16_t>::max() ||
			pair.mateSeqBase_.seq_.size() > std::numeric_limits<uint16_t>::max()) {
		throw std::runtime_error(njh::pasteAsStr(__PRETTY_FUNCTION__, ", error reads longer than ",
				std::numeric_limits<uint16_t>::max(), " can't be grouped by barcode"));
	}
	data_.reserve(2 * (r1Len_ + mateLen_));
	data_.append(pair.seqBase_.seq_);
	data_.append(pair.mateSeqBase_.seq_);
	data_.append(pair.seqBase_.qual_.begin(), pair.seqBase_.qual_.end());
	data_.append(pair.mateSeqBase_.qual_.begin(), pair.mateSeqBase_.qual_.end());
}

PairedRead UmiPairRecord::toPair() const {
	const size_t qualStart = r1Len_ + mateLen_;
	seqInfo r1("r1", data_.substr(0, r1Len_),
			std::vector<uint8_t>(data_.begin() + qualStart, data_.begin() + qualStart + r1Len_), 1, 0);
	seqInfo mate("r2", data_.substr(r1Len_, mateLen_),
			std::vector<uint8_t>(data_.begin() + qualStart + r1Len_, data_.end()), 1, 0);
	PairedRead ret(r1, mate, false);
	ret.mateRComplemented_ = mateRComplemented_;
	return ret;
}

uint64_t UmiPairRecord::bytes() const {
	return sizeof(UmiPairRecord) + data_.capacity() + 48;
}

void holdPassedRead(std::unordered_map<std::string, std::vector<seqInfo>> & passed, const std::string & target,
		const seqInfo & read, const Mip & mip, HeldReadBudget * budget, const HeldReadBudget::Evictor & evict) {
	if (nullptr == budget) {
		passed[target].emplace_back(read);
		return;
	}
	if (!budget->admit(target, mip.determineExtBarcode(read).extBar_)) {
		return;
	}
	auto & reads = passed[target];
	reads.emplace_back(read);
	budget->held(target, HeldReadBudget::bytesOf(reads.back()), evict);
}

std::pair<uint64_t, uint64_t> evictThinnedReads(std::vector<seqInfo> & reads, const std::string & target, const Mip & mip,
		HeldReadBudget & budget) {
	std::pair<uint64_t, uint64_t> freed{0, 0};
	auto keptEnd = std::remove_if(reads.begin(), reads.end(), [&](const seqInfo & read) {
		if (budget.keeps(target, mip.determineExtBarcode(read).extBar_)) {
			return false;
		}
		++freed.first;
		freed.second += HeldReadBudget::bytesOf(read);
		return true;
	});
	reads.erase(keptEnd, reads.end());
	reads.shrink_to_fit();
	return freed;
}

PassedReadSink::PassedReadSink(const MipCollection & mips, HeldReadBudget * budget) : mips_(mips), budget_(budget) {}

void PassedReadSink::stitched(const std::string & mipName, const seqInfo & read, bool passed) {
	if (!passed) {
		return;
	}
	holdPassedRead(passed_, mipName, read, mips_.mips_.at(mipName), budget_, [this](const std::string & target) {
		auto found = passed_.find(target);
		return passed_.end() == found ? std::pair<uint64_t, uint64_t>{0, 0} :
				evictThinnedReads(found->second, target, mips_.mips_.at(target), *budget_);
	});
}

UmiGroupingSink::UmiGroupingSink(const MipCollection & mips, HeldReadBudget * budget) : mips_(mips), budget_(budget) {}

std::pair<uint64_t, uint64_t> UmiGroupingSink::evict(const std::string & target) {
	std::pair<uint64_t, uint64_t> freed{0, 0};
	if (auto groups = groups_.find(target); groups_.end() != groups) {
		for (auto ext = groups->second.begin(); ext != groups->second.end();) {
			if (budget_->keeps(target, ext->first)) {
				++ext;
				continue;
			}
			for (const auto & lig : ext->second) {
				for (const auto & record : lig.second) {
					++freed.first;
					freed.second += record.bytes();
				}
			}
			ext = groups->second.erase(ext);
		}
	}
	//pairs without a ligation arm are only stitched to be counted, a thinned target doesn't keep them
	if (auto ungrouped = ungrouped_.find(target); ungrouped_.end() != ungrouped) {
		for (const auto & record : ungrouped->second) {
			freed.second += record.bytes();
		}
		ungroupedNotHeld_ += ungrouped->second.size();
		std::vector<UmiPairRecord>().swap(ungrouped->second);
	}
	if (auto passed = passed_.find(target); passed_.end() != passed) {
		const auto passedFreed = evictThinnedReads(passed->second, target, mips_.mips_.at(target), *budget_);
		freed.first += passedFreed.first;
		freed.second += passedFreed.second;
	}
	return freed;
}

void UmiGroupingSink::stitched(const std::string & mipName, const seqInfo & read, bool passed) {
	if (passed) {
		holdPassedRead(passed_, mipName, read, mips_.mips_.at(mipName), budget_,
				[this](const std::string & target) { return evict(target); });
	}
}

void UmiGroupingSink::armDimer(const std::string & mipName, const PairedRead & seq) {
	std::string partner = mipName;
	if (MetaDataInName::nameHasMetaData(seq.seqBase_.name_)) {
		MetaDataInName meta(seq.seqBase_.name_);
		if (meta.containsMeta("armDimer")) {
			partner = meta.getMeta("armDimer");
		}
	}
	std::string umi = "NA";
	try {
		const auto & mip = mips_.mips_.at(mipName);
		auto bar = mip.determineExtBarcode(seq.seqBase_);
		const auto & partnerMip = mips_.mips_.at(partner);
		if (partnerMip.ligBarcodeLen_ > 0 && !partnerMip.getPossibleLigArmPos(seq.mateSeqBase_).empty()) {
			partnerMip.determineLigBarcode(seq.mateSeqBase_, bar);
		}
		bar.setFullBar();
		umi = bar.fullBar_;
	} catch (const std::exception &) {
		//the barcodes couldn't be read, counted under NA
	}
	dimerUmis_[mipName][partner].emplace(umi);
}

bool UmiGroupingSink::deferAssignedPair(const std::string & mipName, const PairedRead & seq) {
	const auto & mip = mips_.mips_.at(mipName);
	auto evictor = [this](const std::string & target) { return evict(target); };
	if (mip.getPossibleExtArmPos(seq.seqBase_).empty() || mip.getPossibleLigArmPos(seq.mateSeqBase_).empty()) {
		if (nullptr != budget_ && budget_->isThinned(mipName)) {
			++ungroupedNotHeld_;
			return true;
		}
		auto & ungrouped = ungrouped_[mipName];
		ungrouped.emplace_back(seq);
		if (nullptr != budget_) {
			//counted in the bytes but not the target's reads, they're not barcode families
			budget_->held(mipName, ungrouped.back().bytes(), evictor, false);
		}
		return true;
	}
	auto bar = mip.determineExtBarcode(seq.seqBase_);
	if (nullptr != budget_ && !budget_->admit(mipName, bar.extBar_)) {
		return true;
	}
	mip.determineLigBarcode(seq.mateSeqBase_, bar);
	auto & group = groups_[mipName][bar.extBar_][bar.ligBar_];
	group.emplace_back(seq);
	if (nullptr != budget_) {
		budget_->held(mipName, group.back().bytes(), evictor);
	}
	return true;
}

namespace {

size_t umiBaseIdx(char c) {
	switch (c) {
	case 'A': return 0;
	case 'C': return 1;
	case 'G': return 2;
	case 'T': return 3;
	default: return 4;
	}
}

constexpr std::array<char, 5> umiBases{'A', 'C', 'G', 'T', 'N'};

/**@brief the position in a read of length readLen of consensus position i, false if the read doesn't cover it
 */
bool umiReadPos(size_t readLen, size_t consLen, size_t i, bool anchorEnd, size_t & pos) {
	if (anchorEnd) {
		if (readLen + i < consLen) {
			return false;
		}
		pos = readLen + i - consLen;
		return pos < readLen;
	}
	pos = i;
	return i < readLen;
}

}  // namespace

seqInfo umiReadConsensus(const std::vector<const seqInfo *> & reads, bool anchorEnd) {
	std::vector<size_t> lens;
	lens.reserve(reads.size());
	for (const auto * read : reads) {
		lens.emplace_back(read->seq_.size());
	}
	std::sort(lens.begin(), lens.end(), std::greater<>());
	const size_t consLen = lens[(lens.size() - 1) / 2];
	std::string seq(consLen, 'N');
	std::vector<uint8_t> qual(consLen, 0);
	for (size_t i = 0; i < consLen; ++i) {
		std::array<uint32_t, 5> qualSum{};
		std::array<uint32_t, 5> count{};
		for (const auto * read : reads) {
			size_t pos = 0;
			if (!umiReadPos(read->seq_.size(), consLen, i, anchorEnd, pos)) {
				continue;
			}
			const auto base = umiBaseIdx(read->seq_[pos]);
			qualSum[base] += read->qual_[pos];
			++count[base];
		}
		size_t best = 4;
		bool found = false;
		for (size_t base = 0; base < umiBases.size(); ++base) {
			if (count[base] > 0 && (!found || qualSum[base] > qualSum[best])) {
				best = base;
				found = true;
			}
		}
		seq[i] = umiBases[best];
		qual[i] = count[best] > 0 ? static_cast<uint8_t>(std::lround(static_cast<double>(qualSum[best]) / count[best])) : 0;
	}
	return seqInfo(reads.front()->name_, seq, qual);
}

uint32_t umiReadMismatches(const seqInfo & read, const seqInfo & consensus, bool anchorEnd, uint8_t hqQual) {
	uint32_t mismatches = 0;
	for (size_t i = 0; i < consensus.seq_.size(); ++i) {
		size_t pos = 0;
		if (!umiReadPos(read.seq_.size(), consensus.seq_.size(), i, anchorEnd, pos)) {
			continue;
		}
		if (read.qual_[pos] >= hqQual && 'N' != consensus.seq_[i] && read.seq_[pos] != consensus.seq_[i]) {
			++mismatches;
		}
	}
	return mismatches;
}

BarcodeFilterStats::BarcodeFilterStat umiFirstCorrectTarget(
		UmiGroups & groups,
		std::vector<UmiPairRecord> & ungrouped,
		const Mip & mip, const std::string & mipFamily,
		PairedReadProcessor & pProcessor, aligner & alignerObjForStitching,
		const QualFilteringPars & qFilPars,
		aligner & alignerObjForBarcodes, const SeqSetUpPars & setUpPars, const mipBarcodeCorrectionPars & barPars,
		const UmiStitchPars & umiPars,
		MipExtractor::StitchExtractionResults & exResults,
		UmiStitchCounts & counts,
		uint32_t & mipCorrectedNumber,
		const std::function<void(const std::shared_ptr<MippedRead> &, double)> & onConsensus) {
	const auto & mipName = mip.name_;
	BarcodeFilterStats::BarcodeFilterStat tarStat(mipName, mipFamily);
	auto & stitchCounts = exResults.pairStitchingCounts_[mipName];
	auto stitchOne = [&](PairedRead & pair) {
		++counts.stitches_;
		auto outcome = MipExtractor::stitchAssignedPair(pair, mip, pProcessor, stitchCounts, alignerObjForStitching, qFilPars);
		exResults.stats_.increaseCount(mipName, outcome.eCase_);
		return outcome;
	};
	auto toMipped = [&mip](const seqInfo & stitched, double cnt) {
		auto ret = std::make_shared<MippedRead>(stitched);
		ret->seqBase_.cnt_ = cnt;
		ret->barInfo_ = std::make_shared<BarcodeInfo>(mip.determineBarcodesTrim(ret->seqBase_));
		return ret;
	};
	auto emit = [&](const MippedRead & read) {
		emitBarcodeConsensus(read, mipName, mipFamily, barPars.sampleName, tarStat, mipCorrectedNumber, onConsensus);
	};

	//pairs without the ligation arm in the mate can't be grouped, they're stitched (and mostly fail the ligation arm check)
	for (const auto & record : ungrouped) {
		++counts.ungroupedPairs_;
		auto pair = record.toPair();
		if (stitchOne(pair).passed_) {
			++counts.ungroupedPassedDropped_;
		}
	}
	std::vector<UmiPairRecord>().swap(ungrouped);

	for (const auto & ext : groups) {
		for (const auto & lig : ext.second) {
			tarStat.initial_ += lig.second.size();
		}
	}
	counts.groupedPairs_ += tarStat.initial_;
	//down sample by whole extension barcode families, as correctBarcodesForTarget does but counting pairs
	std::unordered_set<std::string> extBarsKept;
	const bool downSampling = !barPars.doNotDownSample_ && tarStat.initial_ > barPars.downSampleAmount_;
	if (downSampling) {
		std::vector<std::pair<std::string, uint32_t>> fams;
		for (const auto & ext : groups) {
			uint32_t pairs = 0;
			for (const auto & lig : ext.second) {
				pairs += lig.second.size();
			}
			fams.emplace_back(ext.first, pairs);
		}
		std::mt19937_64 gen(stableDownSampleSeed(barPars.seed_, barPars.sampleName, mipName));
		std::shuffle(fams.begin(), fams.end(), gen);
		uint64_t kept = 0;
		for (const auto & fam : fams) {
			if (kept >= barPars.downSampleAmount_) {
				tarStat.downSampledOut_ += fam.second;
			} else {
				kept += fam.second;
				extBarsKept.emplace(fam.first);
			}
		}
	}

	auto processGroup = [&](const std::vector<UmiPairRecord> & records) {
		std::vector<PairedRead> pairs;
		pairs.reserve(records.size());
		for (const auto & record : records) {
			pairs.emplace_back(record.toPair());
		}
		const size_t n = pairs.size();
		if (1 == n) {
			++counts.singletonUmis_;
			auto outcome = stitchOne(pairs.front());
			if (outcome.passed_) {
				emit(*toMipped(*outcome.stitched_, 1));
			}
			return;
		}
		//reads that pass the quality fraction check make the consensus, as only stitched reads that pass are corrected
		//by default; all of them when none pass
		auto passingOrAll = [&qFilPars](std::vector<const seqInfo *> reads) {
			if (!qFilPars.checkingQFrac_) {
				return reads;
			}
			std::vector<const seqInfo *> passing;
			for (const auto * read : reads) {
				if (read->getQualCheck(qFilPars.qualCheck_) >= qFilPars.qualCheckCutOff_) {
					passing.emplace_back(read);
				}
			}
			return passing.empty() ? reads : passing;
		};
		auto buildConsensus = [&pairs, &passingOrAll](const std::vector<size_t> & members) {
			std::vector<const seqInfo *> r1s;
			std::vector<const seqInfo *> mates;
			for (const auto member : members) {
				r1s.emplace_back(&pairs[member].seqBase_);
				mates.emplace_back(&pairs[member].mateSeqBase_);
			}
			r1s = passingOrAll(r1s);
			mates = passingOrAll(mates);
			PairedRead consensus = pairs[members.front()];
			consensus.seqBase_ = umiReadConsensus(r1s, false);
			consensus.mateSeqBase_ = umiReadConsensus(mates, true);
			return consensus;
		};
		std::vector<size_t> all(n);
		std::iota(all.begin(), all.end(), 0);
		auto consistentWith = [&](const PairedRead & consensus) {
			std::vector<size_t> ret;
			for (const auto member : all) {
				if (umiReadMismatches(pairs[member].seqBase_, consensus.seqBase_, false, umiPars.hqQual_) <= umiPars.maxMismatches_ &&
						umiReadMismatches(pairs[member].mateSeqBase_, consensus.mateSeqBase_, true, umiPars.hqQual_) <= umiPars.maxMismatches_) {
					ret.emplace_back(member);
				}
			}
			return ret;
		};
		auto consensus = buildConsensus(all);
		auto consistent = consistentWith(consensus);
		if (consistent.size() < n && consistent.size() * 2 > n) {
			//again without the pairs that differ, so they don't pull the consensus
			consensus = buildConsensus(consistent);
			consistent = consistentWith(consensus);
		}
		if (consistent.size() * 2 > n) {
			++counts.stitches_;
			PairedReadProcessor::ProcessedResultsCounts once;
			auto outcome = MipExtractor::stitchAssignedPair(consensus, mip, pProcessor, once, alignerObjForStitching, qFilPars);
			if (outcome.passed_) {
				++counts.consensusUmis_;
				counts.consensusPairs_ += consistent.size();
				for (size_t pair = 0; pair < consistent.size(); ++pair) {
					stitchCounts.addOther(once);
					exResults.stats_.increaseCount(mipName, outcome.eCase_);
				}
				//the pairs that differ are stitched on their own; if they pass they're the barcode's minority reads
				std::vector<bool> inConsensus(n, false);
				for (const auto member : consistent) {
					inConsensus[member] = true;
				}
				for (size_t member = 0; member < n; ++member) {
					if (inConsensus[member]) {
						continue;
					}
					++counts.inconsistentPairs_;
					if (stitchOne(pairs[member]).passed_) {
						++counts.inconsistentPassed_;
						++tarStat.barFilter_;
					}
				}
				emit(*toMipped(*outcome.stitched_, consistent.size()));
				return;
			}
			//the consensus didn't stitch or pass; one of the pairs on its own might, as it would without grouping
			++counts.consensusFailedUmis_;
		} else {
			++counts.fallbackUmis_;
		}
		//no majority (or the consensus failed), stitch every pair and correct the barcode from the stitched reads as before
		counts.fallbackPairs_ += n;
		std::vector<std::shared_ptr<MippedRead>> passed;
		for (auto & pair : pairs) {
			auto outcome = stitchOne(pair);
			if (outcome.passed_) {
				passed.emplace_back(toMipped(*outcome.stitched_, 1));
			}
		}
		if (!passed.empty()) {
			emit(*filterWithBarcodeCoverage(passed, alignerObjForBarcodes, setUpPars, barPars, tarStat));
		}
	};

	for (auto & ext : groups) {
		if (downSampling && !njh::in(ext.first, extBarsKept)) {
			for (auto & lig : ext.second) {
				std::vector<UmiPairRecord>().swap(lig.second);
			}
			continue;
		}
		size_t most = 0;
		for (const auto & lig : ext.second) {
			most = std::max(most, lig.second.size());
		}
		for (auto & lig : ext.second) {
			if (lig.second.size() != most) {
				tarStat.ligBarFilter_ += lig.second.size();
			} else {
				++counts.umis_;
				processGroup(lig.second);
			}
			std::vector<UmiPairRecord>().swap(lig.second);
		}
	}
	return tarStat;
}

}  // namespace njhseq
