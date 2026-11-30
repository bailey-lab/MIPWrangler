/*
 * ArmDimerDetector.cpp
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

#include "ArmDimerDetector.hpp"

namespace njhseq {

ArmDimerDetector::ArmDimerDetector(const MipCollection & mips, const VecStr & targets, uint32_t maxInsert, uint32_t allowableErrors, uint32_t maxOverlap) :
		maxInsert_(maxInsert), allowableErrors_(allowableErrors), maxOverlap_(maxOverlap) {
	for (int32_t offset = 0; offset <= static_cast<int32_t>(maxInsert_); ++offset) {
		offsets_.emplace_back(offset);
	}
	for (int32_t offset = -1; offset >= -static_cast<int32_t>(maxOverlap_); --offset) {
		offsets_.emplace_back(offset);
	}
	for (const auto & target : targets) {
		const auto & mip = mips.mips_.at(target);
		const auto & arm = mip.ligationArm_;
		uint32_t code = 0;
		//arms with ambiguity codes or motif syntax can't be looked up by k-mer, they're checked directly
		if (arm.size() != mip.ligationArmMotObj_.size() || !encode(arm, 0, code)) {
			unindexed_.emplace_back(&mip);
			continue;
		}
		ligArmIndex_[code].emplace_back(Anchor{&mip, 0});
		//a second k-mer so one sequencing error in the first doesn't hide the arm
		if (arm.size() >= 2 * kLen_ && encode(arm, kLen_, code)) {
			ligArmIndex_[code].emplace_back(Anchor{&mip, kLen_});
		}
	}
}

bool ArmDimerDetector::encode(const std::string & seq, size_t start, uint32_t & code) {
	if (start + kLen_ > seq.size()) {
		return false;
	}
	code = 0;
	for (size_t pos = start; pos < start + kLen_; ++pos) {
		code <<= 2U;
		switch (seq[pos]) {
		case 'A': break;
		case 'C': code |= 1U; break;
		case 'G': code |= 2U; break;
		case 'T': code |= 3U; break;
		default: return false;
		}
	}
	return true;
}

bool ArmDimerDetector::ligArmAt(const Mip & mip, const std::string & seq, size_t start) const {
	const auto & motObj = mip.ligationArmMotObj_;
	if (start + motObj.size() > seq.size()) {
		return false;
	}
	const auto score = motObj.scoreMotif(seq.begin() + start, seq.begin() + start + motObj.size());
	return score + errorsFor(mip) >= motObj.size();
}

bool ArmDimerDetector::plainArmAt(const std::string & arm, const std::string & seq, size_t start, uint32_t maxMismatches) {
	if (start + arm.size() > seq.size()) {
		return false;
	}
	uint32_t mismatches = 0;
	for (size_t pos = 0; pos < arm.size(); ++pos) {
		if (seq[start + pos] != arm[pos] && ++mismatches > maxMismatches) {
			return false;
		}
	}
	return true;
}

bool ArmDimerDetector::mateEndsInLigArm(const Mip & mip, const PairedRead & seq) {
	return !mip.getPossibleLigArmPos(seq.mateSeqBase_).empty();
}

bool ArmDimerDetector::mateIsDimer(const Mip & extMip, const Mip & ligMip, const PairedRead & seq) const {
	const auto & mate = seq.mateSeqBase_.seq_;
	const auto & extMotObj = extMip.extentionArmMotObj_;
	const auto & extArm = extMip.extentionArm_;
	const bool plainExtArm = extArm.size() == extMotObj.size() && std::string::npos == extArm.find_first_of("[]{}.");
	const int64_t extSize = static_cast<int64_t>(extMotObj.size());
	for (const auto & ligPos : ligMip.getPossibleLigArmPos(seq.mateSeqBase_)) {
		for (const int32_t offset : offsets_) {
			const int64_t start = static_cast<int64_t>(ligPos.pos_) - offset - extSize;
			if (start < 0) {
				continue;
			}
			if (offset < 0) {
				//overlapping arms: only the part of the extension arm before the ligation arm is there
				const uint32_t overlap = static_cast<uint32_t>(-offset);
				if (plainExtArm && overlap < extArm.size() &&
						plainArmAt(extArm.substr(0, extArm.size() - overlap), mate, start, errorsFor(extMip))) {
					return true;
				}
				continue;
			}
			const auto score = extMotObj.scoreMotif(mate.begin() + start, mate.begin() + start + extSize);
			if (score + errorsFor(extMip) >= extMotObj.size()) {
				return true;
			}
		}
	}
	return false;
}

ArmDimerDetector::Result ArmDimerDetector::detect(const PairedRead & seq, const Mip & extMip, size_t extArmPos) const {
	Result ret;
	if (std::numeric_limits<size_t>::max() == extArmPos) {
		const auto extPositions = extMip.getPossibleExtArmPos(seq.seqBase_);
		if (extPositions.empty()) {
			return ret;
		}
		extArmPos = extPositions.front().pos_;
	}
	const auto & r1 = seq.seqBase_.seq_;
	const int64_t armEnd = static_cast<int64_t>(extArmPos + extMip.extentionArmMotObj_.size());
	//most reads aren't dimers, so the same mip check runs on every read: a plain arm is compared base by base with an early stop
	const auto & ligArm = extMip.ligationArm_;
	const bool plainLigArm = ligArm.size() == extMip.ligationArmMotObj_.size() && std::string::npos == ligArm.find_first_of("[]{}.");
	const uint32_t maxMismatches = errorsFor(extMip);
	for (const int32_t insert : offsets_) {
		if (armEnd + insert < static_cast<int64_t>(extArmPos)) {
			break;
		}
		const size_t ligStart = armEnd + insert;
		const bool armHere = plainLigArm ? plainArmAt(ligArm, r1, ligStart, maxMismatches) : ligArmAt(extMip, r1, ligStart);
		if (armHere) {
			if (mateIsDimer(extMip, extMip, seq)) {
				ret.ligationArmMip_ = extMip.name_;
				ret.insert_ = insert;
				return ret;
			}
			break;
		}
	}
	//another mip's ligation arm, only counted when R2 agrees
	std::optional<bool> mateIsExtMip;
	const auto otherMipDimer = [&](const Mip & candidate, int32_t insert) {
		if (candidate.name_ == extMip.name_ || !ligArmAt(candidate, r1, armEnd + insert)) {
			return false;
		}
		if (!mateIsExtMip.has_value()) {
			mateIsExtMip = mateEndsInLigArm(extMip, seq);
		}
		return !*mateIsExtMip && mateIsDimer(extMip, candidate, seq);
	};
	for (const int32_t insert : offsets_) {
		if (armEnd + insert < static_cast<int64_t>(extArmPos)) {
			break;
		}
		for (const uint32_t offset : { 0U, kLen_ }) {
			uint32_t code = 0;
			if (!encode(r1, armEnd + insert + offset, code)) {
				continue;
			}
			const auto search = ligArmIndex_.find(code);
			if (ligArmIndex_.end() == search) {
				continue;
			}
			for (const auto & anchor : search->second) {
				if (anchor.offset_ == offset && otherMipDimer(*anchor.mip_, insert)) {
					ret.ligationArmMip_ = anchor.mip_->name_;
					ret.insert_ = insert;
					return ret;
				}
			}
		}
		for (const auto * mip : unindexed_) {
			if (otherMipDimer(*mip, insert)) {
				ret.ligationArmMip_ = mip->name_;
				ret.insert_ = insert;
				return ret;
			}
		}
	}
	return ret;
}

}  // namespace njhseq
