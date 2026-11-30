#pragma once
/*
 * ArmDimerDetector.hpp
 *
 *  Finds arm dimers: read pairs where a probe's extension arm is followed (almost) directly by a ligation arm,
 *  so there is no captured sequence. The two arms can also overlap by a few bases (the end of the extension arm is
 *  missing and the ligation arm starts early), which some mips make most of their dimers as. The ligation arm can be the same probe's (an empty probe) or another probe's
 *  (two probes joined together).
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

#include "mipster/common.h"
#include "mipster/objects/MipCollection.hpp"
#include <optional>

namespace njhseq {

class ArmDimerDetector {
public:
	/**@brief
	 *
	 * @param mips the mips
	 * @param targets the mip targets to look for (the ligation arms of all of them are checked)
	 * @param maxInsert the most bases allowed between the extension arm and the ligation arm
	 * @param allowableErrors the most mismatches allowed in each arm (never more than the mip's own allowance)
	 * @param maxOverlap the most bases the ligation arm can start before the end of the extension arm
	 */
	ArmDimerDetector(const MipCollection & mips, const VecStr & targets, uint32_t maxInsert, uint32_t allowableErrors, uint32_t maxOverlap = 0);

	struct Result {
		std::string ligationArmMip_; //!< the mip whose ligation arm follows the extension arm, empty if not a dimer
		int32_t insert_ = 0; //!< bases between the two arms, negative when they overlap
		[[nodiscard]] bool isDimer() const { return !ligationArmMip_.empty(); }
	};

	/**@brief Check a read pair assigned to extMip by its extension arm
	 *
	 * A ligation arm (reverse complement) starts within maxInsert bases after the extension arm in R1, and R2, which
	 * reads all of a dimer's short fragment, ends in that ligation arm with the extension arm within maxInsert bases
	 * before it. For another mip's ligation arm R2 also can't end in extMip's own ligation arm.
	 * Needing both reads keeps genuine captures from being counted: tandem repeats can look like the ligation arm
	 * right after the extension arm, and a tiled neighbour's ligation arm can sit there in the genome.
	 *
	 * @param seq the pair, with the mate reverse complemented as in extraction
	 * @param extMip the mip the pair was assigned to
	 * @param extArmPos where extMip's extension arm starts in R1 if already known (from assigning the pair), otherwise it's searched for
	 */
	[[nodiscard]] Result detect(const PairedRead & seq, const Mip & extMip, size_t extArmPos = std::numeric_limits<size_t>::max()) const;

private:
	static constexpr uint32_t kLen_ = 12;
	uint32_t maxInsert_;
	uint32_t allowableErrors_;
	uint32_t maxOverlap_;
	//! the offsets of the ligation arm from the end of the extension arm to try: 0, then the gaps, then the overlaps
	std::vector<int32_t> offsets_;
	struct Anchor {
		const Mip * mip_;
		uint32_t offset_; //!< where in the ligation arm the k-mer starts
	};
	std::unordered_map<uint32_t, std::vector<Anchor>> ligArmIndex_; //!< 2 bit encoded k-mers of the ligation arms, in target order
	std::vector<const Mip *> unindexed_; //!< ligation arms with non ACGT bases, checked directly

	[[nodiscard]] static bool encode(const std::string & seq, size_t start, uint32_t & code);
	[[nodiscard]] bool ligArmAt(const Mip & mip, const std::string & seq, size_t start) const;
	//! for an arm without motif syntax: compare bases directly, stopping once there are more mismatches than allowed
	[[nodiscard]] static bool plainArmAt(const std::string & arm, const std::string & seq, size_t start, uint32_t maxMismatches);
	[[nodiscard]] uint32_t errorsFor(const Mip & mip) const { return std::min(mip.allowableErrors_, allowableErrors_); }
	[[nodiscard]] static bool mateEndsInLigArm(const Mip & mip, const PairedRead & seq);
	//! the mate ends in ligMip's ligation arm with extMip's extension arm at most maxInsert_ bases before it (or overlapping it by at most maxOverlap_)
	[[nodiscard]] bool mateIsDimer(const Mip & extMip, const Mip & ligMip, const PairedRead & seq) const;
};

}  // namespace njhseq
