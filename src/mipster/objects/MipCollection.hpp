#pragma once
/*
 * MipCollection.hpp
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
#include "mipster/objects/Mip.hpp"


namespace njhseq {

/**@brief Class to hold mip information about molecular barcodes and arms
 *
 */
class MipCollection {
public:

	/**@brief Construct with arm file and how many errors to allow in arms
	 *
	 * @param mipArmIdFile The id file that holds all the info for the mips
	 * @param allowableArmError The number of errors to allow in arms
	 */
	/**
	 * @param mipArmIdFile the mip arms table, or several separated by commas (e.g. combined panels)
	 * @param allowableArmError the number of errors allowed in the arms
	 */
	MipCollection(const bfs::path & mipArmIdFile, uint32_t allowableArmError);

	/**@brief read one or several (comma separated) mip arms tables into one table with all their columns
	 *
	 * @param mipArmIdFiles the tables
	 * @param rowSources the table each row came from
	 */
	static table readArmsTables(const bfs::path & mipArmIdFiles, VecStr & rowSources);
	/**@brief write one or several (comma separated) mip arms tables as one table */
	static void writeCombinedArmsTable(const bfs::path & mipArmIdFiles, const OutOptions & outOpts);

	bfs::path mipArmIdFnp_;/**< The file info was read from*/
	uint32_t allowableArmError_; /**< allowable error in the arms*/
	std::unordered_map<std::string, Mip> mips_; /**< Map to hold mip info, key is the mip target name*/
	std::unordered_map<std::string, VecStr> mipNamesForFamily_; /**< Map to hold mip target names for mip family*/
	VecStr mipFamilies_; /**< All mip family names*/

	VecStr getMipsForFamily(const std::string & family) const;
	VecStr getMipsForFamily(const VecStr & families) const;

	VecStr getMipTarsForRegion(const std::string & region) const;
	VecStr getMipTarsForRegions(const VecStr & regions) const;
	VecStr getMipFamsForRegion(const std::string & region) const;
	VecStr getMipFamsForRegions(const VecStr & regions) const;
	VecStr getMipRegions() const;
	VecStr getMipFamilies() const;
	VecStr getMipTars() const;
	VecStr getMipRegionsForFams(const VecStr & mipFams) const;

	/**@name Split targets
	 * A mip whose only allowed read pair overlap is NoOverlap can't be stitched, so each of its pairs is analysed as
	 * two halves: R1 after the extension arm and R2 before the ligation arm, as the targets <family>-R1 and
	 * <family>-R2 (mip ids with -R1/-R2 before _ref). They're made when the arms are read, so every program reading
	 * the same arms table has them; reads are only ever assigned to the parent mip.
	 */
	///@{
	std::unordered_map<std::string, std::pair<std::string, std::string>> splitTargetsOf_; //!< parent mip -> (R1 half, R2 half)
	std::unordered_map<std::string, std::pair<std::string, uint32_t>> splitParentOf_; //!< half -> (parent mip, 1 or 2)
	[[nodiscard]] bool isSplitTarget(const std::string & mipTar) const;
	[[nodiscard]] bool hasSplitTargets(const std::string & mipTar) const;
	//! all targets but the split halves, the ones reads are assigned to
	[[nodiscard]] VecStr getExtractionMipTars() const;
	/**@brief Set the halves' cut lengths from a table (mip_id, r1Cut, r2Cut; the splitCutLengths.tsv of mipSplitCutLengths)
	 * for the mips that don't have them in the arms table; rows for mips that aren't split are skipped
	 * @return the number of cuts set
	 */
	uint32_t setSplitCutLengths(const bfs::path & cutsFnp);
	//! the families plus the families of their split halves
	[[nodiscard]] VecStr addSplitFamilies(const VecStr & families) const;
	//! the families without the families of split halves, which go with their parent's family
	[[nodiscard]] VecStr removeSplitFamilies(const VecStr & families) const;
	[[nodiscard]] static std::string splitTargetName(const std::string & name, uint32_t readNum);
	///@}

	std::string getFamilyForTarget(const std::string & mipTarget) const;

	bool hasMipFamily(const std::string & mipFam) const;
	bool hasMipTarget(const std::string & mipTar) const;

	Mip determineBestMipInFamily(const seqInfo & read, Mip mip,
			aligner & alignerObjForGroupDet) const;

	Mip determineBestMipInFamily(const PairedRead & read, Mip mip,
			aligner & alignerObjForGroupDet) const;


	void setAllAllowableArmError(uint32_t allowableArmError);
	void setAllWiggleRoomInArm(uint32_t wiigleRoom);
	void setAllMinCaptureLength(uint32_t min_capture_length, bool force = false);

	void writeMipArmsFile(const OutOptions & outOpts) const;
};

}  // namespace njhseq

