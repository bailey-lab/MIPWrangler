#pragma once
/*
 * ExpectedTargets.hpp
 *
 *  Find each mip's capture in a set of genomes and work out which read pair overlaps (stitching statuses) to expect
 *  for it, the way SeekDeep's genTargetInfoFromGenomes does for amplicons.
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
#include <SeekDeep/utils/extractTargetsFromGenomes.hpp>

namespace njhseq {

struct ExpectedTargetsPars {
	//! blastn (with the genomes' <genome>_blastdb databases) finds the arms much faster than bowtie2 does
	ExpectedTargetsPars() { extractPars_.useBlast = true; }
	extractBetweenSeqsPars extractPars_; //!< genome directory, primary and selected genomes, threads, errors allowed in the arms
	uint32_t readLength_ = 0; //!< length of the reads after the end trimming done before stitching
	uint32_t minOverlap_ = 10; //!< the least overlap stitching needs
	uint32_t window_ = 10; //!< fragments this close to the read length can stitch either way, for indels not in the genomes
	bfs::path outDir_; //!< where expectedTargets.tsv, overlapStatuses.txt and refSeqs.fasta go
	bool keepExtractions_ = false; //!< keep the per mip extraction directories
};

struct ExpectedTarget {
	std::string mip_;
	uint32_t uniqueSeqs_ = 0; //!< distinct captures found across the genomes
	uint32_t minFragment_ = 0; //!< extension barcode + capture with both arms + ligation barcode
	uint32_t maxFragment_ = 0;
	uint32_t minCapture_ = 0; //!< capture without the arms
	uint32_t maxCapture_ = 0;
	std::vector<PairedReadProcessor::ReadPairOverLapStatus> statuses_;
	bool someTooLongToOverlap_ = false; //!< the longest fragment can't overlap but the shortest can
};

/**@brief The read pair overlaps expected for fragments from minFragment to maxFragment bases
 *
 * R1EndsInR2 when a fragment is at least the read length, R1BeginsInR2 when shorter (the reads run past the
 * fragment end), PerfectOverlap when the range comes to the read length, NoOverlap when even the shortest fragment
 * is longer than 2 x read length - minOverlap. The range is widened by window first.
 */
std::vector<PairedReadProcessor::ReadPairOverLapStatus> expectedOverlapStatuses(uint32_t minFragment,
		uint32_t maxFragment, uint32_t readLength, uint32_t minOverlap, uint32_t window);

/**@brief Find the mips' captures in the genomes and work out their expected overlap statuses
 *
 * Writes to pars.outDir_: expectedTargets.tsv (one row per mip), overlapStatuses.txt (target, status, as SeekDeep
 * reads them) and refSeqs.fasta (the captures without arms, named by family). Mips not found in any genome are
 * left out of the result.
 */
std::map<std::string, ExpectedTarget> determineExpectedTargets(const MipCollection & mips, const ExpectedTargetsPars & pars);

/**@brief Set pairOverlapStatusesAllowed in an arms table from the expected targets
 *
 * @param armsFnp the arms table, rewritten in place
 * @param expected the expected targets
 * @param overwrite replace statuses already in the table, otherwise only empty or NA cells are filled
 * @return the number of mips whose statuses were set
 */
uint32_t setOverlapStatusesInArmsTable(const bfs::path & armsFnp, const std::map<std::string, ExpectedTarget> & expected, bool overwrite);

/**@brief The longest read in the first reads of some fastqs
 */
uint32_t measureReadLength(const std::vector<bfs::path> & fastqs, uint32_t readsPerFile = 1000);

/**@brief The fastqs grouped by their read length, the longest of their first reads
 */
std::map<uint32_t, std::vector<bfs::path>> measureReadLengths(const std::vector<bfs::path> & fastqs, uint32_t readsPerFile = 1000, uint32_t numThreads = 1);

std::string overlapStatusesStr(const std::vector<PairedReadProcessor::ReadPairOverLapStatus> & statuses);

/**@brief The status for a name as PairedReadProcessor::getOverlapStatusStr writes it (case doesn't matter)
 */
PairedReadProcessor::ReadPairOverLapStatus overlapStatusFromStr(const std::string & status);

}  // namespace njhseq
