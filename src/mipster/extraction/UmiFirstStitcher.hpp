#pragma once
/*
 * UmiFirstStitcher.hpp
 *
 *  Barcode (UMI) grouping before stitching: the read pairs of a target are grouped by their barcodes as read from
 *  the raw pairs, each group's R1s and mates are combined into one consensus pair, and only that pair is stitched,
 *  instead of stitching every pair and then making a consensus of the stitched reads.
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

#include "mipster/extraction/MipExtractor.hpp"
#include "mipster/filtering/BarcodeCorrector.hpp"
#include "mipster/extraction/HeldReadBudget.hpp"

namespace njhseq {

struct UmiStitchPars {
	uint32_t maxMismatches_{3}; //!< the most high quality bases a read can differ from its barcode's consensus by and still be part of it
	uint8_t hqQual_{20}; //!< bases with at least this quality count as mismatches
};

/**@brief A read pair held for grouping, without its names: the R1 and mate (as read, the mate already in R1's
 * orientation) bases and qualities packed in one string, rebuilt into a PairedRead only while its barcode is processed
 */
struct UmiPairRecord {
	explicit UmiPairRecord(const PairedRead & pair);

	std::string data_; //!< R1 bases, mate bases, R1 qualities, mate qualities
	uint16_t r1Len_ = 0;
	uint16_t mateLen_ = 0;
	bool mateRComplemented_ = false;

	PairedRead toPair() const;
	uint64_t bytes() const; //!< memory held, for the budget
};

//! held pairs of a target by extension barcode and ligation barcode
using UmiGroups = std::map<std::string, std::map<std::string, std::vector<UmiPairRecord>>>;

/**@brief Counts of the barcode grouping before stitching, over targets
 */
struct UmiStitchCounts {
	uint64_t groupedPairs_ = 0; //!< pairs grouped by barcode
	uint64_t umis_ = 0; //!< barcodes after down sampling and the ligation barcode filter
	uint64_t singletonUmis_ = 0; //!< barcodes with one pair
	uint64_t consensusUmis_ = 0; //!< barcodes stitched once, as a consensus pair
	uint64_t consensusPairs_ = 0; //!< pairs in those consensus pairs
	uint64_t inconsistentPairs_ = 0; //!< pairs that differed from their barcode's consensus, stitched on their own
	uint64_t inconsistentPassed_ = 0; //!< of those, the ones that passed, left out like the minority reads of a barcode
	uint64_t fallbackUmis_ = 0; //!< barcodes without a majority consensus, every pair stitched and corrected as before
	uint64_t consensusFailedUmis_ = 0; //!< barcodes whose consensus pair didn't stitch or pass, then every pair stitched as before
	uint64_t fallbackPairs_ = 0; //!< pairs of both kinds of barcode
	uint64_t ungroupedPairs_ = 0; //!< pairs without a ligation arm in the mate, stitched on their own
	uint64_t ungroupedPassedDropped_ = 0; //!< of those, the ones that passed, which aren't used
	uint64_t stitches_ = 0; //!< pairs (or consensus pairs) stitched

	void add(const UmiStitchCounts & other);
	Json::Value toJson() const;
};

/**@brief Hold a read that passed extraction for barcode correction, within budget (nullptr for no budget)
 */
void holdPassedRead(std::unordered_map<std::string, std::vector<seqInfo>> & passed, const std::string & target,
		const seqInfo & read, const Mip & mip, HeldReadBudget * budget, const HeldReadBudget::Evictor & evict);

/**@brief Free the reads of target whose barcode family the budget no longer keeps, returning the reads and bytes freed
 */
std::pair<uint64_t, uint64_t> evictThinnedReads(std::vector<seqInfo> & reads, const std::string & target, const Mip & mip,
		HeldReadBudget & budget);

/**@brief Keeps the reads that passed extraction by target, for barcode correction after stitching every pair
 */
class PassedReadSink : public MipExtractor::StitchedReadSink {
public:
	PassedReadSink(const MipCollection & mips, HeldReadBudget * budget);

	std::unordered_map<std::string, std::vector<seqInfo>> passed_;

	void unmatched(const PairedRead &) override {}
	void indeterminate(const PairedRead &) override {}
	void initialPair(const std::string &, const PairedRead &) override {}
	void failedStitch(const std::string &, const PairedRead &) override {}
	void stitched(const std::string & mipName, const seqInfo & read, bool passed) override;

private:
	const MipCollection & mips_;
	HeldReadBudget * budget_;
};

/**@brief Keeps the pairs assigned to stitchable mips by barcode, and the reads stitched during extraction (R1/R2 halves)
 */
class UmiGroupingSink : public MipExtractor::StitchedReadSink {
public:
	UmiGroupingSink(const MipCollection & mips, HeldReadBudget * budget);

	uint64_t ungroupedNotHeld_ = 0; //!< pairs without a ligation arm in the mate of thinned targets, not stitched or counted

	std::unordered_map<std::string, std::vector<seqInfo>> passed_; //!< reads that passed extraction, by target (R1/R2 halves)
	std::unordered_map<std::string, UmiGroups> groups_; //!< assigned pairs by target, extension barcode and ligation barcode
	std::unordered_map<std::string, std::vector<UmiPairRecord>> ungrouped_; //!< pairs whose mate has no ligation arm, by target
	//! barcodes of arm dimers by target and the mip whose ligation arm made the dimer
	std::unordered_map<std::string, std::map<std::string, std::unordered_set<std::string>>> dimerUmis_;

	void unmatched(const PairedRead &) override {}
	void indeterminate(const PairedRead &) override {}
	void initialPair(const std::string &, const PairedRead &) override {}
	void failedStitch(const std::string &, const PairedRead &) override {}
	void stitched(const std::string & mipName, const seqInfo & read, bool passed) override;
	void armDimer(const std::string & mipName, const PairedRead & seq) override;
	bool deferAssignedPair(const std::string & mipName, const PairedRead & seq) override;

private:
	const MipCollection & mips_;
	HeldReadBudget * budget_;

	std::pair<uint64_t, uint64_t> evict(const std::string & target);
};

/**@brief A consensus of reads that start (anchorEnd false) or end (true) at the same base: each base is the one with
 * the highest summed quality, with the mean quality of the reads that have it; the length is one at least half the reads reach
 */
seqInfo umiReadConsensus(const std::vector<const seqInfo *> & reads, bool anchorEnd);

/**@brief The high quality bases of read that differ from consensus, aligned at the start (anchorEnd false) or end (true)
 */
uint32_t umiReadMismatches(const seqInfo & read, const seqInfo & consensus, bool anchorEnd, uint8_t hqQual);

/**@brief Down sample, filter the ligation barcodes, make a consensus pair for each barcode, stitch and quality check it,
 * and give each passing barcode to onConsensus, as correctBarcodesForTarget would after stitching each pair
 *
 * Stitch and extraction counts go into exResults (every pair counted, a consensus pair as many times as it has pairs).
 * The pairs are freed as they're used.
 */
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
		const std::function<void(const std::shared_ptr<MippedRead> &, double)> & onConsensus);

}  // namespace njhseq
