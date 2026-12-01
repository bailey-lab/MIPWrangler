#pragma once

/*
 * MipExtractor.hpp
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

#include "mipster/common.h"
#include "mipster/parameters.h"
#include "mipster/setUp.h"
#include "mipster/info.h"
#include <SeekDeep/objects/IlluminaUtils/PairedReadProcessor.hpp>

namespace njhseq {

class MipExtractor {
public:

	MipExtractor();

	MipExtractor(bool verbose);

	bool verbose_ = false;

	/**@brief What happened to a read pair assigned to a mip target
	 *
	 */
	struct AssignedPairOutcome {
		SinlgeMipExtractInfo::extractCase eCase_{SinlgeMipExtractInfo::extractCase::NONE};
		PairedReadProcessor::ReadPairOverLapStatus status_{PairedReadProcessor::ReadPairOverLapStatus::NONE};
		bool stitchFailed_ = false; //!< the stitch status isn't one allowed for the mip
		bool armsNoLongerMatch_ = false; //!< stitched but the extension arm can no longer be found
		bool passed_ = false; //!< passed all checks
		std::shared_ptr<seqInfo> stitched_; //!< the stitched read (when stitching succeeded) with meta data on why it failed or its barcodes
	};

	/**@brief Where the reads go during extraction, so extraction can write files (legacy) or keep reads in memory
	 *
	 */
	class StitchedReadSink {
	public:
		virtual ~StitchedReadSink() = default;
		virtual void unmatched(const PairedRead & seq) = 0;
		virtual void indeterminate(const PairedRead & seq) = 0;
		virtual void initialPair(const std::string & mipName, const PairedRead & seq) = 0;
		virtual void failedStitch(const std::string & mipName, const PairedRead & seq) = 0;
		//! an arm dimer, by default handled like a pair that failed stitching
		virtual void armDimer(const std::string & mipName, const PairedRead & seq) { failedStitch(mipName, seq); }
		virtual void stitched(const std::string & mipName, const seqInfo & read, bool passed) = 0;
		/**@brief Offered each pair assigned to a stitchable mip after the arm dimer check; return true to keep it and stitch it
		 * later (e.g. once per UMI), it's then not stitched or counted by extraction
		 */
		virtual bool deferAssignedPair(const std::string & /*mipName*/, const PairedRead & /*seq*/) { return false; }
	};

	/**@brief Stitch a pair assigned to mip and quality check the stitched read, as extraction does for each pair
	 *
	 * counts gets the stitch status; failed reads get why in their names, passed reads their barcodes
	 */
	static AssignedPairOutcome stitchAssignedPair(PairedRead & seq, const Mip & mip,
			PairedReadProcessor & pProcessor,
			PairedReadProcessor::ProcessedResultsCounts & counts,
			aligner & alignerObjForStitching, const QualFilteringPars & qFilPars);

	/**@name Assigning a pair to a mip
	 * Used by extraction and by mipSplitCutLengths, so both assign pairs the same way
	 */
	///@{
	//! mip -> (extension arm positions in R1, ligation arm positions in the mate)
	using PossibleArms = std::map<std::string, std::pair<std::vector<Mip::ArmPosScore>, std::vector<Mip::ArmPosScore>>>;
	//! mip -> extension arm positions in R1
	using PossibleExtArms = std::map<std::string, std::vector<Mip::ArmPosScore>>;
	//! the mips whose extension arm is in R1 (possibleExtArms) and of those the ones whose ligation arm is also in the mate (possibleArms)
	static void findPossibleArms(const PairedRead & seq, const std::vector<const Mip *> & targetMips,
			PossibleArms & possibleArms, PossibleExtArms & possibleExtArms);
	//! the best extension and ligation arm scores of one mip's matches
	static std::pair<uint32_t, uint32_t> bestArmScores(const PossibleArms::mapped_type & possible);
	//! the mips of possibleArms with the best extension + ligation arm score
	static VecStr bestArmMatches(const PossibleArms & possibleArms);
	///@}

	/**@name R1/R2 halves of mips that aren't stitched
	 * A half is laid out like a stitched read: the extension barcode and arm from R1, a stretch of R1 right after the
	 * extension arm (R1 half) or of the mate right before the ligation arm (R2 half), then the ligation arm and barcode
	 * from the mate. The half is cut to a number of read bases, barcode and arm included.
	 */
	///@{
	struct SplitHalfLayout {
		bool found_ = false; //!< both arms were found
		size_t armEnd_ = 0; //!< end of the extension arm in R1
		size_t ligStart_ = 0; //!< start of the ligation arm in the mate
		size_t ligEnd_ = 0; //!< end of the ligation barcode in the mate
	};
	[[nodiscard]] static SplitHalfLayout splitHalfLayout(const PairedRead & seq, const Mip & parent);
	/**@brief The stretch a half cut to cut read bases takes from R1 (readNum 1) or the mate (2)
	 * @return false when the read is too short for the cut (the half fails as MINLENBAD)
	 */
	[[nodiscard]] static bool splitHalfPart(const PairedRead & seq, const Mip & parent, const SplitHalfLayout & layout,
			uint32_t readNum, uint32_t cut, size_t & partStart, size_t & partLen);
	///@}

	struct StitchExtractionResults {
		explicit StitchExtractionResults(const std::string & sampleName) : stats_(sampleName) {}
		MipExtractionStats stats_;
		std::unordered_map<std::string, PairedReadProcessor::ProcessedResultsCounts> pairStitchingCounts_;
		uint64_t totalPairs_ = 0;
		//! arm dimers, mip target (by extension arm) -> mip whose ligation arm follows it -> pairs
		std::map<std::string, std::map<std::string, uint32_t>> armDimers_;
	};

	/**@brief Assign each read pair of a sample to a mip target, stitch it and quality check it, sending every read to sink
	 *
	 * @param sampleIOOpts the sample's paired end input files
	 * @param mips the mip arm info
	 * @param allMipTargets the mip targets to look for
	 * @param alignerObjForFamilyDet aligner used to pick between mips of the same family
	 * @param alignerObjForStitching aligner used to stitch the pairs
	 * @param pars extraction parameters
	 * @param sink where the reads go
	 * @return the extraction and stitching counts
	 */
	StitchExtractionResults extractStitchToSink(const std::vector<SeqIOOptions> & sampleIOOpts,
			const MipCollection & mips,
			const VecStr & allMipTargets,
			aligner & alignerObjForFamilyDet,
			aligner & alignerObjForStitching,
			const mipIllumArmExtractionPars & pars,
			StitchedReadSink & sink);

	/**@brief
	 *
	 * @param sampleIOOpts a vector of paired end sequence IO options for all samples
	 * @param mipMaster the master of the MIPs with all the info
	 * @param alignerObjForFamilyDet an aligner used to help determine which family a mip goes with
	 * @param pars the parameters for this type of extractions
	 * @param qFilPars the quality parameters for filtering
	 *
	 *
	 * @todo for the paired end reads it assumes the mate has reverse complement for now, this is a carry over when this was ported for single end sequencing, should move to not having to do this
	 *
	 */
	void extractFilterSampleForMipsPaired(const std::vector<SeqIOOptions> & sampleIOOpts,
			const SetUpMaster & mipMaster,
			aligner & alignerObjForFamilyDet,
			const mipIllumArmExtractionPars & pars);

	void extractFilterSampleForMipsPairedStitch(const std::vector<SeqIOOptions> & sampleIOOpts,
			const SetUpMaster & mipMaster,
			aligner & alignerObjForFamilyDet,
			aligner & alignerObjForStitching,
			const mipIllumArmExtractionPars & pars);

};

} /* namespace njhseq */

