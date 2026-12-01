#pragma once
/*
 * BarcodeCorrector.hpp
 *
 *  The barcode (UMI) correction of one mip target in one sample: group the reads by barcode and
 *  make a consensus read for each barcode, independent of where the reads come from or go.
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
#include "mipster/objects.h"
#include "mipster/parameters.h"
#include "mipster/info/filterStats/BarcodeFilterStats.hpp"

namespace njhseq {

/**@brief calls the given function on every read of a target, may be called more than once (each call must give the reads in the same order)
 */
using MippedReadVisitor = std::function<void(const std::function<void(MippedRead &)> &)>;

/**@brief A seed for down sampling that only depends on the given seed, sample and target (std::hash differs between platforms, FNV-1a doesn't)
 */
uint64_t stableDownSampleSeed(uint64_t seed, const std::string & sample, const std::string & target);

/**@brief Name a barcode's consensus read ([samp=;mipTar=;mipFam=;bar=;readCnt=]_R<readCnt>, numbered by mipCorrectedNumber), count it in tarStat and give it to onConsensus
 *
 * @param correctedRead the consensus, trimmed of arms and barcodes, with its barcodes in barInfo_ and its read count in seqBase_.cnt_
 */
void emitBarcodeConsensus(const MippedRead & correctedRead, const std::string & mipName,
		const std::string & mipFamily, const std::string & sampleName,
		BarcodeFilterStats::BarcodeFilterStat & tarStat, uint32_t & mipCorrectedNumber,
		const std::function<void(const std::shared_ptr<MippedRead> &, double)> & onConsensus);

/**@brief Barcode correct the extracted (stitched, still with arms and barcodes) reads of one mip target in one sample
 *
 * @param forEachRead gives the target's reads, called twice
 * @param mip the mip target
 * @param mipFamily the target's family
 * @param alignerObj aligner for comparing reads with the same barcode
 * @param setUpPars general parameters
 * @param pars barcode correction parameters (sample name, down sampling, identity)
 * @param mipCorrectedNumber the running number used to name the consensus reads of the family, increased for each consensus read
 * @param onConsensus called for each consensus read, in barcode order, with its read count; the read is named [samp=;mipTar=;mipFam=;bar=;readCnt=]_R<readCnt>
 * @return the filter stats for the target
 */
BarcodeFilterStats::BarcodeFilterStat correctBarcodesForTarget(
		const MippedReadVisitor & forEachRead, const Mip & mip,
		const std::string & mipFamily, aligner & alignerObj,
		const SeqSetUpPars & setUpPars, const mipBarcodeCorrectionPars & pars,
		uint32_t & mipCorrectedNumber,
		const std::function<void(const std::shared_ptr<MippedRead> &, double)> & onConsensus);

}  // namespace njhseq
