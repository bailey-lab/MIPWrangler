#pragma once
/*
 * MipAnalysisScripts.hpp
 *
 *  Writes the per-step bash scripts (scripts/run_*.sh) and the run_restOfAnalysis.sh driver
 *  for the legacy multi-step MIPWrangler pipeline.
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

namespace njhseq {

struct MipAnalysisScriptsPars {
	std::string program;           //!< the MIPWrangler executable to call
	bfs::path masterDir;
	bfs::path scriptsDir;
	uint32_t numThreads = 1;
	std::string mipServerName;
	bool includeExtraction = true; //!< false when extraction was already done (mipSetupAndExtractByArm)
	bool includeContamCorrection = true;
	bool keepIntermediateFiles = false;
	uint32_t allowableErrors = 6;
	uint32_t wiggleRoom = 0;
	uint32_t minCaptureLength = 30;
	bfs::path refDir;
	//! extra arguments appended verbatim to each step
	std::string extractionArgs;
	std::string barcodeCorrectionArgs;
	std::string contamCorrectionArgs;
	std::string clusteringArgs;
	std::string popClusteringArgs;
};

/**@brief Write scripts/run_*.sh for each step plus scripts/run_restOfAnalysis.sh
 *
 * Every step script runs with set -euo pipefail and passes "$@" through so a rerun can add
 * e.g. --overWriteLog --overWriteDirs. run_restOfAnalysis.sh stops at the first failing step
 * and exits non-zero.
 */
void writeMipAnalysisScripts(const MipAnalysisScriptsPars & pars);

struct MipSlimAnalysisScriptsPars {
	std::string program;             //!< the MIPWrangler executable to call
	bfs::path masterDir;
	bfs::path scriptsDir;
	uint32_t numThreads = 1;
	VecStr samples;
	VecStr mipFamilies;
	uint32_t familiesPerBatch = 64;
	bool noContamCorrection = false;
	uint32_t allowableErrors = 6;
	uint32_t wiggleRoom = 0;
	uint32_t minCaptureLength = 30;
	bfs::path samplesMeta;
	bfs::path expectedTargets;       //!< expectedTargets.tsv from --genomeDir, for mipMergeBatches' overlap report
	std::string processSampleArgs;   //!< extra arguments for mipProcessSample
	bool autoSplitCuts = false;      //!< run mipSplitCutLengths first and give its cuts to mipProcessSample
	uint32_t splitReadLength = 0;    //!< the longest cut for mipSplitCutLengths
	std::string splitCutArgs;        //!< extra arguments for mipSplitCutLengths
	std::string contamCorrectionArgs;
	std::string clusteringArgs;
	std::string popClusteringArgs;
};

/**@brief Write the scripts for the slim pipeline (mipProcessSample per sample, mipPopulationClusteringBatch per batch of
 * families, mipMergeBatches), the command files and scripts/runAnalysis.sh
 */
void writeMipSlimAnalysisScripts(const MipSlimAnalysisScriptsPars & pars);

}  // namespace njhseq
