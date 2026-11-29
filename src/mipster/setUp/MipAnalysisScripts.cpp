/*
 * MipAnalysisScripts.cpp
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

#include "MipAnalysisScripts.hpp"

namespace njhseq {

namespace {

void writeScript(const bfs::path & fnp, const std::string & body) {
	OutOptions opts(fnp);
	std::ofstream out;
	opts.openExecutableFile(out);
	out << "#!/usr/bin/env bash" << "\n";
	out << "set -euo pipefail" << "\n";
	out << body;
	if (!njh::endsWith(body, "\n")) {
		out << "\n";
	}
}

std::string withArgs(const std::string & cmd, const std::string & extra) {
	std::string ret = cmd;
	if (!extra.empty()) {
		ret += " " + extra;
	}
	return ret + " \"$@\"\n";
}

}  // namespace

void writeMipAnalysisScripts(const MipAnalysisScriptsPars & pars) {
	const auto masterDir = njh::files::normalize(pars.masterDir);
	const auto scriptsDir = njh::files::normalize(pars.scriptsDir);
	auto stepCmd = [&](const std::string & subCommand, const std::string & logName) {
		std::stringstream ss;
		ss << pars.program << " " << subCommand << " --masterDir " << masterDir
				<< " --numThreads " << pars.numThreads << " --logFile " << logName;
		return ss.str();
	};
	const std::string keep = pars.keepIntermediateFiles ? " --keepIntermediateFiles" : "";
	VecStr steps;

	if (pars.includeExtraction) {
		std::stringstream cmd;
		cmd << stepCmd("mipExtractByArmMultiple", "mipExtraction_run1")
				<< " --allowableErrors " << pars.allowableErrors
				<< " --wiggleRoom " << pars.wiggleRoom
				<< " --minCaptureLength " << pars.minCaptureLength << keep;
		writeScript(njh::files::make_path(scriptsDir, "run_mipExtractByArmMultiple.sh"),
				withArgs(cmd.str(), pars.extractionArgs));
		steps.emplace_back("run_mipExtractByArmMultiple.sh");
	}
	{
		//barcode correction re-finds the arms so it needs the same arm settings as extraction
		std::stringstream cmd;
		cmd << stepCmd("mipBarcodeCorrectionMultiple", "mipBarcodeCorrecting_run1")
				<< " --allowableErrors " << pars.allowableErrors
				<< " --wiggleRoom " << pars.wiggleRoom << keep;
		writeScript(njh::files::make_path(scriptsDir, "run_mipBarcodeCorrectionMultiple.sh"),
				withArgs(cmd.str(), pars.barcodeCorrectionArgs));
		steps.emplace_back("run_mipBarcodeCorrectionMultiple.sh");
	}
	{
		std::stringstream cmd;
		cmd << stepCmd("mipCorrectForContamWithSameBarcodesMultiple", "mipCorrectForContamWithSameBarcodes_run1");
		writeScript(njh::files::make_path(scriptsDir, "run_mipCorrectForContamWithSameBarcodesMultiple.sh"),
				withArgs(cmd.str(), pars.contamCorrectionArgs));
		if (pars.includeContamCorrection) {
			steps.emplace_back("run_mipCorrectForContamWithSameBarcodesMultiple.sh");
		}
	}
	{
		std::stringstream cmd;
		cmd << stepCmd("mipClusteringMultiple", "mipClustering_run1") << keep;
		writeScript(njh::files::make_path(scriptsDir, "run_mipClusteringMultiple.sh"),
				withArgs(cmd.str(), pars.clusteringArgs));
		steps.emplace_back("run_mipClusteringMultiple.sh");
	}
	{
		std::stringstream cmd;
		cmd << stepCmd("mipPopulationClusteringMultiple", "mipPopClustering_run1");
		if (!pars.refDir.empty()) {
			cmd << " --refDir " << njh::files::normalize(pars.refDir);
		}
		cmd << keep;
		writeScript(njh::files::make_path(scriptsDir, "run_mipPopulationClusteringMultiple.sh"),
				withArgs(cmd.str(), pars.popClusteringArgs));
		steps.emplace_back("run_mipPopulationClusteringMultiple.sh");
	}
	const std::string needServerNumber = R"(if [[ $# -ne 1 ]]; then
  echo "Illegal number of parameters, needs 1 argument, 1) name of mip server number" >&2
  exit 1
fi
)";
	{
		std::stringstream cmd;
		cmd << needServerNumber;
		cmd << pars.program << " mipAnalysisServerSetUp --masterDir " << masterDir
				<< " --numThreads " << pars.numThreads << " --name mip$1 --verbose\n";
		writeScript(njh::files::make_path(scriptsDir, "run_mipAnalysisServerSetUp.sh"), cmd.str());
	}
	{
		std::stringstream cmd;
		cmd << needServerNumber;
		cmd << "nohup " << pars.program << " mav --masterDir " << masterDir
				<< " --numThreads " << pars.numThreads
				<< " --port $((10000+$1)) --name mip$1 --verbose &\n";
		writeScript(njh::files::make_path(scriptsDir, "run_viewer.sh"), cmd.str());
	}
	{
		std::stringstream cmd;
		cmd << "# Runs the MIPWrangler analysis steps in order and stops at the first failure.\n";
		cmd << "# Extra arguments are passed to every analysis step, e.g. to rerun over an existing analysis:\n";
		cmd << "#   run_restOfAnalysis.sh --overWriteLog --overWriteDirs\n";
		cmd << "SCRIPTS=" << scriptsDir << "\n";
		cmd << R"(runStep(){
  local step=$1; shift
  echo "[$(date '+%F %T')] running ${step}"
  if ! "${SCRIPTS}/${step}" "$@"; then
    echo "[$(date '+%F %T')] FAILED: ${step}" >&2
    exit 1
  fi
}
)";
		for (const auto & step : steps) {
			cmd << "runStep " << step << " \"$@\"\n";
		}
		cmd << "runStep run_mipAnalysisServerSetUp.sh " << pars.mipServerName << "\n";
		cmd << "echo \"[$(date '+%F %T')] finished\"\n";
		writeScript(njh::files::make_path(scriptsDir, "run_restOfAnalysis.sh"), cmd.str());
	}
}

}  // namespace njhseq
