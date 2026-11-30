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

void writeMipSlimAnalysisScripts(const MipSlimAnalysisScriptsPars & pars) {
	const auto masterDir = njh::files::normalize(pars.masterDir);
	const auto scriptsDir = njh::files::normalize(pars.scriptsDir);
	const auto resources = njh::files::make_path(masterDir, "resources");
	const auto perSampleDir = njh::files::make_path(masterDir, "perSample");
	const auto batchesDir = njh::files::make_path(masterDir, "popClusteringBatches");
	const auto batchListsDir = njh::files::make_path(scriptsDir, "familyBatches");
	const auto finalDir = njh::files::make_path(masterDir, "finalResults");
	const auto splitCutsDir = njh::files::make_path(resources, "splitCuts");
	auto q = [](const bfs::path & p) { return njh::pasteAsStr("\"", p.string(), "\""); };
	njh::files::makeDirP(njh::files::MkdirPar(batchListsDir));
	// stage 1, one command per sample
	{
		OutputStream out(OutOptions(njh::files::make_path(scriptsDir, "processSampleCmds.txt")));
		for (const auto & samp : pars.samples) {
			out << pars.program << " mipProcessSample --sample " << samp
					<< " --sampleInputFiles " << q(njh::files::make_path(resources, "sampleInputFiles.tab.txt"))
					<< " --mipArmsFilename " << q(njh::files::make_path(resources, "mip_arm_id.tab.txt"))
					<< " --outDir " << q(perSampleDir)
					<< " --allowableErrors " << pars.allowableErrors
					<< " --wiggleRoom " << pars.wiggleRoom
					<< " --minCaptureLength " << pars.minCaptureLength;
			if (pars.autoSplitCuts) {
				out << " --splitCutLengths " << q(njh::files::make_path(splitCutsDir, "splitCutLengths.tsv"));
			}
			//without contamination correction (the one step that needs every sample) each sample is clustered here
			if (pars.noContamCorrection) {
				out << " --clusterSamples";
				if (!pars.clusteringArgs.empty()) {
					out << " --clusteringArgs='" << njh::replaceString(pars.clusteringArgs, "'", "'\\''") << "'";
				}
			}
			out << (pars.processSampleArgs.empty() ? std::string("") : " " + pars.processSampleArgs)
					<< "\n";
		}
	}
	// stage 2, one command per batch of families
	{
		OutputStream out(OutOptions(njh::files::make_path(scriptsDir, "popClusteringBatchCmds.txt")));
		const uint32_t perBatch = std::max<uint32_t>(1, pars.familiesPerBatch);
		uint32_t batchNum = 0;
		for (size_t start = 0; start < pars.mipFamilies.size(); start += perBatch, ++batchNum) {
			const auto batchName = njh::pasteAsStr("batch", njh::leftPadNumStr<uint32_t>(batchNum, (pars.mipFamilies.size() + perBatch - 1) / perBatch));
			const auto listFnp = njh::files::make_path(batchListsDir, batchName + ".txt");
			{
				OutputStream listOut{OutOptions(listFnp)};
				for (size_t pos = start; pos < std::min<size_t>(start + perBatch, pars.mipFamilies.size()); ++pos) {
					listOut << pars.mipFamilies[pos] << "\n";
				}
			}
			out << pars.program << " mipPopulationClusteringBatch --batchName " << batchName
					<< " --families " << q(listFnp)
					<< " --perSampleDir " << q(perSampleDir)
					<< " --mipArmsFilename " << q(njh::files::make_path(resources, "mip_arm_id.tab.txt"))
					<< " --outDir " << q(batchesDir)
					<< " --numThreads " << pars.numThreads;
			if (pars.noContamCorrection) {
				out << " --noContamCorrection";
			}
			if (!pars.samplesMeta.empty()) {
				out << " --samplesMeta " << q(njh::files::normalize(pars.samplesMeta));
			}
			//--opt=value, as a value starting with - (e.g. -markChimeras) would otherwise be read as another option
			auto quoted = [](const std::string & args) { return "'" + njh::replaceString(args, "'", "'\\''") + "'"; };
			if (!pars.contamCorrectionArgs.empty()) {
				out << " --contamCorrectionArgs=" << quoted(pars.contamCorrectionArgs);
			}
			if (!pars.clusteringArgs.empty()) {
				out << " --clusteringArgs=" << quoted(pars.clusteringArgs);
			}
			if (!pars.popClusteringArgs.empty()) {
				out << " --popClusteringArgs=" << quoted(pars.popClusteringArgs);
			}
			out << "\n";
		}
	}
	std::stringstream run;
	run << "# Runs the slim MIPWrangler analysis and stops at the first failure.\n";
	if (pars.autoSplitCuts) {
		run << "# 0) mipSplitCutLengths: one cut for each R1/R2 half of the mips that aren't stitched, from all samples -> resources/splitCuts/\n";
	}
	run << "# 1) mipProcessSample for each sample (in parallel) -> perSample/\n";
	run << "# 2) mipPopulationClusteringBatch for each batch of mip families (one batch at a time, each with all threads) -> popClusteringBatches/\n";
	run << "# 3) mipMergeBatches -> finalResults/ (allInfo.tab.txt.gz, sampleClusters.tab.txt.gz, targetStats.tsv.gz, sampleStats.tsv.gz, PMO.json.gz)\n";
	run << "SCRIPTS=" << q(scriptsDir) << "\n";
	run << "NUMTHREADS=${1:-" << pars.numThreads << "}\n";
	run << R"(checkStep(){
  if [[ $1 -ne 0 ]]; then
    echo "[$(date '+%F %T')] FAILED: $2" >&2
    exit 1
  fi
  echo "[$(date '+%F %T')] done: $2"
}
)";
	run << "mkdir -p " << q(njh::files::make_path(masterDir, "logs", "processSample")) << " " << q(njh::files::make_path(masterDir, "logs", "popClusteringBatches"))
			<< " " << q(perSampleDir) << " " << q(batchesDir) << "\n";
	run << "set +e\n";
	if (pars.autoSplitCuts) {
		run << pars.program << " mipSplitCutLengths --mipArmsFilename " << q(njh::files::make_path(resources, "mip_arm_id.tab.txt"))
				<< " --sampleInputFiles " << q(njh::files::make_path(resources, "sampleInputFiles.tab.txt"))
				<< " --outDir " << q(splitCutsDir)
				<< " --allowableErrors " << pars.allowableErrors
				<< " --wiggleRoom " << pars.wiggleRoom
				<< " --minCaptureLength " << pars.minCaptureLength;
		if (0 != pars.splitReadLength) {
			run << " --splitReadLength " << pars.splitReadLength;
		}
		run << " --numThreads ${NUMTHREADS} --overWrite"
				<< (pars.splitCutArgs.empty() ? std::string("") : " " + pars.splitCutArgs) << "\n";
		run << "checkStep $? \"mipSplitCutLengths\"\n";
	}
	run << pars.program << " runMultipleCommands --cmdFile \"${SCRIPTS}/processSampleCmds.txt\" --numThreads ${NUMTHREADS} --raw --logDir " << q(njh::files::make_path(masterDir, "logs", "processSample")) << "\n";
	run << "checkStep $? \"mipProcessSample\"\n";
	run << pars.program << " runMultipleCommands --cmdFile \"${SCRIPTS}/popClusteringBatchCmds.txt\" --numThreads 1 --raw --logDir " << q(njh::files::make_path(masterDir, "logs", "popClusteringBatches")) << "\n";
	run << "checkStep $? \"mipPopulationClusteringBatch\"\n";
	run << pars.program << " mipMergeBatches --batchDir " << q(batchesDir) << " --perSampleDir " << q(perSampleDir)
			<< " --mipArmsFilename " << q(njh::files::make_path(resources, "mip_arm_id.tab.txt")) << " --outDir " << q(finalDir);
	if (!pars.samplesMeta.empty()) {
		run << " --samplesMeta " << q(njh::files::normalize(pars.samplesMeta));
	}
	if (!pars.expectedTargets.empty()) {
		run << " --expectedTargets " << q(njh::files::normalize(pars.expectedTargets));
	}
	run << " --overWrite\n";
	run << "checkStep $? \"mipMergeBatches\"\n";
	writeScript(njh::files::make_path(scriptsDir, "runAnalysis.sh"), run.str());
}

}  // namespace njhseq
