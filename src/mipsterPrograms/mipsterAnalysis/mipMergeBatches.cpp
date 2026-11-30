/*
 * mipMergeBatches.cpp
 *
 *  Last step of the slim pipeline: join the per sample stats of mipProcessSample and the tables of each
 *  mipPopulationClusteringBatch into the final tables, and write a PMO of the results.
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
#include "mipsterAnalysisRunner.hpp"
#include "mipsterAnalysisSetUp.hpp"
#include "mipster/setUp/ExpectedTargets.hpp"
#include <njhseq/objects/BioDataObject/pmo/pmoUtils.hpp>

namespace njhseq {

namespace {

/**@brief concatenate tab delimited files with the same header, keeping the header once
 *
 * @return the number of data lines
 */
uint64_t concatenateTables(const std::vector<bfs::path> & inputs, const OutOptions & outOpts) {
	OutputStream out(outOpts);
	std::string header;
	uint64_t lines = 0;
	for (const auto & fnp : inputs) {
		if (njh::files::isFileEmpty(fnp)) {
			continue;
		}
		InputStream in { InOptions(fnp) };
		std::string line;
		bool first = true;
		while (njh::files::crossPlatGetline(in, line)) {
			if (first) {
				first = false;
				if (header.empty()) {
					header = line;
					out << header << "\n";
				} else if (header != line) {
					throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, ", fnp, " has a different header than the files before it") };
				}
				continue;
			}
			if (!line.empty()) {
				out << line << "\n";
				++lines;
			}
		}
	}
	return lines;
}

std::vector<bfs::path> filesEndingWith(const bfs::path & dir, const std::string & ending) {
	std::vector<bfs::path> ret;
	for (const auto & f : njh::files::listAllFiles(dir, false, { std::regex { ".*" + njh::replaceString(ending, ".", "\\.") + "$" } })) {
		ret.emplace_back(f.first);
	}
	njh::sort(ret);
	return ret;
}

/**@brief throw if a mip family was run in more than one batch, since its rows would be in the final tables twice
 */
void checkFamiliesInOneBatch(const bfs::path & batchDir) {
	std::map<std::string, std::string> batchOfFamily;
	for (const auto & logFnp : filesEndingWith(batchDir, ".log.json")) {
		const auto batchLog = njh::json::parseFile(logFnp.string());
		for (const auto & fam : batchLog["families"]) {
			auto inserted = batchOfFamily.emplace(fam.asString(), logFnp.filename().string());
			if (!inserted.second) {
				throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, mip family ", fam.asString(), " was run in both ",
						inserted.first->second, " and ", logFnp.filename().string()) };
			}
		}
	}
}

uint32_t toU32(const std::string & str) {
	return static_cast<uint32_t>(std::llround(std::stod(str)));
}

/**@brief Compare each mip's allowed read pair overlaps with how its pairs stitched, summed over the samples
 *
 * Writes one row per mip target with pairs by stitch status, the share in the allowed statuses, how many samples had
 * a most common status that isn't allowed, a flag and suggested statuses (any status with at least 10% of the
 * stitched pairs, or NOOVERLAP when most pairs didn't overlap). Suggestions are only reported, never applied.
 * With the expected targets from the genomes (mipSetup --genomeDir), statuses the genomes don't expect aren't
 * suggested: read through on a mip whose captures are all longer than the reads means short artifact fragments.
 * @return counts of mips per flag
 */
Json::Value writeOverlapStatusReport(const bfs::path & targetStatsFnp, const MipCollection & mips, const OutOptions & outOpts, uint32_t minPairs,
		const bfs::path & expectedTargetsFnp) {
	using Status = PairedReadProcessor::ReadPairOverLapStatus;
	const std::vector<std::pair<Status, std::string>> stitchCols {
		{ Status::R1ENDSINR2, "stitch_r1EndsInR2" }, { Status::R1BEGINSINR2, "stitch_r1BeginsInR2" },
		{ Status::PERFECTOVERLAP, "stitch_perfectOverlap" }, { Status::R1ALLINR2, "stitch_r1AllInR2" },
		{ Status::R2ALLINR1, "stitch_r2AllInR1" } };
	struct Counts {
		std::string family_;
		std::map<Status, uint64_t> stitched_;
		uint64_t overlapFail_ = 0;
		uint32_t samples_ = 0;
		uint32_t samplesDominantNotAllowed_ = 0;
	};
	std::map<std::string, Counts> byMip;
	struct Expected {
		std::vector<Status> statuses_;
		std::string fragments_;
		std::string overlap_;
	};
	std::map<std::string, Expected> expected;
	if (!expectedTargetsFnp.empty()) {
		table expectedTab(expectedTargetsFnp, "\t", true);
		for (const auto & row : expectedTab) {
			if ("true" != row[expectedTab.getColPos("found")]) {
				continue;
			}
			Expected exp;
			for (const auto & status : tokenizeString(row[expectedTab.getColPos("expectedOverlapStatuses")], ",")) {
				exp.statuses_.emplace_back(overlapStatusFromStr(status));
			}
			const auto minFrag = toU32(row[expectedTab.getColPos("minFragment")]);
			const auto maxFrag = toU32(row[expectedTab.getColPos("maxFragment")]);
			const auto readLength = toU32(row[expectedTab.getColPos("readLength")]);
			exp.fragments_ = minFrag == maxFrag ? estd::to_string(minFrag) : njh::pasteAsStr(minFrag, "-", maxFrag);
			//bases the reads of the longest capture overlap by, negative when they can't
			exp.overlap_ = estd::to_string(static_cast<int64_t>(2 * readLength) - static_cast<int64_t>(maxFrag));
			expected.emplace(row[expectedTab.getColPos("mip_id")], exp);
		}
	}
	table targetStats(targetStatsFnp, "\t", true);
	for (const auto & row : targetStats) {
		const auto & mipName = row[targetStats.getColPos("mipTarget")];
		//R1/R2 halves aren't stitched
		if (mips.isSplitTarget(mipName)) {
			continue;
		}
		auto & counts = byMip[mipName];
		counts.family_ = row[targetStats.getColPos("mipFamily")];
		std::map<Status, uint64_t> sampleCounts;
		uint64_t sampleTotal = 0;
		for (const auto & col : stitchCols) {
			const auto count = toU32(row[targetStats.getColPos(col.second)]);
			counts.stitched_[col.first] += count;
			sampleCounts[col.first] = count;
			sampleTotal += count;
		}
		const auto fail = toU32(row[targetStats.getColPos("stitch_overlapFail")]);
		counts.overlapFail_ += fail;
		sampleTotal += fail;
		//judge a sample only on a reasonable number of pairs
		if (sampleTotal >= 20) {
			++counts.samples_;
			Status dominant = Status::NOOVERLAP;
			uint64_t dominantCount = fail;
			for (const auto & sc : sampleCounts) {
				if (sc.second > dominantCount) {
					dominant = sc.first;
					dominantCount = sc.second;
				}
			}
			if (mips.hasMipTarget(mipName) && njh::notIn(dominant, mips.mips_.at(mipName).allowableStatuses)) {
				++counts.samplesDominantNotAllowed_;
			}
		}
	}
	std::map<std::string, uint32_t> flagCounts;
	OutputStream out(outOpts);
	out << "mipTarget\tmipFamily\tallowedStatuses\tpairs\tr1EndsInR2\tr1BeginsInR2\tperfectOverlap\tr1AllInR2\tr2AllInR1\toverlapFail"
			"\tfracInAllowed\tsamplesJudged\tsamplesMostlyNotAllowed\texpectedStatuses\texpectedFragment\texpectedOverlap\tflag\tsuggestedStatuses" << "\n";
	auto mipNames = getVectorOfMapKeys(byMip);
	MipNameSorter::sort(mipNames);
	for (const auto & mipName : mipNames) {
		const auto & counts = byMip.at(mipName);
		std::vector<Status> allowed { Status::R1ENDSINR2 };
		if (mips.hasMipTarget(mipName) && !mips.mips_.at(mipName).allowableStatuses.empty()) {
			allowed = mips.mips_.at(mipName).allowableStatuses;
		}
		uint64_t stitched = 0;
		uint64_t inAllowed = 0;
		for (const auto & sc : counts.stitched_) {
			stitched += sc.second;
			if (njh::in(sc.first, allowed)) {
				inAllowed += sc.second;
			}
		}
		const uint64_t total = stitched + counts.overlapFail_;
		if (njh::in(Status::NOOVERLAP, allowed)) {
			inAllowed += counts.overlapFail_;
		}
		const double fracInAllowed = total > 0 ? static_cast<double>(inAllowed) / total : 0;
		const auto expSearch = expected.find(mipName);
		const bool hasExpected = expected.end() != expSearch;
		VecStr suggested;
		std::string flag;
		if (total < minPairs) {
			flag = "fewPairs";
		} else if (counts.overlapFail_ * 2 > total) {
			//mostly no overlap: too long to stitch, a repeat that breaks stitching, or a poor run
			flag = njh::in(Status::NOOVERLAP, allowed) ? "ok" : "mostlyOverlapFail";
			suggested.emplace_back(PairedReadProcessor::getOverlapStatusStr(Status::NOOVERLAP));
		} else {
			flag = fracInAllowed >= 0.5 ? "ok" : "allowedMinority";
			bool unexpected = false;
			for (const auto & sc : counts.stitched_) {
				if (sc.second * 10 >= stitched && Status::R1ALLINR2 != sc.first && Status::R2ALLINR1 != sc.first) {
					if (hasExpected && njh::notIn(sc.first, expSearch->second.statuses_)) {
						unexpected = true;
						continue;
					}
					suggested.emplace_back(PairedReadProcessor::getOverlapStatusStr(sc.first));
				}
			}
			if ("allowedMinority" == flag && unexpected) {
				//e.g. read through on a mip whose captures are all longer than the reads
				flag = "unexpectedShortFragments";
			}
		}
		++flagCounts[flag];
		out << mipName << "\t" << counts.family_ << "\t" << overlapStatusesStr(allowed) << "\t" << total;
		for (const auto & col : stitchCols) {
			out << "\t" << counts.stitched_.at(col.first);
		}
		out << "\t" << counts.overlapFail_ << "\t" << roundDecPlaces(fracInAllowed, 4) << "\t" << counts.samples_ << "\t"
				<< counts.samplesDominantNotAllowed_ << "\t"
				<< (hasExpected ? overlapStatusesStr(expSearch->second.statuses_) : std::string("NA")) << "\t"
				<< (hasExpected ? expSearch->second.fragments_ : std::string("NA")) << "\t"
				<< (hasExpected ? expSearch->second.overlap_ : std::string("NA")) << "\t" << flag << "\t" << (suggested.empty() ? std::string("NA") : njh::conToStr(suggested, ",")) << "\n";
	}
	return njh::json::toJson(flagCounts);
}

/**@brief Summaries of what contamination correction removed, from the concatenated batch contamination tables
 *
 * Writes contaminationSampleSummary.tsv (per sample) and contaminationTargetSummary.tsv (per target over samples).
 *
 * @return sample -> family -> (removed reads, removed umis), for the PMO; totals go in log
 */
std::map<std::string, std::map<std::string, std::array<uint64_t, 2>>> writeContaminationSummaries(const bfs::path & reportFnp,
		const OutOptions & sampleOpts, const OutOptions & targetOpts, Json::Value & log) {
	std::map<std::string, std::map<std::string, std::array<uint64_t, 2>>> removedByFam;
	struct Totals {
		uint64_t umis{0};
		uint64_t reads{0};
		uint64_t sharedUmis{0};
		uint64_t sharedReads{0};
		uint64_t removedUmis{0};
		uint64_t removedReads{0};
		uint32_t rows{0};
		uint32_t rowsWithRemovals{0};
		void add(const table & tab, const VecStr & row) {
			auto get = [&](const std::string & col) { return toU32(row[tab.getColPos(col)]); };
			umis += get("umis");
			reads += get("reads");
			sharedUmis += get("sharedUmis");
			sharedReads += get("sharedReads");
			removedUmis += get("removedUmis");
			removedReads += get("removedReads");
			++rows;
			if (get("removedUmis") > 0) {
				++rowsWithRemovals;
			}
		}
		VecStr row() const {
			auto frac = [](uint64_t part, uint64_t total) { return 0 == total ? 0.0 : static_cast<double>(part) / total; };
			return toVecStr(umis, reads, sharedUmis, sharedReads, removedUmis, removedReads,
					frac(removedUmis, umis), frac(removedReads, reads), rows, rowsWithRemovals);
		}
	};
	std::map<std::string, Totals> bySample;
	std::map<std::string, Totals> byTarget;
	std::map<std::string, std::string> targetFamily;
	Totals all;
	if (!njh::files::isFileEmpty(reportFnp)) {
		table report(reportFnp, "\t", true);
		for (const auto & row : report) {
			const auto & samp = row[report.getColPos("sample")];
			const auto & fam = row[report.getColPos("mipFamily")];
			const auto & tar = row[report.getColPos("mipTarget")];
			bySample[samp].add(report, row);
			byTarget[tar].add(report, row);
			targetFamily[tar] = fam;
			all.add(report, row);
			auto & removed = removedByFam[samp][fam];
			removed[0] += toU32(row[report.getColPos("removedReads")]);
			removed[1] += toU32(row[report.getColPos("removedUmis")]);
		}
	}
	const VecStr countCols { "umis", "reads", "sharedUmis", "sharedReads", "removedUmis", "removedReads", "fracUmisRemoved", "fracReadsRemoved" };
	{
		OutputStream out(sampleOpts);
		out << "sample\t" << njh::conToStr(countCols, "\t") << "\ttargets\ttargetsWithRemovals\n";
		for (const auto & samp : bySample) {
			out << samp.first << "\t" << njh::conToStr(samp.second.row(), "\t") << "\n";
		}
	}
	{
		OutputStream out(targetOpts);
		out << "mipFamily\tmipTarget\t" << njh::conToStr(countCols, "\t") << "\tsamples\tsamplesWithRemovals\n";
		VecStr targets = getVectorOfMapKeys(byTarget);
		MipNameSorter::sort(targets);
		for (const auto & tar : targets) {
			out << targetFamily.at(tar) << "\t" << tar << "\t" << njh::conToStr(byTarget.at(tar).row(), "\t") << "\n";
		}
	}
	auto & logTotals = log["contamination"];
	logTotals["umis"] = njh::json::toJson(all.umis);
	logTotals["reads"] = njh::json::toJson(all.reads);
	logTotals["sharedUmis"] = njh::json::toJson(all.sharedUmis);
	logTotals["removedUmis"] = njh::json::toJson(all.removedUmis);
	logTotals["removedReads"] = njh::json::toJson(all.removedReads);
	logTotals["sampleTargets"] = all.rows;
	logTotals["sampleTargetsWithRemovals"] = all.rowsWithRemovals;
	uint32_t samplesWithRemovals = 0;
	for (const auto & samp : bySample) {
		if (samp.second.removedUmis > 0) {
			++samplesWithRemovals;
		}
	}
	logTotals["samples"] = njh::json::toJson(bySample.size());
	logTotals["samplesWithRemovals"] = samplesWithRemovals;
	return removedByFam;
}

}  // namespace

int mipsterAnalysisRunner::mipMergeBatches(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path batchDir = "";
	bfs::path perSampleDir = "";
	bfs::path mipArmsFnp = "";
	bfs::path outDir = "";
	bfs::path samplesMeta = "";
	std::string sampleMetaCol = "sample";
	std::string panelName = "";
	bool overWrite = false;
	bool noPmo = false;
	mipsterAnalysisSetUp setUp(inputCommands);
	setUp.description_ = "Merge the per sample stats of mipProcessSample and the tables of the mipPopulationClusteringBatch batches into final tables and a PMO; "
			"writes allInfo.tab.txt.gz, sampleClusters.tab.txt.gz, targetStats.tsv.gz, sampleStats.tsv.gz, overlapStatusReport.tsv and PMO.json.gz to --outDir, "
			"and with contamination correction contaminationReport.tsv.gz, contaminationSampleSummary.tsv and contaminationTargetSummary.tsv";
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(batchDir, "--batchDir", "Directory with the <batch>.allInfo.tab.txt.gz and <batch>.sampleClusters.tab.txt.gz files of mipPopulationClusteringBatch", true);
	setUp.setOption(perSampleDir, "--perSampleDir", "Directory with the <sample>.targetStats.tsv and <sample>.sampleStats.tsv files of mipProcessSample", true);
	setUp.setOption(mipArmsFnp, "--mipArmsFilename", "Name of the mip arms file, several can be given separated by commas (combined panels)", true);
	setUp.setOption(outDir, "--outDir", "Directory to write the final files to (created if needed)", true);
	setUp.setOption(samplesMeta, "--samplesMeta", "A table of meta data for the samples to add to the PMO's specimen info");
	setUp.setOption(sampleMetaCol, "--samplesMetaSampleCol", "The column in --samplesMeta with the sample names");
	setUp.setOption(panelName, "--pmoPanelName", "Panel name for the PMO, default is the mipset column values of the arms file joined by _");
	setUp.setOption(noPmo, "--noPmo", "Don't write the PMO");
	setUp.setOption(overWrite, "--overWrite", "Overwrite the output files if they exist");
	uint32_t overlapReportMinPairs = 100;
	bfs::path expectedTargetsFnp;
	setUp.setOption(expectedTargetsFnp, "--expectedTargets", "expectedTargets.tsv from mipSetup --genomeDir or ExtractTargetsFromGenomes, used in overlapStatusReport.tsv");
	setUp.setOption(overlapReportMinPairs, "--overlapReportMinPairs", "In overlapStatusReport.tsv, mips with fewer pairs over all samples are flagged fewPairs instead of judged");
	setUp.finishSetUp(std::cout);

	ensureDirectory(outDir);
	auto outOpts = [&](const std::string & name) {
		OutOptions opts(njh::files::make_path(outDir, name));
		opts.overWriteFile_ = overWrite;
		if (opts.outExists() && !overWrite) {
			throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, ", opts.outName(), " already exists, use --overWrite to overwrite") };
		}
		return opts;
	};
	const auto allInfoOpts = outOpts("allInfo.tab.txt.gz");
	const auto sampleClustersOpts = outOpts("sampleClusters.tab.txt.gz");
	const auto targetStatsOpts = outOpts("targetStats.tsv.gz");
	const auto sampleStatsOpts = outOpts("sampleStats.tsv.gz");
	const auto pmoOpts = outOpts("PMO.json.gz");
	const auto overlapReportOpts = outOpts("overlapStatusReport.tsv");
	const auto contaminationFnps = filesEndingWith(batchDir, ".contamination.tsv.gz");
	std::map<std::string, std::map<std::string, std::array<uint64_t, 2>>> contaminationRemoved;

	checkFamiliesInOneBatch(batchDir);
	Json::Value log;
	log["command"] = inputCommands.commandLine_;
	log["allInfoRows"] = njh::json::toJson(concatenateTables(filesEndingWith(batchDir, ".allInfo.tab.txt.gz"), allInfoOpts));
	log["sampleClustersRows"] = njh::json::toJson(concatenateTables(filesEndingWith(batchDir, ".sampleClusters.tab.txt.gz"), sampleClustersOpts));
	log["targetStatsRows"] = njh::json::toJson(concatenateTables(filesEndingWith(perSampleDir, ".targetStats.tsv"), targetStatsOpts));
	log["sampleStatsRows"] = njh::json::toJson(concatenateTables(filesEndingWith(perSampleDir, ".sampleStats.tsv"), sampleStatsOpts));
	MipCollection mips(mipArmsFnp, 6);
	log["overlapStatusReport"] = writeOverlapStatusReport(targetStatsOpts.outName(), mips, overlapReportOpts, overlapReportMinPairs, expectedTargetsFnp);
	//what contamination correction removed (batches only write it when it's on)
	if (!contaminationFnps.empty()) {
		const auto reportOpts = outOpts("contaminationReport.tsv.gz");
		log["contaminationReportRows"] = njh::json::toJson(concatenateTables(contaminationFnps, reportOpts));
		contaminationRemoved = writeContaminationSummaries(reportOpts.outName(), outOpts("contaminationSampleSummary.tsv"),
				outOpts("contaminationTargetSummary.tsv"), log);
	}
	if (noPmo) {
		return 0;
	}

	// ---- PMO
	using namespace pmo;
	PortableMicrohaplotypeObject pmoObj;
	pmoObj.pmo_header_.pmo_version_ = PMO_SCHEMA_VERSION;
	pmoObj.pmo_header_.creation_date_ = njh::getCurrentDate();
	PmoGenerationMethod genMethod;
	genMethod.program_name_ = "MIPWrangler";
	genMethod.program_version_ = "1.2.1-dev";
	pmoObj.pmo_header_.generation_method_ = genMethod;

	// targets: one per mip family, the arms are the "primers" (extension arm forward, ligation arm as in the arms file reverse)
	auto families = mips.getMipFamilies();
	std::unordered_map<std::string, uint32_t> targetIds;
	std::map<std::string, std::vector<uint32_t>> targetsByMipSet;
	for (const auto & fam : families) {
		auto famMips = mips.getMipsForFamily(fam);
		MipNameSorter::sort(famMips);
		const auto & firstMip = mips.mips_.at(famMips.front());
		TargetInfo target;
		target.target_name_ = fam;
		target.forward_primer_.seq_ = firstMip.extentionArm_;
		target.reverse_primer_.seq_ = firstMip.ligationArm5_to_3prime_;
		if (!firstMip.regionGroup_.empty()) {
			target.gene_name_ = firstMip.regionGroup_;
		}
		target.extras_["mip_ids"] = famMips;
		if (famMips.size() > 1) {
			std::vector<nlohmann::json> alternatives;
			for (const auto & mipName : famMips) {
				const auto & m = mips.mips_.at(mipName);
				alternatives.emplace_back(nlohmann::json { { "mip_id", mipName }, { "extension_arm", m.extentionArm_ }, { "ligation_arm", m.ligationArm5_to_3prime_ } });
			}
			target.extras_["probe_arms"] = alternatives;
			target.target_attributes_ = std::vector<std::string> { "multiple_probe_arms" };
		}
		targetIds[fam] = pmoObj.target_info_.size();
		targetsByMipSet[firstMip.mipSet_].emplace_back(pmoObj.target_info_.size());
		pmoObj.target_info_.emplace_back(target);
	}
	PanelInfo panel;
	VecStr mipSets = getVectorOfMapKeys(targetsByMipSet);
	panel.panel_name_ = panelName.empty() ? njh::conToStr(mipSets, "_") : panelName;
	for (const auto & mipSet : targetsByMipSet) {
		ReactionInfo reaction;
		reaction.reaction_name_ = mipSet.first.empty() ? std::string("full") : mipSet.first;
		reaction.panel_targets_ = mipSet.second;
		panel.reactions_.emplace_back(reaction);
	}
	pmoObj.panel_info_.emplace_back(panel);

	// samples: every sample that went through mipProcessSample
	table sampleStats(sampleStatsOpts.outName(), "\t", true);
	VecStr samples;
	std::unordered_map<std::string, uint32_t> sampleTotals;
	for (const auto & row : sampleStats) {
		samples.emplace_back(row[sampleStats.getColPos("sample")]);
		sampleTotals[samples.back()] = toU32(row[sampleStats.getColPos("totalPairs")]);
	}
	njh::sort(samples);
	std::unordered_map<std::string, uint32_t> libIds;
	for (const auto & samp : samples) {
		SpecimenInfo specimen;
		specimen.specimen_name_ = samp;
		LibrarySampleInfo lib;
		lib.library_sample_name_ = samp;
		lib.specimen_id_ = pmoObj.specimen_info_.size();
		lib.panel_id_ = 0;
		libIds[samp] = pmoObj.library_sample_info_.size();
		pmoObj.specimen_info_.emplace_back(specimen);
		pmoObj.library_sample_info_.emplace_back(lib);
	}

	// haplotypes
	table allInfo(allInfoOpts.outName(), "\t", true);
	//target -> popUID -> seq
	std::map<std::string, std::map<std::string, std::string>> popSeqs;
	//sample -> target -> popUID -> (reads, umis)
	std::map<std::string, std::map<std::string, std::map<std::string, std::pair<uint32_t, uint32_t>>>> detected;
	//sample -> target -> (input reads, input umis, final reads, final umis, chimera reads, chimera umis, low freq reads, low freq umis)
	std::map<std::string, std::map<std::string, std::array<uint32_t, 8>>> popStages;
	if (!allInfo.content_.empty()) {
		for (const auto & row : allInfo) {
			const auto & target = row[allInfo.getColPos("p_targetName")];
			const auto & samp = row[allInfo.getColPos("s_Sample")];
			const auto & popUID = row[allInfo.getColPos("h_popUID")];
			popSeqs[target][popUID] = row[allInfo.getColPos("h_seq")];
			auto & counts = detected[samp][target][popUID];
			counts.first += toU32(row[allInfo.getColPos("c_readCnt")]);
			counts.second += toU32(row[allInfo.getColPos("c_barcodeCnt")]);
			popStages[samp][target] = std::array<uint32_t, 8> {
				toU32(row[allInfo.getColPos("s_inputTotalReadCnt")]), toU32(row[allInfo.getColPos("s_inputTotalBarcodeCnt")]),
				toU32(row[allInfo.getColPos("s_usedTotalReadCnt")]), toU32(row[allInfo.getColPos("s_usedTotalBarcodeCnt")]),
				toU32(row[allInfo.getColPos("s_chiTotalReadCnt")]), toU32(row[allInfo.getColPos("s_chiTotalBarcodeCnt")]),
				toU32(row[allInfo.getColPos("s_lowFreqTotalReadCnt")]), toU32(row[allInfo.getColPos("s_lowFreqTotalBarcodeCnt")]) };
		}
	}
	//popUIDs are <target>.<number>, keep them in number order
	auto popUIDOrder = [](const std::string & a, const std::string & b) {
		auto aNum = a.substr(a.rfind('.') + 1);
		auto bNum = b.substr(b.rfind('.') + 1);
		auto allDigits = [](const std::string & str) { return !str.empty() && std::all_of(str.begin(), str.end(), ::isdigit); };
		if (allDigits(aNum) && allDigits(bNum) && aNum != bNum) {
			return std::stoul(aNum) < std::stoul(bNum);
		}
		return a < b;
	};
	std::unordered_map<std::string, uint32_t> mhapTargetIds;
	std::unordered_map<std::string, std::unordered_map<std::string, uint32_t>> mhapIds;
	for (const auto & fam : families) {
		auto search = popSeqs.find(fam);
		if (popSeqs.end() == search) {
			continue;
		}
		RepresentativeMicrohaplotypesForTarget repTarget;
		repTarget.target_id_ = targetIds.at(fam);
		VecStr uids = getVectorOfMapKeys(search->second);
		std::sort(uids.begin(), uids.end(), popUIDOrder);
		for (const auto & uid : uids) {
			RepresentativeMicrohaplotype rep;
			rep.seq_ = search->second.at(uid);
			rep.microhaplotype_name_ = uid;
			mhapIds[fam][uid] = repTarget.microhaplotypes_.size();
			repTarget.microhaplotypes_.emplace_back(rep);
		}
		mhapTargetIds[fam] = pmoObj.representative_microhaplotypes_.targets_.size();
		pmoObj.representative_microhaplotypes_.targets_.emplace_back(repTarget);
	}
	DetectedMicrohaplotypes detectedMhaps;
	for (const auto & samp : samples) {
		auto search = detected.find(samp);
		if (detected.end() == search) {
			continue;
		}
		DetectedMicrohaplotypesForSample sampleRes;
		sampleRes.library_sample_id_ = libIds.at(samp);
		for (const auto & fam : families) {
			auto famSearch = search->second.find(fam);
			if (search->second.end() == famSearch) {
				continue;
			}
			DetectedMicrohaplotypesForTarget targetRes;
			targetRes.mhaps_target_id_ = mhapTargetIds.at(fam);
			VecStr uids = getVectorOfMapKeys(famSearch->second);
			std::sort(uids.begin(), uids.end(), popUIDOrder);
			for (const auto & uid : uids) {
				MicrohaplotypeForTarget mhap;
				mhap.mhap_id_ = mhapIds.at(fam).at(uid);
				mhap.reads_ = famSearch->second.at(uid).first;
				mhap.umis_ = famSearch->second.at(uid).second;
				targetRes.mhaps_.emplace_back(mhap);
			}
			sampleRes.target_results_.emplace_back(targetRes);
		}
		detectedMhaps.library_samples_.emplace_back(sampleRes);
	}
	pmoObj.detected_microhaplotypes_.emplace_back(detectedMhaps);

	// read counts by stage, by sample and family
	//sample -> family -> per stage (reads, umis)
	std::map<std::string, std::map<std::string, std::map<std::string, std::array<uint64_t, 2>>>> stageCounts;
	{
		table targetStats(targetStatsOpts.outName(), "\t", true);
		//per sample tables from before the arm dimer check have no dimer columns
		const bool hasDimers = targetStats.containsColumn("armDimer") && targetStats.containsColumn("mismatchedArmDimer");
		for (const auto & row : targetStats) {
			auto & fam = stageCounts[row[targetStats.getColPos("sample")]][row[targetStats.getColPos("mipFamily")]];
			const auto assigned = toU32(row[targetStats.getColPos("pairsAssigned")]);
			const auto sameMipDimers = hasDimers ? toU32(row[targetStats.getColPos("armDimer")]) : 0;
			const auto otherMipDimers = hasDimers ? toU32(row[targetStats.getColPos("mismatchedArmDimer")]) : 0;
			fam["pairs_assigned_to_target"][0] += assigned;
			fam["pairs_not_arm_dimers"][0] += assigned - sameMipDimers - otherMipDimers;
			fam["pairs_not_arm_dimers"][1] += sameMipDimers;
			fam["arm_dimers_other_mip"][0] += otherMipDimers;
			fam["pairs_stitched"][0] += assigned - sameMipDimers - otherMipDimers - toU32(row[targetStats.getColPos("badStitch")]);
			fam["reads_passed_qc"][0] += toU32(row[targetStats.getColPos("passedQC")]);
			fam["barcode_consensus"][0] += toU32(row[targetStats.getColPos("bc_consensusReads")]);
			fam["barcode_consensus"][1] += toU32(row[targetStats.getColPos("bc_consensusUmis")]);
		}
		table sampleClusters(sampleClustersOpts.outName(), "\t", true);
		if (!sampleClusters.content_.empty()) {
			for (const auto & row : sampleClusters) {
				auto & counts = stageCounts[row[sampleClusters.getColPos("s_Sample")]][row[sampleClusters.getColPos("p_name")]]["contamination_filtered"];
				counts[0] += toU32(row[sampleClusters.getColPos("reads")]);
				counts[1] += toU32(row[sampleClusters.getColPos("barcodes")]);
			}
		}
	}
	ReadCountsByStage readCounts;
	const VecStr stageOrder { "pairs_assigned_to_target", "pairs_not_arm_dimers", "pairs_stitched", "reads_passed_qc", "barcode_consensus", "contamination_filtered" };
	for (const auto & samp : samples) {
		ReadCountsByStageForLibrarySample libCounts;
		libCounts.library_sample_id_ = libIds.at(samp);
		libCounts.total_raw_count_ = sampleTotals.at(samp);
		std::vector<ReadCountsByStageForTarget> targetCounts;
		auto sampSearch = stageCounts.find(samp);
		for (const auto & fam : families) {
			if (stageCounts.end() == sampSearch || !njh::in(fam, sampSearch->second)) {
				continue;
			}
			const auto & famCounts = sampSearch->second.at(fam);
			ReadCountsByStageForTarget tarCounts;
			tarCounts.target_id_ = targetIds.at(fam);
			for (const auto & stage : stageOrder) {
				StageReadCounts stageCount;
				stageCount.stage_ = stage;
				auto stageSearch = famCounts.find(stage);
				stageCount.reads_ = famCounts.end() == stageSearch ? 0 : stageSearch->second[0];
				if ("barcode_consensus" == stage || "contamination_filtered" == stage) {
					stageCount.extras_["umis"] = famCounts.end() == stageSearch ? 0 : stageSearch->second[1];
				}
				if ("contamination_filtered" == stage && !contaminationFnps.empty()) {
					std::array<uint64_t, 2> removed { 0, 0 };
					if (auto sampRemoved = contaminationRemoved.find(samp); contaminationRemoved.end() != sampRemoved) {
						if (auto famRemoved = sampRemoved->second.find(fam); sampRemoved->second.end() != famRemoved) {
							removed = famRemoved->second;
						}
					}
					stageCount.extras_["excluded_shared_barcode_reads"] = removed[0];
					stageCount.extras_["excluded_shared_barcode_umis"] = removed[1];
				}
				if ("pairs_not_arm_dimers" == stage) {
					auto otherSearch = famCounts.find("arm_dimers_other_mip");
					stageCount.extras_["excluded_arm_dimers"] = famCounts.end() == stageSearch ? 0 : stageSearch->second[1];
					stageCount.extras_["excluded_arm_dimers_other_mip"] = famCounts.end() == otherSearch ? 0 : otherSearch->second[0];
				}
				tarCounts.stages_.emplace_back(stageCount);
			}
			std::array<uint32_t, 8> pop { 0, 0, 0, 0, 0, 0, 0, 0 };
			auto popSampSearch = popStages.find(samp);
			if (popStages.end() != popSampSearch && njh::in(fam, popSampSearch->second)) {
				pop = popSampSearch->second.at(fam);
			}
			StageReadCounts finalStage;
			finalStage.stage_ = "in_final_haplotypes";
			finalStage.reads_ = pop[2];
			finalStage.extras_["umis"] = pop[3];
			finalStage.extras_["excluded_chimeras_reads"] = pop[4];
			finalStage.extras_["excluded_chimeras_umis"] = pop[5];
			finalStage.extras_["excluded_low_frequency_reads"] = pop[6];
			finalStage.extras_["excluded_low_frequency_umis"] = pop[7];
			tarCounts.stages_.emplace_back(finalStage);
			targetCounts.emplace_back(tarCounts);
		}
		if (!targetCounts.empty()) {
			libCounts.read_counts_for_targets_ = targetCounts;
		}
		readCounts.read_counts_by_library_sample_by_stage_.emplace_back(libCounts);
	}
	pmoObj.read_counts_by_stage_ = std::vector<ReadCountsByStage> { readCounts };
	if (!samplesMeta.empty()) {
		table meta(samplesMeta, "\t", true);
		auto res = addSpecimenMeta(pmoObj, meta, sampleMetaCol);
		log["specimensWithMeta"] = res.specimensUpdated_;
		log["metaSamplesNotInPmo"] = njh::json::toJson(res.metaSamplesNotInPmo_);
	}
	pmoObj.validate();
	writePmo(pmoObj, pmoOpts);
	OutOptions logOpts(njh::files::make_path(outDir, "mergeLog.json"));
	logOpts.overWriteFile_ = true;
	OutputStream logOut(logOpts);
	logOut << log << std::endl;
	return 0;
}

}  // namespace njhseq
