/*
 * mipSplitCutLengths.cpp
 *
 *  Picks the cut of each R1/R2 half of the mips that aren't stitched (NoOverlap), one cut per half for every sample, so
 *  population clustering compares the same bases across samples. Each half is cut where enough of its pairs still pass
 *  the quality check; the reads' low quality tails (e.g. after long homopolymers) otherwise fail most of them.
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
#include "mipster/extraction/MipExtractor.hpp"
#include "mipster/extraction/ArmDimerDetector.hpp"
#include "mipster/setUp/SampleFastqs.hpp"
#include "mipster/setUp/ExpectedTargets.hpp"
#include "mipster/mipUtils/MipNameSorter.hpp"

#include <atomic>
#include <numeric>
#include <thread>

namespace njhseq {

namespace {

//! per mip: pairs with both arms (not arm dimers) and, per cut, how many of their R1, R2 and both halves pass; and per
//! half, how many pairs first show a long homopolymer at each insert base (counted from the arm)
struct HalfCutCounts {
	uint64_t pairs_ = 0;
	std::vector<uint64_t> r1Pass_;
	std::vector<uint64_t> r2Pass_;
	std::vector<uint64_t> bothPass_;
	std::vector<uint64_t> r1Homopolymer_;
	std::vector<uint64_t> r2Homopolymer_;
	void init(size_t nCuts, size_t maxInsert) {
		r1Pass_.assign(nCuts, 0);
		r2Pass_.assign(nCuts, 0);
		bothPass_.assign(nCuts, 0);
		r1Homopolymer_.assign(maxInsert, 0);
		r2Homopolymer_.assign(maxInsert, 0);
	}
	void add(const HalfCutCounts & other) {
		pairs_ += other.pairs_;
		for (size_t pos = 0; pos < r1Pass_.size(); ++pos) {
			r1Pass_[pos] += other.r1Pass_[pos];
			r2Pass_[pos] += other.r2Pass_[pos];
			bothPass_[pos] += other.bothPass_[pos];
		}
		for (size_t pos = 0; pos < r1Homopolymer_.size(); ++pos) {
			r1Homopolymer_[pos] += other.r1Homopolymer_[pos];
			r2Homopolymer_[pos] += other.r2Homopolymer_[pos];
		}
	}
};

/**@brief The insert base (0 = the first after the arm) where the first run of at least minRun of the same base starts
 *
 * Reads seq from start, stepping by step (+1 for R1 reading away from the extension arm, -1 for the mate reading back
 * from the ligation arm), for at most maxInsert bases. Ns break runs.
 * @return the run's start, or maxInsert if there is none
 */
size_t firstHomopolymer(const std::string & seq, int64_t start, int64_t step, size_t maxInsert, uint32_t minRun) {
	char base = 'N';
	uint32_t run = 0;
	for (size_t offset = 0; offset < maxInsert; ++offset) {
		const int64_t pos = start + step * static_cast<int64_t>(offset);
		if (pos < 0 || pos >= static_cast<int64_t>(seq.size())) {
			break;
		}
		const char cur = seq[pos];
		run = ('N' != cur && cur == base) ? run + 1 : 1;
		base = cur;
		if ('N' != cur && run >= minRun) {
			return offset + 1 - run;
		}
	}
	return maxInsert;
}

//! running counts along a read of the bases at or above the quality check and of Ns, so any stretch is counted at once
struct ReadPrefixCounts {
	std::vector<uint32_t> good_;
	std::vector<uint32_t> ns_;
	void set(const seqInfo & read, uint32_t qualCheck) {
		good_.assign(read.qual_.size() + 1, 0);
		ns_.assign(read.seq_.size() + 1, 0);
		for (size_t pos = 0; pos < read.qual_.size(); ++pos) {
			good_[pos + 1] = good_[pos] + (read.qual_[pos] >= qualCheck ? 1 : 0);
			ns_[pos + 1] = ns_[pos] + ('N' == read.seq_[pos] ? 1 : 0);
		}
	}
	[[nodiscard]] uint32_t good(size_t start, size_t end) const { return good_[end] - good_[start]; }
	[[nodiscard]] uint32_t ns(size_t start, size_t end) const { return ns_[end] - ns_[start]; }
};

/**@brief Whether a half cut to cut read bases passes the checks Mip::checkRead gives it in extraction (length, quality, Ns)
 *
 * The half is R1 [0, armEnd) + the part + mate [ligStart, ligEnd); see MipExtractor::splitHalfLayout.
 */
bool halfPasses(const PairedRead & seq, const Mip & mip, const MipExtractor::SplitHalfLayout & layout, uint32_t readNum,
		uint32_t cut, const ReadPrefixCounts & r1Counts, const ReadPrefixCounts & mateCounts, const QualFilteringPars & qFilPars) {
	size_t partStart = 0;
	size_t partLen = 0;
	if (!MipExtractor::splitHalfPart(seq, mip, layout, readNum, cut, partStart, partLen)) {
		return false;
	}
	const size_t ligLen = layout.ligEnd_ - layout.ligStart_;
	const size_t halfLen = layout.armEnd_ + partLen + ligLen;
	if (halfLen < mip.min_capture_length_ + mip.ligBarcodeLen_ + mip.extBarcodeLen_ + mip.ligationArm_.size() + mip.extentionArm_.size()) {
		return false;
	}
	//the half's bases as stretches of R1 and the mate
	const size_t r1End = 1 == readNum ? layout.armEnd_ + partLen : layout.armEnd_;
	const size_t mateStart = 1 == readNum ? layout.ligStart_ : partStart;
	if (qFilPars.checkingQFrac_) {
		const double good = r1Counts.good(0, r1End) + mateCounts.good(mateStart, layout.ligEnd_);
		if (good / static_cast<double>(halfLen) < qFilPars.qualCheckCutOff_) {
			return false;
		}
	} else if (qFilPars.checkingQWindow) {
		std::vector<uint8_t> quals(seq.seqBase_.qual_.begin(), seq.seqBase_.qual_.begin() + r1End);
		quals.insert(quals.end(), seq.mateSeqBase_.qual_.begin() + mateStart, seq.mateSeqBase_.qual_.begin() + layout.ligEnd_);
		if (!seqUtil::checkQualityWindow(qFilPars.qualityWindowLength_, qFilPars.qualityWindowThres_, qFilPars.qualityWindowStep_, quals)) {
			return false;
		}
	}
	return 0 == r1Counts.ns(0, r1End) + mateCounts.ns(mateStart, layout.ligEnd_);
}

}  // namespace

int mipsterAnalysisRunner::mipSplitCutLengths(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path sampleInputFiles = "";
	bfs::path outDir = "";
	bool overWrite = false;
	uint32_t maxCut = 0;
	double minHalfPass = 0.75;
	uint32_t cutStep = 1;
	uint32_t minHalfInsert = 20;
	uint64_t minPairs = 100;
	uint64_t pairsPerSample = 0;
	bool allMips = false;
	uint32_t stopAtHomopolymer = 15;
	double homopolymerFrac = 0.5;
	uint32_t numThreads = 1;
	mipIllumArmExtractionPars exPars;
	mipsterAnalysisSetUp setUp(inputCommands);
	setUp.description_ = "For the mips analysed as R1/R2 halves (NoOverlap in pairOverlapStatusesAllowed), pick the cut of each half from all samples' reads: "
			"the longest cut at which at least --minHalfPass of the mip's pairs pass the quality check, the same for every sample. "
			"Writes splitCutLengths.tsv (for mipProcessSample --splitCutLengths) and halfCutCurves.tsv (the pass rates at every cut) to --outDir. "
			"A half also stops before the first homopolymer of at least --stopAtHomopolymer bases that most of its pairs show, "
			"since the reads' length errors in it would otherwise give false haplotypes; a half whose homopolymer starts within "
			"--minCaptureLength of the arm gives no reads (homopolymerNearArm). "
			"Cuts in the arms table's split_r1_length/split_r2_length columns are kept.";
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(exPars.mipArmsFileName, "--mipArmsFilename", "Name of the mip arms file, several can be given separated by commas (combined panels)", true);
	setUp.setOption(sampleInputFiles, "--sampleInputFiles", "A table with columns sample and files (comma separated), e.g. resources/sampleInputFiles.tab.txt from mipSetup", true);
	setUp.setOption(outDir, "--outDir", "Directory to write splitCutLengths.tsv, halfCutCurves.tsv and splitCutLengths.log.json to (created if needed)", true);
	setUp.setOption(overWrite, "--overWrite", "Overwrite the output files if they exist");
	setUp.setOption(maxCut, "--splitReadLength", "The longest cut, the read length after trimming as given to mipProcessSample; by default measured from the reads (the shortest read length minus --r1Trim)");
	setUp.setOption(minHalfPass, "--minHalfPass", "A half is cut at the longest cut at which at least this fraction of its pairs pass the quality check");
	setUp.setOption(cutStep, "--cutStep", "Cuts tried, in steps of this many bases down from the longest");
	setUp.setOption(minHalfInsert, "--minHalfInsert", "Shortest cut tried, in bases kept after the barcode and arm");
	setUp.setOption(minPairs, "--minPairs", "Halves of mips with fewer pairs than this (over all samples) keep the longest cut");
	setUp.setOption(pairsPerSample, "--pairsPerSample", "Read at most this many pairs of each sample (0 for all); the first reads of a run can have different quality to the rest");
	setUp.setOption(stopAtHomopolymer, "--stopAtHomopolymer", "Stop each half before the first homopolymer at least this long (0 for no stop); used when at least --homopolymerFrac of the mip's pairs show one");
	setUp.setOption(homopolymerFrac, "--homopolymerFrac", "The fraction of a mip's pairs that must show a homopolymer in a half for its cut to stop before it");
	setUp.setOption(allMips, "--allMips", "Also measure the mips that are stitched, in halfCutCurves.tsv, to see which might do better as halves");
	setUp.setOption(numThreads, "--numThreads", "Number of samples to read at once");
	//extraction options, the same as mipProcessSample
	exPars.qFilPars_.checkingQFrac_ = true;
	setUp.setOption(exPars.qFilPars_.qualWindow_, "--qualWindow", "Sliding Quality Window, format is WindowSize,WindowStep,Threshold");
	seqUtil::processQualityWindowString(exPars.qFilPars_.qualWindow_, exPars.qFilPars_.qualityWindowLength_,
			exPars.qFilPars_.qualityWindowStep_, exPars.qFilPars_.qualityWindowThres_);
	setUp.setOption(exPars.qFilPars_.qualCheck_, "--qualCheck", "Qual Check Level");
	setUp.setOption(exPars.qFilPars_.qualCheckCutOff_, "--qualCheckCutOff",
			"Cut Off for fraction of bases above qual check of " + estd::to_string(exPars.qFilPars_.qualCheck_));
	if (setUp.commands_.hasFlagCaseInsenNoDash("-qualWindow")) {
		exPars.qFilPars_.checkingQWindow = true;
		exPars.qFilPars_.checkingQFrac_ = false;
	}
	setUp.setOption(exPars.allowableErrors, "--allowableErrors", "Number of Errors To Allow in Arm");
	setUp.setOption(exPars.wiggleRoom, "--wiggleRoom", "Amount of bases the arms can be shifted from their expected position");
	setUp.setOption(exPars.minCaptureLength, "--minCaptureLength", "Minimum Capture Length cut off, can be set for each mip individually in the mip table");
	setUp.setOption(exPars.noArmDimerCheck, "--noArmDimerCheck", "Don't look for arm dimers");
	setUp.setOption(exPars.armDimerAllowableErrors, "--armDimerAllowableErrors", "The most mismatches allowed in each arm when checking for arm dimers");
	setUp.setOption(exPars.armDimerMaxInsert, "--armDimerMaxInsert", "The most bases between the extension arm and a ligation arm for a pair to count as an arm dimer");
	setUp.setOption(exPars.armDimerMaxOverlap, "--armDimerMaxOverlap", "The most bases a ligation arm can start before the end of the extension arm for a pair to count as an arm dimer");
	setUp.setOption(exPars.processPairPars_.r1Trim_, "--r1Trim", "Bases trimmed off the end of R1, taken off the measured read length");
	setUp.finishSetUp(std::cout);

	njh::stopWatch watch;
	if (0 == cutStep) {
		throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, --cutStep should be at least 1") };
	}
	njh::files::makeDirP(njh::files::MkdirPar(outDir));
	const auto cutsFnp = njh::files::make_path(outDir, "splitCutLengths.tsv");
	const auto curvesFnp = njh::files::make_path(outDir, "halfCutCurves.tsv");
	const auto logFnp = njh::files::make_path(outDir, "splitCutLengths.log.json");
	for (const auto & fnp : { cutsFnp, curvesFnp, logFnp }) {
		if (bfs::exists(fnp) && !overWrite) {
			throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, ", fnp, " already exists, use --overWrite to overwrite") };
		}
	}

	MipCollection mips(exPars.mipArmsFileName, exPars.allowableErrors);
	mips.setAllMinCaptureLength(exPars.minCaptureLength);
	mips.setAllWiggleRoomInArm(exPars.wiggleRoom);
	const auto assignableTargets = mips.getExtractionMipTars();
	VecStr measured;
	for (const auto & mipName : assignableTargets) {
		if (allMips || mips.hasSplitTargets(mipName)) {
			measured.emplace_back(mipName);
		}
	}
	const VecStr cutsHeader { "mip_id", "mip_family", "r1Cut", "r2Cut", "r1Source", "r2Source", "pairs", "r1Pass", "r2Pass",
			"r1PassLongest", "r2PassLongest", "r1InsertBases", "r2InsertBases", "r1HomopolymerAt", "r2HomopolymerAt", "r1HomopolymerFrac", "r2HomopolymerFrac" };
	const VecStr curvesHeader { "mip_id", "mip_family", "split", "cut", "pairs", "r1Pass", "r2Pass", "bothPass", "r1InsertBases", "r2InsertBases",
			"r1HomopolymerAt", "r2HomopolymerAt" };
	auto openOut = [&overWrite](const bfs::path & fnp) {
		OutOptions opts(fnp);
		opts.overWriteFile_ = overWrite;
		return std::make_unique<OutputStream>(opts);
	};
	if (measured.empty()) {
		//nothing to measure, write the empty tables so pipelines can pass them on
		*openOut(cutsFnp) << njh::conToStr(cutsHeader, "\t") << "\n";
		*openOut(curvesFnp) << njh::conToStr(curvesHeader, "\t") << "\n";
		Json::Value log;
		log["command"] = inputCommands.commandLine_;
		log["splitMips"] = 0;
		*openOut(logFnp) << log << std::endl;
		std::cout << "No mips are analysed as R1/R2 halves, nothing to measure" << std::endl;
		return 0;
	}

	VecStr sampleOrder;
	const auto sampleFiles = readSampleInputFiles(sampleInputFiles, sampleOrder);
	//the longest cut, the read length as mipProcessSample is given it
	if (0 == maxCut) {
		std::vector<bfs::path> fastqs;
		for (const auto & samp : sampleFiles) {
			for (const auto & f : samp.second) {
				fastqs.emplace_back(f);
			}
		}
		auto byLength = measureReadLengths(fastqs, 1000, numThreads);
		byLength.erase(0);
		if (byLength.empty()) {
			throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, couldn't measure the read length from the fastqs in ", sampleInputFiles) };
		}
		if (byLength.size() > 1) {
			std::cerr << "Warning: the fastqs have a mix of read lengths, the shortest (" << byLength.begin()->first << ") is used" << std::endl;
		}
		const uint32_t rawLen = byLength.begin()->first;
		maxCut = rawLen > exPars.processPairPars_.r1Trim_ ? rawLen - exPars.processPairPars_.r1Trim_ : rawLen;
	}
	//cuts tried, longest first, plus any cut set in the arms table
	std::vector<uint32_t> cuts;
	for (int64_t cut = maxCut; cut > 0; cut -= cutStep) {
		cuts.emplace_back(cut);
	}
	for (const auto & mipName : measured) {
		for (const uint32_t fixed : { mips.mips_.at(mipName).splitR1Length_, mips.mips_.at(mipName).splitR2Length_ }) {
			if (0 != fixed && !njh::in(fixed, cuts)) {
				cuts.emplace_back(fixed);
			}
		}
	}
	std::sort(cuts.rbegin(), cuts.rend());

	std::vector<const Mip *> targetMips;
	for (const auto & mKey : assignableTargets) {
		targetMips.emplace_back(&mips.mips_.at(mKey));
	}
	const std::set<std::string> measuredSet(measured.begin(), measured.end());
	std::unique_ptr<ArmDimerDetector> dimerDetector;
	if (!exPars.noArmDimerCheck) {
		dimerDetector = std::make_unique<ArmDimerDetector>(mips, assignableTargets, exPars.armDimerMaxInsert, exPars.armDimerAllowableErrors, exPars.armDimerMaxOverlap);
	}

	std::unordered_map<std::string, HalfCutCounts> totals;
	for (const auto & mipName : measured) {
		totals[mipName].init(cuts.size(), maxCut);
	}
	std::mutex totalsMut;
	std::atomic<size_t> nextSample { 0 };
	std::atomic<uint64_t> totalPairs { 0 };
	std::atomic<uint64_t> dimerPairs { 0 };
	VecStr allWarnings;
	std::exception_ptr firstError;
	auto worker = [&]() {
		try {
			std::unordered_map<std::string, HalfCutCounts> counts;
			for (const auto & mipName : measured) {
				counts[mipName].init(cuts.size(), maxCut);
			}
			ReadPrefixCounts r1Counts;
			ReadPrefixCounts mateCounts;
			MipExtractor::PossibleArms possibleArms;
			MipExtractor::PossibleExtArms possibleExtArms;
			uint64_t pairs = 0;
			uint64_t dimers = 0;
			VecStr warnings;
			for (size_t sampPos = nextSample++; sampPos < sampleOrder.size(); sampPos = nextSample++) {
				const auto & samp = sampleOrder[sampPos];
				VecStr sampWarnings;
				auto sampleIOOpts = pairSampleFiles(sampleFiles.at(samp), sampWarnings);
				for (const auto & w : sampWarnings) {
					warnings.emplace_back(njh::pasteAsStr(samp, ": ", w));
				}
				uint64_t samplePairs = 0;
				for (const auto & opts : sampleIOOpts) {
					SeqIO reader(opts);
					reader.openIn();
					PairedRead seq;
					while ((0 == pairsPerSample || samplePairs < pairsPerSample) && reader.readNextRead(seq)) {
						++samplePairs;
						++pairs;
						//assigned like extraction: both arms, the best scoring mip, no ties
						MipExtractor::findPossibleArms(seq, targetMips, possibleArms, possibleExtArms);
						if (possibleArms.empty()) {
							continue;
						}
						std::string assignedName;
						if (1 == possibleArms.size()) {
							assignedName = possibleArms.begin()->first;
						} else {
							const auto best = MipExtractor::bestArmMatches(possibleArms);
							if (1 != best.size()) {
								continue;
							}
							assignedName = best.front();
						}
						if (!njh::in(assignedName, measuredSet)) {
							continue;
						}
						const auto & mip = mips.mips_.at(assignedName);
						if (dimerDetector) {
							size_t extArmPos = std::numeric_limits<size_t>::max();
							if (auto found = possibleExtArms.find(assignedName); possibleExtArms.end() != found && !found->second.empty()) {
								extArmPos = found->second.front().pos_;
							}
							if (dimerDetector->detect(seq, mip, extArmPos).isDimer()) {
								++dimers;
								continue;
							}
						}
						const auto layout = MipExtractor::splitHalfLayout(seq, mip);
						if (!layout.found_) {
							continue;
						}
						auto & mipCounts = counts.at(assignedName);
						++mipCounts.pairs_;
						r1Counts.set(seq.seqBase_, exPars.qFilPars_.qualCheck_);
						mateCounts.set(seq.mateSeqBase_, exPars.qFilPars_.qualCheck_);
						for (size_t cutPos = 0; cutPos < cuts.size(); ++cutPos) {
							const bool r1 = halfPasses(seq, mip, layout, 1, cuts[cutPos], r1Counts, mateCounts, exPars.qFilPars_);
							const bool r2 = halfPasses(seq, mip, layout, 2, cuts[cutPos], r1Counts, mateCounts, exPars.qFilPars_);
							mipCounts.r1Pass_[cutPos] += r1 ? 1 : 0;
							mipCounts.r2Pass_[cutPos] += r2 ? 1 : 0;
							mipCounts.bothPass_[cutPos] += r1 && r2 ? 1 : 0;
						}
						if (0 != stopAtHomopolymer) {
							//R1 reads on from the extension arm, the part of the mate before its ligation arm is read back from the arm
							const size_t r1At = firstHomopolymer(seq.seqBase_.seq_, layout.armEnd_, 1, maxCut, stopAtHomopolymer);
							const size_t r2At = firstHomopolymer(seq.mateSeqBase_.seq_, static_cast<int64_t>(layout.ligStart_) - 1, -1, maxCut, stopAtHomopolymer);
							if (r1At < maxCut) {
								++mipCounts.r1Homopolymer_[r1At];
							}
							if (r2At < maxCut) {
								++mipCounts.r2Homopolymer_[r2At];
							}
						}
					}
				}
			}
			totalPairs += pairs;
			dimerPairs += dimers;
			std::lock_guard<std::mutex> lock(totalsMut);
			for (const auto & mipCounts : counts) {
				totals.at(mipCounts.first).add(mipCounts.second);
			}
			addOtherVec(allWarnings, warnings);
		} catch (...) {
			std::lock_guard<std::mutex> lock(totalsMut);
			if (!firstError) {
				firstError = std::current_exception();
			}
		}
	};
	{
		std::vector<std::thread> threads;
		for (uint32_t t = 0; t < std::max<uint32_t>(1, numThreads); ++t) {
			threads.emplace_back(worker);
		}
		for (auto & t : threads) {
			t.join();
		}
	}
	if (firstError) {
		std::rethrow_exception(firstError);
	}

	//pick the cuts
	auto usedByArms = [](const Mip & mip, uint32_t readNum) -> uint32_t {
		return 1 == readNum ? mip.extBarcodeLen_ + mip.extentionArmMotObj_.size() : mip.ligBarcodeLen_ + mip.ligationArmMotObj_.size();
	};
	auto frac = [](uint64_t pass, uint64_t total) { return 0 == total ? 0.0 : static_cast<double>(pass) / static_cast<double>(total); };
	auto insertBases = [&usedByArms](const Mip & mip, uint32_t readNum, uint32_t cut) -> int64_t {
		return static_cast<int64_t>(cut) - static_cast<int64_t>(usedByArms(mip, readNum));
	};
	//where a half's homopolymer starts, in insert bases: where the earliest 5% of the pairs showing one have it, if at least
	//homopolymerFrac of the pairs show one; -1 for none
	auto homopolymerAt = [&](const std::vector<uint64_t> & firstAt, uint64_t pairs) -> int64_t {
		const uint64_t showing = std::accumulate(firstAt.begin(), firstAt.end(), uint64_t { 0 });
		if (0 == stopAtHomopolymer || 0 == showing || frac(showing, pairs) < homopolymerFrac) {
			return -1;
		}
		uint64_t seen = 0;
		for (size_t pos = 0; pos < firstAt.size(); ++pos) {
			seen += firstAt[pos];
			if (frac(seen, showing) >= 0.05) {
				return static_cast<int64_t>(pos);
			}
		}
		return -1;
	};
	auto homopolymerAtStr = [](int64_t at) { return at < 0 ? std::string("NA") : estd::to_string(at); };
	uint32_t trimmedHalves = 0;
	uint32_t homopolymerHalves = 0;
	uint32_t nearArmHalves = 0;
	uint32_t splitMips = 0;
	{
		auto cutsOut = openOut(cutsFnp);
		*cutsOut << njh::conToStr(cutsHeader, "\t") << "\n";
		for (const auto & mipName : measured) {
			if (!mips.hasSplitTargets(mipName)) {
				continue;
			}
			++splitMips;
			const auto & mip = mips.mips_.at(mipName);
			const auto & counts = totals.at(mipName);
			std::vector<uint32_t> chosen;
			VecStr sources;
			std::vector<double> passAtCut;
			std::vector<double> passLongest;
			std::vector<int64_t> hpAt;
			for (const uint32_t readNum : { 1U, 2U }) {
				const auto & passes = 1 == readNum ? counts.r1Pass_ : counts.r2Pass_;
				const uint32_t fixed = 1 == readNum ? mip.splitR1Length_ : mip.splitR2Length_;
				hpAt.emplace_back(homopolymerAt(1 == readNum ? counts.r1Homopolymer_ : counts.r2Homopolymer_, counts.pairs_));
				uint32_t cut = maxCut;
				std::string source = "auto";
				//the longest cut keeping at most maxInsert insert bases that reaches minHalfPass, otherwise the one with the most passing;
				//at least minHalfInsert insert bases unless maxInsert is below that
				auto pick = [&](int64_t maxInsert, bool & found) -> uint32_t {
					const int64_t floor = maxInsert < static_cast<int64_t>(minHalfInsert) ? 1 : static_cast<int64_t>(minHalfInsert);
					found = false;
					uint32_t bestCut = 0;
					uint64_t bestPass = 0;
					for (size_t cutPos = 0; cutPos < cuts.size(); ++cutPos) {
						const int64_t ins = insertBases(mip, readNum, cuts[cutPos]);
						if (cuts[cutPos] > maxCut || ins < floor || ins > maxInsert) {
							continue;
						}
						if (frac(passes[cutPos], counts.pairs_) >= minHalfPass) {
							found = true;
							return cuts[cutPos];
						}
						if (0 == bestCut || passes[cutPos] > bestPass) {
							bestPass = passes[cutPos];
							bestCut = cuts[cutPos];
						}
					}
					return bestCut;
				};
				if (0 != fixed) {
					cut = fixed;
					source = "armsTable";
				} else if (counts.pairs_ < minPairs) {
					source = "fewPairs";
				} else {
					bool found = false;
					const uint32_t free = pick(std::numeric_limits<int64_t>::max(), found);
					cut = 0 == free ? maxCut : free;
					source = found ? "auto" : "belowMinHalfPass";
					//stop before the homopolymer; if it starts within the smallest step of the arm, keep the fewest insert bases tried
					if (hpAt.back() >= 0 && insertBases(mip, readNum, cut) > hpAt.back()) {
						uint32_t stopped = pick(hpAt.back(), found);
						if (0 == stopped) {
							for (auto it = cuts.rbegin(); it != cuts.rend(); ++it) {
								if (insertBases(mip, readNum, *it) >= 1) {
									stopped = *it;
									break;
								}
							}
						}
						if (0 != stopped) {
							cut = stopped;
							++homopolymerHalves;
							if (hpAt.back() < static_cast<int64_t>(mip.min_capture_length_)) {
								//fewer insert bases before the homopolymer than the minimum capture length, so no read of this half passes
								source = "homopolymerNearArm";
								++nearArmHalves;
							} else {
								source = found ? "homopolymer" : "homopolymerBelowMinHalfPass";
							}
						}
					}
				}
				if (cut < maxCut) {
					++trimmedHalves;
				}
				const auto cutPos = std::find(cuts.begin(), cuts.end(), cut) - cuts.begin();
				const auto longestPos = std::find(cuts.begin(), cuts.end(), maxCut) - cuts.begin();
				chosen.emplace_back(cut);
				sources.emplace_back(source);
				passAtCut.emplace_back(frac(passes[cutPos], counts.pairs_));
				passLongest.emplace_back(frac(passes[longestPos], counts.pairs_));
			}
			*cutsOut << njh::conToStr(toVecStr(mipName, mip.familyName_, chosen[0], chosen[1], sources[0], sources[1], counts.pairs_,
					passAtCut[0], passAtCut[1], passLongest[0], passLongest[1],
					insertBases(mip, 1, chosen[0]), insertBases(mip, 2, chosen[1]), homopolymerAtStr(hpAt[0]), homopolymerAtStr(hpAt[1]),
					frac(std::accumulate(counts.r1Homopolymer_.begin(), counts.r1Homopolymer_.end(), uint64_t { 0 }), counts.pairs_),
					frac(std::accumulate(counts.r2Homopolymer_.begin(), counts.r2Homopolymer_.end(), uint64_t { 0 }), counts.pairs_)), "\t") << "\n";
		}
	}
	{
		auto curvesOut = openOut(curvesFnp);
		*curvesOut << njh::conToStr(curvesHeader, "\t") << "\n";
		for (const auto & mipName : measured) {
			const auto & mip = mips.mips_.at(mipName);
			const auto & counts = totals.at(mipName);
			const auto r1HpAt = homopolymerAtStr(homopolymerAt(counts.r1Homopolymer_, counts.pairs_));
			const auto r2HpAt = homopolymerAtStr(homopolymerAt(counts.r2Homopolymer_, counts.pairs_));
			for (size_t cutPos = 0; cutPos < cuts.size(); ++cutPos) {
				*curvesOut << njh::conToStr(toVecStr(mipName, mip.familyName_, njh::boolToStr(mips.hasSplitTargets(mipName)), cuts[cutPos], counts.pairs_,
						frac(counts.r1Pass_[cutPos], counts.pairs_), frac(counts.r2Pass_[cutPos], counts.pairs_), frac(counts.bothPass_[cutPos], counts.pairs_),
						insertBases(mip, 1, cuts[cutPos]), insertBases(mip, 2, cuts[cutPos]), r1HpAt, r2HpAt), "\t") << "\n";
			}
		}
	}
	{
		Json::Value log;
		log["command"] = inputCommands.commandLine_;
		log["workingDir"] = inputCommands.workingDir_;
		log["date"] = njh::getCurrentDate();
		log["samples"] = njh::json::toJson(sampleOrder.size());
		log["pairsRead"] = njh::json::toJson(totalPairs.load());
		log["armDimerPairs"] = njh::json::toJson(dimerPairs.load());
		log["longestCut"] = maxCut;
		log["minHalfPass"] = minHalfPass;
		log["splitMips"] = splitMips;
		log["trimmedHalves"] = trimmedHalves;
		log["stopAtHomopolymer"] = stopAtHomopolymer;
		log["homopolymerFrac"] = homopolymerFrac;
		log["homopolymerHalves"] = homopolymerHalves;
		log["homopolymerNearArmHalves"] = nearArmHalves;
		log["warnings"] = njh::json::toJson(allWarnings);
		log["totalSecs"] = watch.totalTime();
		*openOut(logFnp) << log << std::endl;
	}
	std::cout << splitMips << " mips analysed as R1/R2 halves, " << trimmedHalves << " of their " << 2 * splitMips
			<< " halves cut shorter than " << maxCut << " (at least " << minHalfPass << " of pairs passing; " << homopolymerHalves
			<< " stopped before a homopolymer of " << stopAtHomopolymer << "+ bases, " << nearArmHalves
			<< " of them dropped as it starts within the minimum capture length of the arm), from "
			<< totalPairs.load() << " pairs of " << sampleOrder.size() << " samples; see " << cutsFnp << std::endl;
	return 0;
}

}  // namespace njhseq
