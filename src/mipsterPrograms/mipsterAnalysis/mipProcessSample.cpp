/*
 * mipProcessSample.cpp
 *
 *  Stage 1 of the slim pipeline: extract, stitch, quality filter and barcode correct one sample,
 *  keeping the reads in memory and writing a handful of files instead of a directory per mip target.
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
#include "MipStepArgs.hpp"
#include "mipster/setUp/SampleFastqs.hpp"
#include "mipster/extraction/UmiFirstStitcher.hpp"
#include <njhcpp/IO/BlockGzip.hpp>

#include <sys/resource.h>

namespace njhseq {

namespace {

/**@brief this process's peak resident memory in MB
 */
double peakRssMb() {
	struct rusage usage {};
	getrusage(RUSAGE_SELF, &usage);
#if defined(__APPLE__)
	return static_cast<double>(usage.ru_maxrss) / (1024.0 * 1024.0);
#else
	return static_cast<double>(usage.ru_maxrss) / 1024.0;
#endif
}

}  // namespace

int mipsterAnalysisRunner::mipProcessSample(const njh::progutils::CmdArgs & inputCommands) {
	std::string sample;
	VecStr inputFiles;
	bfs::path sampleInputFiles = "";
	bfs::path splitCutLengths = "";
	bfs::path outDir = "./";
	bool overWrite = false;
	int32_t stitchMatchScore = 2;
	int32_t stitchMismatchScore = -2;
	uint32_t stitchGapOpen = 10;
	uint32_t stitchGapExtend = 1;
	bool clusterSamples = false;
	std::string clusteringArgs;
	bool stitchEachPair = false;
	double maxHeldMemoryGb = 0;
	UmiStitchPars umiPars;
	uint32_t umiHqQual = umiPars.hqQual_;
	mipIllumArmExtractionPars exPars;
	mipBarcodeCorrectionPars barPars;
	mipsterAnalysisSetUp setUp(inputCommands);
	setUp.description_ = "Extract, stitch, quality filter and barcode correct the reads of one sample for all mip targets, keeping reads in memory; "
			"writes <sample>.barcodeCorrected.fastq.gz (one block per mip family, indexed by <sample>.barcodeCorrected.fastq.gz.idx), "
			"<sample>.targetStats.tsv, <sample>.sampleStats.tsv and <sample>.log.json to --outDir; "
			"with --clusterSamples it also clusters each family and writes <sample>.sampleClusters.fastq.gz instead of the barcode corrected reads";
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(sample, "--sample", "Sample name", true);
	setUp.setOption(inputFiles, "--fastqs", "Comma separated paired fastq.gz files for the sample (names ending in _R1/_R2 or _1/_2, optionally then _001, .fastq.gz), or use --sampleInputFiles");
	setUp.setOption(sampleInputFiles, "--sampleInputFiles", "A table with columns sample and files (comma separated), e.g. resources/sampleInputFiles.tab.txt from mipSetup");
	setUp.setOption(exPars.mipArmsFileName, "--mipArmsFilename", "Name of the mip arms file, several can be given separated by commas (combined panels)", true);
	setUp.setOption(outDir, "--outDir", "Directory to write the sample's files to (created if needed)");
	setUp.setOption(overWrite, "--overWrite", "Overwrite the sample's files if they exist");
	setUp.setOption(stitchMatchScore, "--stitchMatchScore", "Match Score for stitching alignments");
	setUp.setOption(stitchMismatchScore, "--stitchMismatchScore", "Mismatch penalty for stitching alignments");
	setUp.setOption(stitchGapOpen, "--stitchGapOpen", "Gap opening penalty for stitching alignments");
	setUp.setOption(stitchGapExtend, "--stitchGapExtend", "Gap extending penalty for stitching alignments");
	//extraction options, the same as mipExtractByArmMultiple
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
	setUp.setOption(exPars.noArmDimerCheck, "--noArmDimerCheck", "Don't look for arm dimers, pairs where an extension arm is followed (almost) directly by a ligation arm with no capture");
	setUp.setOption(splitCutLengths, "--splitCutLengths", "Table of the cut for each R1/R2 half (mip_id, r1Cut, r2Cut; splitCutLengths.tsv from mipSplitCutLengths), for the halves without split_r1_length/split_r2_length in the arms table; the rest use --splitReadLength");
	setUp.setOption(exPars.splitReadLength, "--splitReadLength", "For mips analysed as R1/R2 halves (NoOverlap in pairOverlapStatusesAllowed), the read length the halves are cut to, barcode and arm included; reads shorter than this fail that half");
	setUp.setOption(exPars.armDimerAllowableErrors, "--armDimerAllowableErrors", "The most mismatches allowed in each arm when checking for arm dimers (both arms are in the high quality start of the reads); tandem repeats can look like an arm if this is high");
	setUp.setOption(exPars.armDimerMaxInsert, "--armDimerMaxInsert", "The most bases between the extension arm and a ligation arm for a pair to count as an arm dimer");
	setUp.setOption(exPars.armDimerMaxOverlap, "--armDimerMaxOverlap", "The most bases a ligation arm can start before the end of the extension arm (the arms overlap) for a pair to count as an arm dimer");
	setUp.setOption(exPars.processPairPars_.r1Trim_, "--r1Trim", "Number of Bases to trim off at the end of the r1 read");
	setUp.setOption(exPars.processPairPars_.r2Trim_, "--r2Trim", "Number of Bases to trim off at the end of the r2 read");
	setUp.setOption(exPars.processPairPars_.errorAllowed_, "--overLapErrorAllowed", "The fraction of high quality mismatches allowed in the R1/R2 overlap when stitching, rounded down, so an overlap under 1/this bases can have none (as SeekDeep's --overLapErrorAllowed)");
	//barcode correction options, the same as mipBarcodeCorrectionMultiple
	setUp.setOption(barPars.barcodeIdentity, "--barcodeIdentity", "The amount of identity between reads to allow for same barcode clustering");
	setUp.setOption(barPars.qualRep, "--qualCalculation", "How to calculate the per base quality scores of the barcode consensus");
	//higher than the legacy commands' 20000: the reads are held before down sampling either way, so keeping more costs little memory
	barPars.downSampleAmount_ = 50000;
	setUp.setOption(barPars.doNotDownSample_, "--doNotDownSample", "Don't down sample targets with many reads");
	setUp.setOption(barPars.downSampleAmount_, "--downSampleAmount", "Down sample targets with more reads than this, by whole barcode families");
	setUp.setOption(barPars.seed_, "--downSampleSeed", "Seed for down sampling, the barcode families kept depend on this seed, the sample and the target");
	setUp.setOption(clusterSamples, "--clusterSamples", "Also cluster each mip family of the sample and write <sample>.sampleClusters.fastq.gz (one block per family) instead of the barcode corrected reads, "
			"so population clustering batches only population cluster; only for runs without contamination correction, which needs every sample's barcodes");
	setUp.setOption(clusteringArgs, "--clusteringArgs", "Extra arguments for the clustering with --clusterSamples, the same as for mipClusteringMultiple");
	setUp.setOption(stitchEachPair, "--stitchEachPair", "Stitch every read pair and correct barcodes from the stitched reads (the default before barcode grouping), "
			"instead of grouping each target's pairs by barcode (UMI) and stitching one consensus pair per barcode; "
			"by default pairs that differ from their barcode's consensus are stitched on their own, and barcodes without a majority are stitched pair by pair and corrected as with this flag");
	setUp.setOption(maxHeldMemoryGb, "--maxHeldMemoryGb", "The most memory (GB) the reads held between extraction and barcode correction may use; over it, whole barcode "
			"families of the deepest targets are dropped (counted as down sampled) until under it. 0 for no limit. "
			"Separately, unless --doNotDownSample, a target holding more than 4x --downSampleAmount reads drops half its families");
	setUp.setOption(umiPars.maxMismatches_, "--umiMaxMismatches", "Without --stitchEachPair, the most high quality bases a read (R1 or R2) can differ from its barcode's consensus by and still be part of it");
	setUp.setOption(umiHqQual, "--umiHqQual", "Without --stitchEachPair, the quality at which a base that differs from the consensus counts as a mismatch");
	setUp.pars_.gap_ = "5,1";
	setUp.pars_.gapRight_ = "0,0";
	setUp.pars_.gapLeft_ = "0,0";
	setUp.processAlignerDefualts();
	setUp.finishSetUp(std::cout);

	const bool umiBeforeStitch = !stitchEachPair;
	njh::stopWatch watch;
	umiPars.hqQual_ = static_cast<uint8_t>(std::min<uint32_t>(umiHqQual, 255));
	exPars.sampleName = sample;
	barPars.sampleName = sample;
	barPars.allowableErrors = exPars.allowableErrors;
	barPars.wiggleRoom = exPars.wiggleRoom;
	exPars.verbose_ = setUp.pars_.verbose_;

	// input files
	if (inputFiles.empty() == sampleInputFiles.empty()) {
		throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, give exactly one of --fastqs or --sampleInputFiles") };
	}
	if (!sampleInputFiles.empty()) {
		table inputTab(sampleInputFiles, "\t", true);
		inputTab.checkForColumnsThrow(VecStr { "sample", "files" }, __PRETTY_FUNCTION__);
		for (const auto & row : inputTab) {
			if (sample == row[inputTab.getColPos("sample")]) {
				inputFiles = njh::tokenizeString(row[inputTab.getColPos("files")], ",");
			}
		}
		if (inputFiles.empty()) {
			throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, no files for sample ", sample, " in ", sampleInputFiles) };
		}
	}
	VecStr warnings;
	auto sampleIOOpts = pairSampleFiles(inputFiles, warnings);
	for (const auto & w : warnings) {
		std::cerr << "Warning for sample " << sample << ": " << w << std::endl;
	}

	// outputs
	ensureDirectory(outDir);
	const auto barCorFnp = njh::files::make_path(outDir, sample + (clusterSamples ? ".sampleClusters.fastq.gz" : ".barcodeCorrected.fastq.gz"));
	const auto targetStatsFnp = njh::files::make_path(outDir, sample + ".targetStats.tsv");
	const auto sampleStatsFnp = njh::files::make_path(outDir, sample + ".sampleStats.tsv");
	const auto logFnp = njh::files::make_path(outDir, sample + ".log.json");
	for (const auto & fnp : { barCorFnp, targetStatsFnp, sampleStatsFnp, logFnp }) {
		if (bfs::exists(fnp) && !overWrite) {
			throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, ", fnp, " already exists, use --overWrite to overwrite") };
		}
	}

	MipCollection mips(exPars.mipArmsFileName, exPars.allowableErrors);
	mips.setAllMinCaptureLength(exPars.minCaptureLength);
	mips.setAllWiggleRoomInArm(exPars.wiggleRoom);
	if (!splitCutLengths.empty()) {
		mips.setSplitCutLengths(splitCutLengths);
	}
	auto allMipTargets = mips.getMipTars();
	MipNameSorter::sort(allMipTargets);
	auto allMipFamilies = mips.getMipFamilies();

	// extraction
	uint64_t maxLen = exPars.minCaptureLength * 2;
	aligner alignerObjForFamilyDet(maxLen, setUp.pars_.gapInfo_, setUp.pars_.scoring_);
	auto scoringForStitching = substituteMatrix::createScoreMatrix(stitchMatchScore, stitchMismatchScore, false, true, true);
	aligner alignerObjForStitching(maxLen, gapScoringParameters(stitchGapOpen, stitchGapExtend, 0, 0, 0, 0), scoringForStitching, false);
	alignerObjForStitching.qScorePars_.qualThresWindow_ = 0;
	HeldReadBudget::Pars budgetPars;
	budgetPars.maxBytes_ = static_cast<uint64_t>(std::max(0.0, maxHeldMemoryGb) * 1024.0 * 1024.0 * 1024.0);
	budgetPars.targetReadCap_ = barPars.doNotDownSample_ ? 0 : 4 * static_cast<uint64_t>(barPars.downSampleAmount_);
	budgetPars.seed_ = barPars.seed_;
	budgetPars.sampleName_ = sample;
	HeldReadBudget budget(budgetPars);
	PassedReadSink bucketSink(mips, &budget);
	UmiGroupingSink umiSink(mips, &budget);
	MipExtractor::StitchedReadSink & sink = umiBeforeStitch ? static_cast<MipExtractor::StitchedReadSink &>(umiSink) : bucketSink;
	auto & passedReads = umiBeforeStitch ? umiSink.passed_ : bucketSink.passed_;
	MipExtractor extractor(setUp.pars_.verbose_);
	njh::stopWatch extractionWatch;
	auto exResults = extractor.extractStitchToSink(sampleIOOpts, mips, allMipTargets,
			alignerObjForFamilyDet, alignerObjForStitching, exPars, sink);
	const auto extractionTime = extractionWatch.totalTime();
	PairedReadProcessor umiPairProcessor(exPars.processPairPars_);
	UmiStitchCounts umiCounts;
	double umiStitchTime = 0;

	// barcode correction, one block per family
	aligner alignerObjForBarcodes(800, setUp.pars_.gapInfo_, setUp.pars_.scoring_,
			KmerMaps(setUp.pars_.colOpts_.kmerOpts_.kLength_), setUp.pars_.qScorePars_,
			setUp.pars_.colOpts_.alignOpts_.countEndGaps_,
			setUp.pars_.colOpts_.iTOpts_.weighHomopolyer_);
	std::unordered_map<std::string, BarcodeFilterStats::BarcodeFilterStat> barStats;
	// sample clustering, set up exactly as mipClusteringMultiple sets it up
	mipClusteringParsMultiple clusPars;
	std::unique_ptr<StepArgs> clusArgs;
	std::unique_ptr<njh::progutils::CmdArgs> clusCmd;
	std::unique_ptr<mipsterAnalysisSetUp> clusSetUp;
	std::unique_ptr<aligner> clusAligner;
	if (clusterSamples) {
		clusArgs = std::make_unique<StepArgs>(setUp.commands_.masterProgramRaw_, "mipClusteringMultiple", outDir, exPars.mipArmsFileName, clusteringArgs);
		clusCmd = std::make_unique<njh::progutils::CmdArgs>(clusArgs->cmdArgs());
		clusSetUp = std::make_unique<mipsterAnalysisSetUp>(*clusCmd);
		clusSetUp->setUpMipClusteringMultiple(clusPars);
		clusAligner = std::make_unique<aligner>(800, clusSetUp->pars_.gapInfo_, clusSetUp->pars_.scoring_,
				KmerMaps(clusSetUp->pars_.colOpts_.kmerOpts_.kLength_), clusSetUp->pars_.qScorePars_,
				clusSetUp->pars_.colOpts_.alignOpts_.countEndGaps_,
				clusSetUp->pars_.colOpts_.iTOpts_.weighHomopolyer_);
	}
	double clusteringTime = 0;
	uint64_t clusteringAlignments = 0;
	uint32_t familiesClustered = 0;
	njh::stopWatch barcodeWatch;
	{
		njh::BlockGzipOutputStream barCorOut(barCorFnp, overWrite);
		for (const auto & fam : allMipFamilies) {
			uint32_t mipCorrectedNumber = 0;
			std::stringstream famFastq;
			bool any = false;
			for (const auto & mipName : mips.getMipsForFamily(fam)) {
				if (umiBeforeStitch) {
					auto groups = umiSink.groups_.find(mipName);
					auto ungrouped = umiSink.ungrouped_.find(mipName);
					if (umiSink.groups_.end() != groups || umiSink.ungrouped_.end() != ungrouped) {
						UmiGroups noGroups;
						std::vector<UmiPairRecord> noUngrouped;
						uint32_t emitted = 0;
						njh::stopWatch umiWatch;
						barStats.emplace(mipName, umiFirstCorrectTarget(
								umiSink.groups_.end() != groups ? groups->second : noGroups,
								umiSink.ungrouped_.end() != ungrouped ? ungrouped->second : noUngrouped,
								mips.mips_.at(mipName), fam, umiPairProcessor, alignerObjForStitching, exPars.qFilPars_,
								alignerObjForBarcodes, setUp.pars_, barPars, umiPars, exResults, umiCounts, mipCorrectedNumber,
								[&famFastq, &emitted](const std::shared_ptr<MippedRead> & topRead, double) {
									topRead->seqBase_.outPutFastq(famFastq);
									++emitted;
								}));
						umiStitchTime += umiWatch.totalTime();
						if (umiSink.groups_.end() != groups) {
							umiSink.groups_.erase(groups);
						}
						if (umiSink.ungrouped_.end() != ungrouped) {
							umiSink.ungrouped_.erase(ungrouped);
						}
						any = any || emitted > 0;
						continue;
					}
				}
				auto search = passedReads.find(mipName);
				if (passedReads.end() == search) {
					continue;
				}
				auto & reads = search->second;
				any = any || !reads.empty();
				auto forEachRead = [&reads](const std::function<void(MippedRead &)> & func) {
					MippedRead seq;
					for (const auto & read : reads) {
						seq = MippedRead(read);
						func(seq);
					}
				};
				barStats.emplace(mipName, correctBarcodesForTarget(forEachRead, mips.mips_.at(mipName), fam,
						alignerObjForBarcodes, setUp.pars_, barPars, mipCorrectedNumber,
						[&famFastq](const std::shared_ptr<MippedRead> & topRead, double) {
							topRead->seqBase_.outPutFastq(famFastq);
						}));
				//free the reads as soon as they're used
				std::vector<seqInfo>().swap(reads);
			}
			if (any && clusterSamples) {
				njh::stopWatch clusWatch;
				MipSampleClusters clustered;
				if (clusterMipSampleReads(readObjectsFromFastqText(famFastq.str(), SeqIOOptions::genFastqInGz("")), MipFamSamp(fam, sample),
						clusPars, clusSetUp->pars_, *clusAligner, collapser(clusSetUp->pars_.colOpts_), "", clustered)) {
					barCorOut.writeBlock(fam, clustered.fastqText());
					clusteringAlignments += clustered.alignmentsDone_;
					++familiesClustered;
				}
				clusteringTime += clusWatch.totalTime();
			} else if (any) {
				barCorOut.writeBlock(fam, famFastq.str());
			}
		}
		barCorOut.closeBlocks();
	}
	const auto barcodeTime = barcodeWatch.totalTime() - clusteringTime - umiStitchTime;
	if (budget.budgetThinnings_ > 0) {
		warnings.emplace_back(njh::pasteAsStr("held reads reached --maxHeldMemoryGb ", maxHeldMemoryGb,
				"; whole barcode families of the deepest targets were dropped ", budget.budgetThinnings_, " times (counted in bc_downSampledOutReads)"));
	}
	//reads the budget didn't hold count as down sampled
	for (const auto & thinned : budget.thinned_) {
		if (0 == thinned.second) {
			continue;
		}
		auto bar = barStats.find(thinned.first);
		if (barStats.end() == bar) {
			bar = barStats.emplace(thinned.first, BarcodeFilterStats::BarcodeFilterStat(thinned.first, mips.mips_.at(thinned.first).familyName_)).first;
		}
		bar->second.initial_ += thinned.second;
		bar->second.downSampledOut_ += thinned.second;
	}

	// per target stats
	{
		OutOptions targetStatsOpts(targetStatsFnp);
		targetStatsOpts.overWriteFile_ = overWrite;
		OutputStream out(targetStatsOpts);
		out << njh::conToStr(VecStr { "sample", "mipFamily", "mipTarget",
				"pairsAssigned", "armDimer", "mismatchedArmDimer", "mismatchedArmDimerLigationArms", "stitch_r1EndsInR2", "stitch_r1BeginsInR2", "stitch_perfectOverlap", "stitch_r1AllInR2", "stitch_r2AllInR1", "stitch_overlapFail",
				"badStitch", "failedLigationArm", "failedMinLen", "failedQuality", "containsNs", "passedQC",
				"bc_initialReads", "bc_downSampledOutReads", "bc_ligBarFilteredReads", "bc_barFilteredReads", "bc_consensusReads", "bc_consensusUmis",
				"armDimerUmis", "mismatchedArmDimerUmis" }, "\t") << "\n";
		for (const auto & mipName : allMipTargets) {
			const auto * ex = exResults.stats_.getStatFor(mipName);
			const auto & stitch = exResults.pairStitchingCounts_.at(mipName);
			if (nullptr == ex && 0 == stitch.total) {
				continue;
			}
			auto bar = barStats.find(mipName);
			const bool hasBar = barStats.end() != bar;
			uint32_t sameMipDimers = 0;
			uint32_t otherMipDimers = 0;
			VecStr otherMipDimerArms;
			if (auto dimers = exResults.armDimers_.find(mipName); exResults.armDimers_.end() != dimers) {
				for (const auto & ligArm : dimers->second) {
					if (ligArm.first == mipName) {
						sameMipDimers += ligArm.second;
					} else {
						otherMipDimers += ligArm.second;
						otherMipDimerArms.emplace_back(njh::pasteAsStr(ligArm.first, ":", ligArm.second));
					}
				}
			}
			std::string sameMipDimerUmis = "NA";
			std::string otherMipDimerUmis = "NA";
			if (umiBeforeStitch) {
				uint64_t sameUmis = 0;
				uint64_t otherUmis = 0;
				if (auto dimers = umiSink.dimerUmis_.find(mipName); umiSink.dimerUmis_.end() != dimers) {
					for (const auto & ligArm : dimers->second) {
						(ligArm.first == mipName ? sameUmis : otherUmis) += ligArm.second.size();
					}
				}
				sameMipDimerUmis = estd::to_string(sameUmis);
				otherMipDimerUmis = estd::to_string(otherUmis);
			}
			out << njh::conToStr(toVecStr(sample, mips.mips_.at(mipName).familyName_, mipName,
					stitch.total + sameMipDimers + otherMipDimers, sameMipDimers, otherMipDimers,
					otherMipDimerArms.empty() ? std::string("NA") : njh::conToStr(otherMipDimerArms, ","),
					stitch.r1EndsInR2Combined, stitch.r1BeginsInR2Combined, stitch.perfectOverlapCombined,
					stitch.r1AllInR2Combined, stitch.r2AllInR1Combined, stitch.overlapFail,
					nullptr == ex ? 0 : ex->badStitch(), nullptr == ex ? 0 : ex->failedLig(), nullptr == ex ? 0 : ex->failedMinLen(),
					nullptr == ex ? 0 : ex->failedQual(), nullptr == ex ? 0 : ex->containsNs(), nullptr == ex ? 0 : ex->good(),
					hasBar ? bar->second.initial_ : 0, hasBar ? bar->second.downSampledOut_ : 0,
					hasBar ? bar->second.ligBarFilter_ : 0, hasBar ? bar->second.barFilter_ : 0,
					hasBar ? bar->second.final_ : 0, hasBar ? bar->second.barCoverage_.size() : 0,
					sameMipDimerUmis, otherMipDimerUmis), "\t") << "\n";
		}
	}
	// sample stats
	uint64_t totalAssigned = 0;
	uint64_t totalPassed = 0;
	uint64_t totalConsensusReads = 0;
	uint64_t totalUmis = 0;
	uint64_t totalArmDimers = 0;
	uint64_t totalMismatchedArmDimers = 0;
	for (const auto & dimers : exResults.armDimers_) {
		for (const auto & ligArm : dimers.second) {
			(ligArm.first == dimers.first ? totalArmDimers : totalMismatchedArmDimers) += ligArm.second;
		}
	}
	totalAssigned += totalArmDimers + totalMismatchedArmDimers;
	for (const auto & mipName : allMipTargets) {
		totalAssigned += exResults.pairStitchingCounts_.at(mipName).total;
		if (const auto * ex = exResults.stats_.getStatFor(mipName)) {
			totalPassed += ex->good();
		}
	}
	uint64_t thinnedReads = 0;
	for (const auto & thinned : budget.thinned_) {
		thinnedReads += thinned.second;
	}
	for (const auto & bar : barStats) {
		totalConsensusReads += bar.second.final_;
		totalUmis += bar.second.barCoverage_.size();
	}
	{
		OutOptions sampleStatsOpts(sampleStatsFnp);
		sampleStatsOpts.overWriteFile_ = overWrite;
		OutputStream out(sampleStatsOpts);
		out << "sample\ttotalPairs\tunmatched\tindeterminate\tpairsAssigned\tarmDimers\tmismatchedArmDimers\tpassedQC\tbc_consensusReads\tbc_consensusUmis\tdownSampleAmount\tdownSampleSeed\tthinnedReads\tbudgetThinnings" << "\n";
		out << njh::conToStr(toVecStr(sample, exResults.totalPairs_, exResults.stats_.totalUnmatched(),
				exResults.stats_.indeterminate(), totalAssigned, totalArmDimers, totalMismatchedArmDimers, totalPassed, totalConsensusReads, totalUmis,
				barPars.doNotDownSample_ ? std::string("none") : estd::to_string(barPars.downSampleAmount_), barPars.seed_,
				thinnedReads, budget.budgetThinnings_), "\t") << "\n";
	}
	{
		Json::Value log;
		log["sample"] = sample;
		log["command"] = inputCommands.commandLine_;
		log["workingDir"] = inputCommands.workingDir_;
		log["date"] = njh::getCurrentDate();
		log["inputFiles"] = njh::json::toJson(inputFiles);
		log["warnings"] = njh::json::toJson(warnings);
		log["downSampleSeed"] = njh::json::toJson(barPars.seed_);
		log["armDimerCheck"] = !exPars.noArmDimerCheck;
		log["armDimerMaxInsert"] = njh::json::toJson(exPars.armDimerMaxInsert);
		log["armDimerMaxOverlap"] = njh::json::toJson(exPars.armDimerMaxOverlap);
		log["armDimerAllowableErrors"] = njh::json::toJson(exPars.armDimerAllowableErrors);
		if (!mips.splitTargetsOf_.empty()) {
			//the read bases each R1/R2 half was cut to
			Json::Value cuts;
			for (const auto & parent : mips.splitTargetsOf_) {
				const auto & mip = mips.mips_.at(parent.first);
				cuts[parent.first]["r1Cut"] = mip.splitCut(1, exPars.splitReadLength);
				cuts[parent.first]["r2Cut"] = mip.splitCut(2, exPars.splitReadLength);
			}
			log["splitCuts"] = cuts;
			log["splitCutLengths"] = splitCutLengths.string();
		}
		log["umiBeforeStitch"] = umiBeforeStitch;
		if (umiBeforeStitch) {
			log["umiMaxMismatches"] = njh::json::toJson(umiPars.maxMismatches_);
			log["umiHqQual"] = njh::json::toJson(umiHqQual);
			log["umiStitching"] = umiCounts.toJson();
			log["umiStitchingSecs"] = umiStitchTime;
		}
		log["maxHeldMemoryGb"] = maxHeldMemoryGb;
		log["targetReadCap"] = njh::json::toJson(budgetPars.targetReadCap_);
		log["heldMemoryPeakGb"] = static_cast<double>(budget.peakBytes_) / (1024.0 * 1024.0 * 1024.0);
		log["targetThinnings"] = budget.targetThinnings_;
		log["budgetThinnings"] = budget.budgetThinnings_;
		log["thinnedReads"] = njh::json::toJson(thinnedReads);
		if (umiBeforeStitch) {
			log["ungroupedPairsNotHeld"] = njh::json::toJson(umiSink.ungroupedNotHeld_);
		}
		log["peakRssMb"] = peakRssMb();
		log["extractionSecs"] = extractionTime;
		log["barcodeCorrectionSecs"] = barcodeTime;
		log["clusterSamples"] = clusterSamples;
		if (clusterSamples) {
			log["clusteringSecs"] = clusteringTime;
			log["familiesClustered"] = familiesClustered;
			log["alignmentsForClustering"] = njh::json::toJson(clusteringAlignments);
		}
		log["totalSecs"] = watch.totalTime();
		log["alignmentsForFamilyDetermination"] = njh::json::toJson(alignerObjForFamilyDet.numberOfAlingmentsDone_);
		log["alignmentsForStitching"] = njh::json::toJson(alignerObjForStitching.numberOfAlingmentsDone_);
		log["alignmentsForBarcodes"] = njh::json::toJson(alignerObjForBarcodes.numberOfAlingmentsDone_);
		OutOptions logOpts(logFnp);
		logOpts.overWriteFile_ = overWrite;
		OutputStream out(logOpts);
		out << log << std::endl;
	}
	return 0;
}

}  // namespace njhseq
