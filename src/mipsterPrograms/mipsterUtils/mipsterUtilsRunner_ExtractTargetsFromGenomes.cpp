/*
 * mipsterUtilsRunner_ExtractTargetsFromGenomes.cpp
 *
 *  Created on: Aug 29, 2018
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
#include "mipsterUtilsRunner.hpp"
#include <SeekDeep/utils.h>
#include "mipster/setUp/ExpectedTargets.hpp"


namespace njhseq {


int mipsterUtilsRunner::ExtractTargetsFromGenomes(
		const njh::progutils::CmdArgs & inputCommands) {
	bfs::path mipArmsFnp;
	ExpectedTargetsPars pars;
	std::string measureReadLengthFrom;
	uint32_t readTrim = 1;
	mipsterUtilsSetUp setUp(inputCommands);
	setUp.description_ = "Find each mip's capture in a set of genomes and work out the read pair overlaps (stitching statuses) to expect for it. "
			"Writes to --dout/forMIPWrangler: mipArms.tsv (the arms with pairOverlapStatusesAllowed set), expectedTargets.tsv, overlapStatuses.txt and refSeqs.fasta";
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(mipArmsFnp, "--mipArmsFilename", "Name of the mip arms file, several can be given separated by commas", true);
	pars.extractPars_.setUpCoreOptions(setUp, false);
	setUp.setOption(measureReadLengthFrom, "--measureReadLengthFrom", "Fastq(s) to take the read length from (the longest of their first 1000 reads), separated by commas, instead of --pairedEndLength");
	setUp.setOption(readTrim, "--readTrim", "Bases trimmed off the end of each read before stitching (mipProcessSample --r1Trim/--r2Trim, 1 by default)");
	setUp.setOption(pars.minOverlap_, "--minOverlap", "The least overlap stitching needs");
	setUp.setOption(pars.window_, "--overlapWindow", "Fragments within this many bases of the read length can stitch either way (indels not in the genomes)");
	setUp.setOption(pars.keepExtractions_, "--keepExtractions", "Keep the per mip extraction directories");
	bool overwriteOverlapStatuses = false;
	setUp.setOption(overwriteOverlapStatuses, "--overwriteOverlapStatuses", "Replace overlap statuses already in the arms table, otherwise only empty or NA cells are filled");
	bool useBowtie2 = false;
	setUp.setOption(useBowtie2, "--useBowtie2", "Find the arms with bowtie2 instead of blastn (blastn, the default, needs <genome>_blastdb databases next to the genomes and is much faster)");
	if (useBowtie2) {
		pars.extractPars_.useBlast = false;
	}
	uint32_t rawReadLength = pars.extractPars_.pairedEndLength;
	if (!measureReadLengthFrom.empty()) {
		std::vector<bfs::path> fastqs;
		for (const auto & f : tokenizeString(measureReadLengthFrom, ",")) {
			fastqs.emplace_back(f);
		}
		rawReadLength = measureReadLength(fastqs);
	}
	if (std::numeric_limits<uint32_t>::max() == rawReadLength || 0 == rawReadLength) {
		setUp.failed_ = true;
		setUp.addWarning("need --pairedEndLength or --measureReadLengthFrom");
	}
	setUp.finishSetUp(std::cout);

	njh::files::makeDir(pars.extractPars_.outputDirPars);
	const auto topDir = pars.extractPars_.outputDirPars.dirName_;
	pars.outDir_ = njh::files::make_path(topDir, "forMIPWrangler");
	pars.readLength_ = rawReadLength > readTrim ? rawReadLength - readTrim : 0;
	setUp.startARunLog(topDir.string());

	MipCollection mips(mipArmsFnp, 6);
	auto expected = determineExpectedTargets(mips, pars);
	const auto armsOut = njh::files::make_path(pars.outDir_, "mipArms.tsv");
	MipCollection::writeCombinedArmsTable(mipArmsFnp, OutOptions(armsOut));
	auto setCount = setOverlapStatusesInArmsTable(armsOut, expected, overwriteOverlapStatuses);
	std::cout << "read length " << rawReadLength << " (" << pars.readLength_ << " after trimming), "
			<< "set overlap statuses for " << setCount << " of " << mips.getMipTars().size() << " mips"
			<< (overwriteOverlapStatuses ? "" : " (cells already in the arms table kept)") << std::endl;
	return 0;
}

}  //namespace njhseq

