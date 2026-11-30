/*
 * ExpectedTargets.cpp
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

#include "ExpectedTargets.hpp"
#include <atomic>
#include <thread>
#include "mipster/setUp/setUpUtils.hpp"
#include "mipster/mipUtils/MipNameSorter.hpp"
#include <SeekDeep/objects/TarAmpSetupUtils/PrimersAndMids.hpp>

namespace njhseq {

std::vector<PairedReadProcessor::ReadPairOverLapStatus> expectedOverlapStatuses(uint32_t minFragment,
		uint32_t maxFragment, uint32_t readLength, uint32_t minOverlap, uint32_t window) {
	using Status = PairedReadProcessor::ReadPairOverLapStatus;
	std::vector<Status> ret;
	const uint32_t maxInsert = 2 * readLength > minOverlap ? 2 * readLength - minOverlap : 0;
	if (minFragment > maxInsert) {
		ret.emplace_back(Status::NOOVERLAP);
		return ret;
	}
	const uint32_t low = minFragment > window ? minFragment - window : 0;
	const uint32_t high = maxFragment + window;
	if (high >= readLength) {
		ret.emplace_back(Status::R1ENDSINR2);
	}
	if (low < readLength) {
		ret.emplace_back(Status::R1BEGINSINR2);
	}
	if (low <= readLength && high >= readLength) {
		ret.emplace_back(Status::PERFECTOVERLAP);
	}
	return ret;
}

std::string overlapStatusesStr(const std::vector<PairedReadProcessor::ReadPairOverLapStatus> & statuses) {
	VecStr strs;
	for (const auto & status : statuses) {
		strs.emplace_back(PairedReadProcessor::getOverlapStatusStr(status));
	}
	return njh::conToStr(strs, ",");
}

PairedReadProcessor::ReadPairOverLapStatus overlapStatusFromStr(const std::string & status) {
	using Status = PairedReadProcessor::ReadPairOverLapStatus;
	const auto upper = njh::strToUpperRet(status);
	for (const auto candidate : { Status::NOOVERLAP, Status::R1BEGINSINR2, Status::R1ENDSINR2, Status::R1ALLINR2, Status::R2ALLINR1, Status::PERFECTOVERLAP, Status::AUTO }) {
		if (PairedReadProcessor::getOverlapStatusStr(candidate) == upper) {
			return candidate;
		}
	}
	throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, unrecognized overlap status: ", status) };
}

std::map<std::string, ExpectedTarget> determineExpectedTargets(const MipCollection & mips, const ExpectedTargetsPars & pars) {
	if (0 == pars.readLength_) {
		throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, the read length needs to be set") };
	}
	ensureDirectory(pars.outDir_);
	auto targets = mips.getExtractionMipTars();
	// the arms as primers: the extension arm starts the capture, the ligation arm (as written) ends it on the other strand
	const auto primersFnp = njh::files::make_path(pars.outDir_, "mip_targets_as_primers.tab.txt");
	{
		OutOptions primersOpts(primersFnp);
		primersOpts.overWriteFile_ = true;
		OutputStream out(primersOpts);
		out << "target\tforward\treverse" << "\n";
		for (const auto & tar : targets) {
			const auto & mip = mips.mips_.at(tar);
			out << tar << "\t" << mip.extentionArm_ << "\t" << mip.ligationArm5_to_3prime_ << "\n";
		}
	}
	auto extractPars = pars.extractPars_;
	extractPars.primersFile = primersFnp;
	extractPars.pairedEndLength = pars.readLength_;
	extractPars.minOverlap = pars.minOverlap_;
	const auto extractionsDir = njh::files::make_path(pars.outDir_, "extractions");
	extractPars.outputDirPars = njh::files::MkdirPar(extractionsDir, true);
	PrimersAndMids ids(primersFnp);
	ids.initPrimerDeterminator();
	extractBetweenSeqs(ids, extractPars);

	std::map<std::string, ExpectedTarget> ret;
	VecStr notFound;
	auto readLens = [](const bfs::path & fnp, std::vector<seqInfo> * keep) {
		std::vector<uint32_t> lens;
		if (!bfs::exists(fnp)) {
			return lens;
		}
		SeqInput reader(SeqIOOptions::genFastaIn(fnp));
		reader.openIn();
		seqInfo seq;
		while (reader.readNextRead(seq)) {
			lens.emplace_back(len(seq));
			if (nullptr != keep) {
				keep->emplace_back(seq);
			}
		}
		return lens;
	};
	std::map<std::string, std::vector<seqInfo>> refSeqsByFamily;
	for (const auto & tar : targets) {
		const auto & mip = mips.mips_.at(tar);
		auto withArms = readLens(njh::files::make_path(extractionsDir, tar, tar + ".fasta"), nullptr);
		std::vector<seqInfo> captures;
		auto withoutArms = readLens(njh::files::make_path(extractionsDir, tar, tar + "_primersRemoved.fasta"), &captures);
		if (withArms.empty()) {
			notFound.emplace_back(tar);
			continue;
		}
		ExpectedTarget expected;
		expected.mip_ = tar;
		expected.uniqueSeqs_ = withArms.size();
		const uint32_t barcodes = mip.extBarcodeLen_ + mip.ligBarcodeLen_;
		expected.minFragment_ = vectorMinimum(withArms) + barcodes;
		expected.maxFragment_ = vectorMaximum(withArms) + barcodes;
		if (!withoutArms.empty()) {
			expected.minCapture_ = vectorMinimum(withoutArms);
			expected.maxCapture_ = vectorMaximum(withoutArms);
		}
		expected.statuses_ = expectedOverlapStatuses(expected.minFragment_, expected.maxFragment_, pars.readLength_, pars.minOverlap_, pars.window_);
		const uint32_t maxInsert = 2 * pars.readLength_ - pars.minOverlap_;
		expected.someTooLongToOverlap_ = expected.maxFragment_ > maxInsert && expected.minFragment_ <= maxInsert;
		ret.emplace(tar, expected);
		for (auto & capture : captures) {
			capture.name_ = njh::pasteAsStr(tar, "--", capture.name_);
			refSeqsByFamily[mip.familyName_].emplace_back(capture);
		}
	}
	{
		OutOptions tabOpts(njh::files::make_path(pars.outDir_, "expectedTargets.tsv"));
		tabOpts.overWriteFile_ = true;
		OutputStream out(tabOpts);
		out << "mip_id\tmip_family\tmipset\tfound\tuniqueCaptures\tminFragment\tmaxFragment\tminCapture\tmaxCapture\treadLength\tminOverlap\texpectedOverlapStatuses\tsomeTooLongToOverlap" << "\n";
		for (const auto & tar : targets) {
			const auto & mip = mips.mips_.at(tar);
			auto search = ret.find(tar);
			out << tar << "\t" << mip.familyName_ << "\t" << mip.mipSet_ << "\t";
			if (ret.end() == search) {
				out << "false\t0\tNA\tNA\tNA\tNA\t" << pars.readLength_ << "\t" << pars.minOverlap_ << "\tNA\tNA" << "\n";
			} else {
				const auto & exp = search->second;
				out << "true\t" << exp.uniqueSeqs_ << "\t" << exp.minFragment_ << "\t" << exp.maxFragment_ << "\t"
						<< exp.minCapture_ << "\t" << exp.maxCapture_ << "\t" << pars.readLength_ << "\t" << pars.minOverlap_ << "\t"
						<< overlapStatusesStr(exp.statuses_) << "\t" << njh::boolToStr(exp.someTooLongToOverlap_) << "\n";
			}
		}
	}
	{
		OutOptions statusOpts(njh::files::make_path(pars.outDir_, "overlapStatuses.txt"));
		statusOpts.overWriteFile_ = true;
		OutputStream out(statusOpts);
		out << "target\tstatus" << "\n";
		for (const auto & exp : ret) {
			out << exp.first << "\t" << overlapStatusesStr(exp.second.statuses_) << "\n";
		}
	}
	{
		auto refOpts = SeqIOOptions::genFastaOut(njh::files::make_path(pars.outDir_, "refSeqs.fasta"));
		refOpts.out_.overWriteFile_ = true;
		SeqOutput writer(refOpts);
		writer.openOut();
		for (const auto & fam : refSeqsByFamily) {
			for (const auto & seq : fam.second) {
				writer.write(seq);
			}
		}
	}
	if (!notFound.empty()) {
		std::cerr << "Warning, " << notFound.size() << " of " << targets.size()
				<< " mips weren't found in the genomes, they keep the overlap statuses from the arms table (see expectedTargets.tsv): "
				<< njh::conToStr(VecStr(notFound.begin(), notFound.begin() + std::min<size_t>(10, notFound.size())), ",")
				<< (notFound.size() > 10 ? ",..." : "") << std::endl;
	}
	if (!pars.keepExtractions_) {
		removeIntermediateDir(extractionsDir);
	}
	return ret;
}

uint32_t setOverlapStatusesInArmsTable(const bfs::path & armsFnp, const std::map<std::string, ExpectedTarget> & expected, bool overwrite) {
	const std::string col = "pairOverlapStatusesAllowed";
	table arms(armsFnp, "\t", true);
	if (!arms.containsColumn(col)) {
		arms.addColumn(VecStr { "NA" }, col);
	}
	const auto mipPos = arms.getColPos("mip_id");
	const auto statusPos = arms.getColPos(col);
	uint32_t setCount = 0;
	for (auto & row : arms.content_) {
		auto search = expected.find(row[mipPos]);
		if (expected.end() == search) {
			continue;
		}
		const auto current = njh::strToLowerRet(row[statusPos]);
		if (overwrite || current.empty() || "na" == current) {
			row[statusPos] = overlapStatusesStr(search->second.statuses_);
			++setCount;
		}
	}
	OutOptions outOpts(armsFnp);
	outOpts.overWriteFile_ = true;
	OutputStream out(outOpts);
	arms.outPutContents(out, "\t");
	return setCount;
}

namespace {
uint32_t longestOfFirstReads(const bfs::path & fastq, uint32_t readsPerFile) {
	uint32_t ret = 0;
	SeqInput reader(SeqIOOptions::genFastqInGz(fastq));
	reader.openIn();
	seqInfo seq;
	uint32_t count = 0;
	while (count < readsPerFile && reader.readNextRead(seq)) {
		ret = std::max<uint32_t>(ret, len(seq));
		++count;
	}
	return ret;
}
}  // namespace

uint32_t measureReadLength(const std::vector<bfs::path> & fastqs, uint32_t readsPerFile) {
	uint32_t ret = 0;
	for (const auto & fastq : fastqs) {
		ret = std::max(ret, longestOfFirstReads(fastq, readsPerFile));
	}
	return ret;
}

std::map<uint32_t, std::vector<bfs::path>> measureReadLengths(const std::vector<bfs::path> & fastqs, uint32_t readsPerFile, uint32_t numThreads) {
	std::vector<uint32_t> lengths(fastqs.size(), 0);
	std::atomic<size_t> next { 0 };
	auto measure = [&]() {
		for (size_t pos = next++; pos < fastqs.size(); pos = next++) {
			lengths[pos] = longestOfFirstReads(fastqs[pos], readsPerFile);
		}
	};
	std::vector<std::thread> threads;
	for (uint32_t t = 0; t < std::max<uint32_t>(1, numThreads); ++t) {
		threads.emplace_back(measure);
	}
	for (auto & t : threads) {
		t.join();
	}
	std::map<uint32_t, std::vector<bfs::path>> ret;
	for (size_t pos = 0; pos < fastqs.size(); ++pos) {
		ret[lengths[pos]].emplace_back(fastqs[pos]);
	}
	return ret;
}

}  // namespace njhseq
