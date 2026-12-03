/*
 * SampleFastqs.cpp
 */

#include "SampleFastqs.hpp"
#include <regex>

namespace njhseq {

namespace {
// the mate designation at the end of the name: _R1/_R2, or failing that _1/_2 (SRA/ENA), optionally followed by a
// file number like Illumina's _001; the first group is the name before it
const std::regex illuminaMatePat { R"(^(.+)_R([12])(_[0-9]+)?\.fastq\.gz$)" };
const std::regex numberedMatePat { R"(^(.+)_([12])(_[0-9]+)?\.fastq\.gz$)" };
// SeekDeep's illumina input pattern (ReadPairsOrganizer, elucidatornf IlluminaInput): the first group is the sample
// name without the illumina suffix, e.g. Lib1 for Lib1_AAGAAGGC-AGCTACCA_S2_L001_R1_001.fastq.gz
const std::regex illuminaNamePat { R"(^(.*?)(_[AGCT]{8,}-[AGCT]{8,})?(_S[0-9]+)?(_L[0-9]+)?_R[12](_[0-9]+)?\.fastq(\.gz)?$)" };

uint32_t matchMate(const std::string & fileName, std::smatch & m) {
	if (std::regex_match(fileName, m, illuminaMatePat) || std::regex_match(fileName, m, numberedMatePat)) {
		return "1" == m[2] ? 1 : 2;
	}
	return 0;
}
}  // namespace

uint32_t pairedFastqReadNumber(const std::string & fileName, std::string & pairName) {
	std::smatch m;
	const auto readNum = matchMate(fileName, m);
	if (0 != readNum) {
		pairName = njh::pasteAsStr(m[1], m[3]);
	}
	return readNum;
}

std::string pairedFastqSampleName(const std::string & fileName, const std::set<std::string> & expectedSamples) {
	std::smatch m;
	if (0 == matchMate(fileName, m)) {
		return "";
	}
	const std::string prefix = m[1];
	if (njh::in(prefix, expectedSamples)) {
		return prefix;
	}
	std::smatch nameMatch;
	if (std::regex_match(fileName, nameMatch, illuminaNamePat) && nameMatch[1].length() > 0) {
		return nameMatch[1];
	}
	return prefix;
}

std::vector<SeqIOOptions> pairSampleFiles(const VecStr & files, VecStr & warnings) {
	std::map<std::string, std::pair<bfs::path, bfs::path>> pairs;
	for (const auto & f : files) {
		bfs::path fnp(f);
		const auto fileName = fnp.filename().string();
		if (!bfs::exists(fnp)) {
			throw std::runtime_error { njh::pasteAsStr("error, input file ", fnp, " doesn't exist") };
		}
		if (0 == bfs::file_size(fnp)) {
			warnings.emplace_back(njh::pasteAsStr("skipping empty file ", fnp));
			continue;
		}
		std::string pairName;
		const auto readNum = pairedFastqReadNumber(fileName, pairName);
		if (0 == readNum) {
			throw std::runtime_error { njh::pasteAsStr("error, ", fileName, " needs to end in _R1/_R2 or _1/_2 (optionally then _001) .fastq.gz") };
		}
		auto & slot = 1 == readNum ? pairs[pairName].first : pairs[pairName].second;
		if (!slot.empty()) {
			throw std::runtime_error { njh::pasteAsStr("error, two files for the same read in a pair: ", slot, " and ", fnp) };
		}
		slot = fnp;
	}
	std::vector<SeqIOOptions> ret;
	for (const auto & p : pairs) {
		if (p.second.first.empty() || p.second.second.empty()) {
			warnings.emplace_back(njh::pasteAsStr("skipping ", p.second.first.empty() ? p.second.second : p.second.first, ", its mate is missing or empty"));
			continue;
		}
		ret.emplace_back(SeqIOOptions::genPairedInGz(p.second.first, p.second.second));
		ret.back().outFormat_ = SeqIOOptions::outFormats::FASTQPAIREDGZ;
		ret.back().out_.outExtention_ = "_R1.fastq.gz";
		ret.back().revComplMate_ = true;
	}
	return ret;
}

std::map<std::string, VecStr> readSampleInputFiles(const bfs::path & sampleInputFiles, VecStr & sampleOrder) {
	table inputTab(sampleInputFiles, "\t", true);
	inputTab.checkForColumnsThrow(VecStr { "sample", "files" }, __PRETTY_FUNCTION__);
	std::map<std::string, VecStr> ret;
	sampleOrder.clear();
	for (const auto & row : inputTab) {
		const auto & samp = row[inputTab.getColPos("sample")];
		if (!njh::in(samp, ret)) {
			sampleOrder.emplace_back(samp);
		}
		addOtherVec(ret[samp], njh::tokenizeString(row[inputTab.getColPos("files")], ","));
	}
	return ret;
}

}  // namespace njhseq
