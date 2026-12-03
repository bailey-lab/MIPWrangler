/*
 * SampleFastqs.cpp
 */

#include "SampleFastqs.hpp"
#include <regex>

namespace njhseq {

uint32_t pairedFastqReadNumber(const std::string & fileName, std::string & pairName) {
	static const std::regex r1_pattern { R"((.*)_R1_(.*)\.fastq\.gz$)" };
	static const std::regex r2_pattern { R"((.*)_R2_(.*)\.fastq\.gz$)" };
	static const std::regex sra_pattern { R"((.*)_([12])\.fastq\.gz$)" };
	std::smatch m1, m2;
	const bool isR1 = std::regex_match(fileName, m1, r1_pattern);
	const bool isR2 = std::regex_match(fileName, m2, r2_pattern);
	if (isR1 && isR2) {
		throw std::runtime_error { njh::pasteAsStr("error, ", fileName, " matches both the *_R1_*.fastq.gz and the *_R2_*.fastq.gz pattern") };
	}
	if (isR1 || isR2) {
		const auto & m = isR1 ? m1 : m2;
		pairName = njh::pasteAsStr(m[1], m[2]);
		return isR1 ? 1 : 2;
	}
	std::smatch mSra;
	if (std::regex_match(fileName, mSra, sra_pattern)) {
		pairName = mSra[1];
		return "1" == mSra[2] ? 1 : 2;
	}
	return 0;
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
			throw std::runtime_error { njh::pasteAsStr("error, ", fileName, " needs to match *_R1_*.fastq.gz/*_R2_*.fastq.gz or *_1.fastq.gz/*_2.fastq.gz") };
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
