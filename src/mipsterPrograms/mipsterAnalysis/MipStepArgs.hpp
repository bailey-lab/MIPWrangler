#pragma once
/*
 * MipStepArgs.hpp
 *
 *  Set up a legacy step's parameters from an extra arguments string (e.g. --clusteringArgs), parsed exactly
 *  as the legacy command would parse them on its command line.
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
#include <njhseq.h>
#include <njhcpp/progutils/CmdArgs.hpp>

namespace njhseq {

/**@brief split extra arguments the way a shell would (whitespace, single and double quotes)
 */
inline VecStr splitArgs(const std::string & args) {
	VecStr ret;
	std::string current;
	bool inWord = false;
	char quote = '\0';
	for (const auto c : args) {
		if ('\0' != quote) {
			if (c == quote) {
				quote = '\0';
			} else {
				current.push_back(c);
			}
		} else if ('\'' == c || '"' == c) {
			quote = c;
			inWord = true;
		} else if (std::isspace(static_cast<unsigned char>(c))) {
			if (inWord) {
				ret.emplace_back(current);
				current.clear();
				inWord = false;
			}
		} else {
			current.push_back(c);
			inWord = true;
		}
	}
	if ('\0' != quote) {
		throw std::runtime_error { njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, unmatched quote in: ", args) };
	}
	if (inWord) {
		ret.emplace_back(current);
	}
	return ret;
}

/**@brief the arguments a legacy step would get, so its parameters are set up exactly as the legacy command does
 */
class StepArgs {
public:
	StepArgs(const std::string & program, const std::string & subProgram, const bfs::path & masterDir,
			const bfs::path & mipArmsFnp, const std::string & extraArgs) {
		//--logFile is required by some steps' set up, only the legacy commands write it
		strs_ = VecStr { program, subProgram, "--masterDir", masterDir.string(), "--mipArmsFilename", mipArmsFnp.string(), "--logFile", subProgram };
		addOtherVec(strs_, splitArgs(extraArgs));
		for (auto & str : strs_) {
			argv_.emplace_back(str.data());
		}
		argv_.emplace_back(nullptr);
	}
	njh::progutils::CmdArgs cmdArgs() {
		return njh::progutils::CmdArgs(static_cast<int>(strs_.size()), argv_.data());
	}
private:
	VecStr strs_;
	std::vector<char *> argv_;
};

}  // namespace njhseq
