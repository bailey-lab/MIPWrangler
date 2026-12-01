#pragma once
/*
 * HeldReadBudget.hpp
 *
 *  Keeps the reads a sample holds between extraction and barcode correction within a memory budget, by thinning whole
 *  extension barcode families: each target keeps the families whose barcode hash is below its threshold, and a
 *  threshold is halved (dropping about half the target's families) when the target holds far more than the down
 *  sampling keeps, or when the sample is over its budget, deepest target first.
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

#include <njhseq/objects/seqObjects/BaseObjects/seqInfo.hpp>

#include <cstdint>
#include <functional>
#include <limits>
#include <string>
#include <unordered_map>

namespace njhseq {

class HeldReadBudget {
public:
	struct Pars {
		uint64_t maxBytes_ = 0; //!< the most bytes of held reads for the sample, 0 for no limit
		uint64_t targetReadCap_ = 0; //!< a target holding more reads than this is thinned, 0 for no limit
		uint64_t seed_ = 0;
		std::string sampleName_;
	};

	//! frees the held reads of target whose family isn't kept anymore (keeps() is false), returning reads and bytes freed
	using Evictor = std::function<std::pair<uint64_t, uint64_t>(const std::string & target)>;

	explicit HeldReadBudget(Pars pars);

	/**@brief Whether a read of target from extension barcode family extBar is to be held; if not it's counted as thinned
	 */
	bool admit(const std::string & target, const std::string & extBar);

	/**@brief Whether target still keeps family extBar
	 */
	bool keeps(const std::string & target, const std::string & extBar);

	/**@brief Whether target has been thinned (its threshold lowered)
	 */
	bool isThinned(const std::string & target);

	/**@brief Note a read just held, then thin while the target or the sample is over its limit
	 *
	 * countRead false for held data that isn't a read of a barcode family (only its bytes count)
	 */
	void held(const std::string & target, uint64_t bytes, const Evictor & evict, bool countRead = true);

	//! reads not held or evicted, by target
	std::unordered_map<std::string, uint64_t> thinned_;
	uint64_t bytes_ = 0; //!< bytes held now
	uint64_t peakBytes_ = 0;
	uint32_t targetThinnings_ = 0; //!< thresholds halved because a target held more than the target cap
	uint32_t budgetThinnings_ = 0; //!< thresholds halved because the sample was over budget

	const Pars pars_;

	static uint64_t bytesOf(const seqInfo & read);

private:
	struct TargetState {
		uint64_t seedHash_ = 0;
		uint64_t threshold_ = std::numeric_limits<uint64_t>::max();
		uint64_t reads_ = 0;
		uint64_t bytes_ = 0;
	};
	std::unordered_map<std::string, TargetState> targets_;

	TargetState & stateFor(const std::string & target);
	uint64_t familyHash(const TargetState & state, const std::string & extBar) const;
	void halve(const std::string & target, TargetState & state, const Evictor & evict);
};

}  // namespace njhseq
