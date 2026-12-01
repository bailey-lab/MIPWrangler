/*
 * HeldReadBudget.cpp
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

#include "HeldReadBudget.hpp"
#include "mipster/filtering/BarcodeCorrector.hpp"

namespace njhseq {

HeldReadBudget::HeldReadBudget(Pars pars) : pars_(std::move(pars)) {}

uint64_t HeldReadBudget::bytesOf(const seqInfo & read) {
	//the strings' heap blocks plus allocator overhead
	return sizeof(seqInfo) + read.name_.capacity() + read.seq_.capacity() + read.qual_.capacity() + 48;
}

HeldReadBudget::TargetState & HeldReadBudget::stateFor(const std::string & target) {
	auto found = targets_.find(target);
	if (targets_.end() == found) {
		TargetState state;
		state.seedHash_ = stableDownSampleSeed(pars_.seed_, pars_.sampleName_, target);
		found = targets_.emplace(target, state).first;
	}
	return found->second;
}

uint64_t HeldReadBudget::familyHash(const TargetState & state, const std::string & extBar) const {
	uint64_t hash = state.seedHash_;
	for (const auto c : extBar) {
		hash ^= static_cast<uint8_t>(c);
		hash *= 1099511628211ULL;
	}
	//splitmix64 finalizer, so the high bits the thresholds compare are well mixed
	hash ^= hash >> 30;
	hash *= 0xbf58476d1ce4e5b9ULL;
	hash ^= hash >> 27;
	hash *= 0x94d049bb133111ebULL;
	hash ^= hash >> 31;
	return hash;
}

bool HeldReadBudget::keeps(const std::string & target, const std::string & extBar) {
	auto & state = stateFor(target);
	return std::numeric_limits<uint64_t>::max() == state.threshold_ || familyHash(state, extBar) < state.threshold_;
}

bool HeldReadBudget::isThinned(const std::string & target) {
	return std::numeric_limits<uint64_t>::max() != stateFor(target).threshold_;
}

bool HeldReadBudget::admit(const std::string & target, const std::string & extBar) {
	if (keeps(target, extBar)) {
		return true;
	}
	++thinned_[target];
	return false;
}

void HeldReadBudget::halve(const std::string & target, TargetState & state, const Evictor & evict) {
	state.threshold_ = std::numeric_limits<uint64_t>::max() == state.threshold_ ? (uint64_t(1) << 63) : state.threshold_ / 2;
	const auto freed = evict(target);
	state.reads_ -= std::min(state.reads_, freed.first);
	state.bytes_ -= std::min(state.bytes_, freed.second);
	bytes_ -= std::min(bytes_, freed.second);
	thinned_[target] += freed.first;
}

void HeldReadBudget::held(const std::string & target, uint64_t bytes, const Evictor & evict, bool countRead) {
	auto & state = stateFor(target);
	if (countRead) {
		++state.reads_;
	}
	state.bytes_ += bytes;
	bytes_ += bytes;
	peakBytes_ = std::max(peakBytes_, bytes_);
	if (pars_.targetReadCap_ > 0 && state.reads_ > pars_.targetReadCap_) {
		halve(target, state, evict);
		++targetThinnings_;
	}
	while (pars_.maxBytes_ > 0 && bytes_ > pars_.maxBytes_) {
		auto deepest = targets_.end();
		for (auto it = targets_.begin(); it != targets_.end(); ++it) {
			if (it->second.bytes_ > 0 && (targets_.end() == deepest || it->second.bytes_ > deepest->second.bytes_)) {
				deepest = it;
			}
		}
		if (targets_.end() == deepest) {
			break;
		}
		halve(deepest->first, deepest->second, evict);
		++budgetThinnings_;
	}
}

}  // namespace njhseq
