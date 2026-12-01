#pragma once
/*
 * setUpUtils.hpp
 *
 *  Created on: Feb 9, 2016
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

#include "mipster/common.h"


namespace njhseq {


bool checkForFileDirExistence(const bfs::path & fnp, VecStr & warnings);

/**@brief Remove an intermediate directory, retrying for network file systems, and warn instead of throwing if it can't be removed
 *
 * @param dirName the directory to remove
 * @return whether the directory was removed
 */
bool removeIntermediateDir(const bfs::path & dirName);

/**@brief Make a directory and its parents, fine if it already exists or another process makes it at the same time
 *
 * @param dirName the directory to make
 */
void ensureDirectory(const bfs::path & dirName);







}  // namespace njhseq


