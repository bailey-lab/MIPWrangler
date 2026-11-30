#pragma once
/*
 * SampleFastqs.hpp
 *
 *  A sample's paired fastqs, as listed in resources/sampleInputFiles.tab.txt by mipSetup
 */

#include "mipster/common.h"

namespace njhseq {

/**@brief Pair a sample's fastqs by their _R1_/_R2_ names, skipping empty files and files without a mate (with a warning)
 */
std::vector<SeqIOOptions> pairSampleFiles(const VecStr & files, VecStr & warnings);

/**@brief Read a table with columns sample and files (comma separated)
 * @return sample -> its files, in the table's order of samples in sampleOrder
 */
std::map<std::string, VecStr> readSampleInputFiles(const bfs::path & sampleInputFiles, VecStr & sampleOrder);

}  // namespace njhseq
