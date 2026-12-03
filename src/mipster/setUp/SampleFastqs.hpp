#pragma once
/*
 * SampleFastqs.hpp
 *
 *  A sample's paired fastqs, as listed in resources/sampleInputFiles.tab.txt by mipSetup
 */

#include "mipster/common.h"

namespace njhseq {

/**@brief Which read of a pair a fastq is, from its file name: *_R1_*.fastq.gz / *_R2_*.fastq.gz (Illumina) or, failing that, *_1.fastq.gz / *_2.fastq.gz (SRA/ENA)
 * @param fileName the file name, without its directory
 * @param pairName set to the name without the read number, the same for both files of a pair
 * @return 1 or 2, or 0 when the name fits neither; throws when it fits both _R1_ and _R2_
 */
uint32_t pairedFastqReadNumber(const std::string & fileName, std::string & pairName);

/**@brief Pair a sample's fastqs by their names (see pairedFastqReadNumber), skipping empty files and files without a mate (with a warning)
 */
std::vector<SeqIOOptions> pairSampleFiles(const VecStr & files, VecStr & warnings);

/**@brief Read a table with columns sample and files (comma separated)
 * @return sample -> its files, in the table's order of samples in sampleOrder
 */
std::map<std::string, VecStr> readSampleInputFiles(const bfs::path & sampleInputFiles, VecStr & sampleOrder);

}  // namespace njhseq
