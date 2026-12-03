#pragma once
/*
 * SampleFastqs.hpp
 *
 *  A sample's paired fastqs, as listed in resources/sampleInputFiles.tab.txt by mipSetup
 */

#include "mipster/common.h"

namespace njhseq {

/**@brief Which read of a pair a fastq is, from its file name, as SeekDeep reads them: a final _R1/_R2 or, failing that, _1/_2 (SRA/ENA),
 * optionally followed by a file number like Illumina's _001, then .fastq.gz
 * @param fileName the file name, without its directory
 * @param pairName set to the name without the read number, the same for both files of a pair
 * @return 1 or 2, or 0 when the name has neither
 */
uint32_t pairedFastqReadNumber(const std::string & fileName, std::string & pairName);

/**@brief The sample a paired fastq belongs to, named as SeekDeep names them: the name before the mate designation, without
 * the illumina suffix (index barcodes, _S, _L) unless that full name is an expected sample,
 * e.g. Lib1 for Lib1_AAGAAGGC-AGCTACCA_S2_L001_R1_001.fastq.gz and SRR123 for SRR123_1.fastq.gz
 * @return the sample name, or empty when the name has no mate designation (see pairedFastqReadNumber)
 */
std::string pairedFastqSampleName(const std::string & fileName, const std::set<std::string> & expectedSamples);

/**@brief Pair a sample's fastqs by their names (see pairedFastqReadNumber), skipping empty files and files without a mate (with a warning)
 */
std::vector<SeqIOOptions> pairSampleFiles(const VecStr & files, VecStr & warnings);

/**@brief Read a table with columns sample and files (comma separated)
 * @return sample -> its files, in the table's order of samples in sampleOrder
 */
std::map<std::string, VecStr> readSampleInputFiles(const bfs::path & sampleInputFiles, VecStr & sampleOrder);

}  // namespace njhseq
