#pragma once
/*
 * MipStage2.hpp
 *
 *  The steps after barcode correction for one mip family, on reads in memory: contamination correction
 *  with barcodes shared between samples, clustering each sample, and population clustering.
 *  The legacy directory based commands (mipCorrectForContamWithSameBarcodes, mipClustering and
 *  mipPopulationClustering) and the slim pipeline (mipProcessSample, mipPopulationClusteringBatch) share these.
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
#include "mipster/parameters.h"
#include "mipster/info/info.hpp"
#include "mipster/info/MipsSamplesNames.hpp"
#include <njhseq/programUtils/seqSetUp.hpp>
#include <unordered_set>

namespace njhseq {

/**@brief Read fastq text (e.g. one family block of a block gzip file) the way SeqInput reads a fastq file with these options
 *
 * @param fastq the fastq text
 * @param opts the options to read with (processed, lowerCaseBases_, removeGaps_)
 * @return the reads
 */
std::vector<seqInfo> seqsFromFastqText(const std::string & fastq, const SeqIOOptions & opts);

/**@brief as seqsFromFastqText, as readObjects
 */
std::vector<std::shared_ptr<readObject>> readObjectsFromFastqText(const std::string & fastq, const SeqIOOptions & opts);

/**@brief What contamination correction found for one sample and target
 */
struct MipContaminationCounts {
	uint32_t umis_{0}; /**< barcodes (UMIs) of the sample and target*/
	uint32_t reads_{0}; /**< reads of those barcodes*/
	uint32_t sharedUmis_{0}; /**< barcodes also found in another sample for the same target*/
	uint32_t sharedReads_{0};
	uint32_t removedUmis_{0}; /**< shared barcodes removed*/
	uint32_t removedReads_{0};

	static VecStr header();
	VecStr row() const;
};

/**@brief sample -> target -> counts, every sample and target with reads
 */
using MipContaminationTally = std::map<std::string, std::map<std::string, MipContaminationCounts>>;

/**@brief target -> sample -> barcode -> reads, from the bar, mipTar and readCnt meta of barcode corrected reads' names
 */
using MipBarcodeCounts = std::unordered_map<std::string, std::unordered_map<std::string, strCounter>>;

/**@brief Add a sample's barcodes to counts, from the names of its barcode corrected reads in fastq text (no reads are kept)
 *
 * @param sample the sample
 * @param fastq its barcode corrected reads of one family, as fastq text
 * @param opts how the text is read, as for readObjectsFromFastqText
 * @param counts the counts to add to
 */
void countMipBarcodes(const std::string & sample, const std::string & fastq, const SeqIOOptions & opts, MipBarcodeCounts & counts);

/**@brief What contamination correction does to one family
 */
struct MipContaminationCorrection {
	MipContaminationTally tally_; /**< the barcodes and reads, shared and removed, of every sample and target*/
	std::unordered_map<std::string, std::unordered_map<std::string, std::unordered_set<std::string>>> removed_; /**< sample -> target -> barcodes to remove, only samples with any*/
};

/**@brief Find the barcodes shared with other samples to remove, what mipCorrectForContamWithSameBarcodes does for one family
 *
 * For each target, a barcode found in more than one sample is kept only in the sample with the most reads for it (or in none if
 * there's a tie), and only removed where it has readCutOff reads or fewer.
 *
 * @param mipTargets the targets of the family
 * @param counts every sample's barcode counts of the family, from countMipBarcodes
 * @param readCutOff remove a shared barcode only from samples where it has this many reads or fewer
 * @return the counts and the barcodes to remove
 */
MipContaminationCorrection findContaminationBarcodes(const VecStr & mipTargets, const MipBarcodeCounts & counts, uint32_t readCutOff);

/**@brief Give every read of a sample with barcodes to remove remove=true/false meta, which clustering uses to skip it
 *
 * @param reads the sample's barcode corrected reads of the family
 * @param removed the sample's barcodes to remove, target -> barcodes (MipContaminationCorrection::removed_)
 */
void markContaminationReads(std::vector<std::shared_ptr<readObject>> & reads,
		const std::unordered_map<std::string, std::unordered_set<std::string>> & removed);

/**@brief The clusters of one sample for one mip family
 */
struct MipSampleClusters {
	std::vector<cluster> clusters_; /**< renamed [samp=;mipFam=], with readCnt and barcodeCnt meta*/
	std::vector<std::vector<std::shared_ptr<readObject>>> inputReads_; /**< the barcode reads in each cluster*/
	uint64_t alignmentsDone_{0};

	/**@brief the clusters as written to <mipFam>_clustered.fastq.gz
	 */
	std::string fastqText() const;
};

/**@brief Cluster the barcode corrected reads of one sample and mip family, what mipClustering does for one family
 *
 * @param reads the barcode corrected reads, reads with remove=true meta are skipped
 * @param mipSamp the sample and family
 * @param pars clustering parameters (iterMap, qualRep)
 * @param seqPars program parameters (verbose, io options)
 * @param alignerObj the aligner, its alignment cache is reset
 * @param collapserObj the collapser
 * @param alnCacheDir if not empty, read and write the alignment cache there
 * @param out the clusters
 * @return false if there was nothing to cluster (every read removed)
 */
bool clusterMipSampleReads(const std::vector<std::shared_ptr<readObject>> & reads, const MipFamSamp & mipSamp,
		const mipClusteringPars & pars, const SeqSetUpPars & seqPars, aligner & alignerObj, collapser collapserObj,
		const bfs::path & alnCacheDir, MipSampleClusters & out);

/**@brief Write the clustering info table (info.tab.txt) of clusters read back from <mipFam>_clustered.fastq.gz
 *
 * @param clusters the clusters, with barcodeCnt and readCnt meta
 * @param out the stream to write to
 * @param header write the header line
 * @param prefix written before every row (e.g. "sample\tfamily\t"), not before the header
 */
void writeMipSampleClustersInfo(const std::vector<seqInfo> & clusters, std::ostream & out, bool header, const std::string & prefix = "");

/**@brief A sample's clusters as input to population clustering
 */
struct MipSampleClustersInput {
	std::string sample_;
	std::vector<seqInfo> clusters_; /**< as read from <mipFam>_clustered.fastq.gz with processed names*/
};

/**@brief Population clustering of one mip family, what mipPopulationClustering does without writing its files
 *
 * @param mipFamilyDir the family's population clustering directory, the population is written and read back there
 * @param samples each sample's clusters, in the order of the sample names file (sorted)
 * @param pars population clustering parameters for the family (pars.mipName)
 * @param seqPars program parameters
 * @param alignerObj an aligner, made by the caller so it can cache alignments
 * @param sampColl the collection, set up by the caller for mipFamilyDir; left with the population loaded
 * @return the sample and population tables, empty if no sample had clusters
 */
PopClusTabs popClusterMipFamily(const std::vector<MipSampleClustersInput> & samples,
		const mipPopulationClusteringPars & pars, const SeqSetUpPars & seqPars, aligner & alignerObj,
		collapse::SampleCollapseCollection & sampColl);

/**@brief the longest cluster of the samples, the size population clustering's aligner is made with
 */
uint64_t maxClusterLength(const std::vector<MipSampleClustersInput> & samples);

}  // namespace njhseq
