# Arms tables per panel

Each `<panel>/mipArms.txt` is an arms table for `mipSetup --mipArmsFilename`. The tables leave
`pairOverlapStatusesAllowed` out (or NA), because how a mip's read pairs overlap depends on the read length. Each project
gets its statuses from the genomes at its own read length: `ExtractTargetsFromGenomes --measureReadLengthFrom <fastqs>`
writes an arms table that includes them, or `mipSetup --genomeDir` sets them. Both fill only empty or NA cells, unless
given `--overwriteOverlapStatuses`.

The one status set by hand is PvG's RBP2c mip3, `R1EndsInR2,R1BeginsInR2,PerfectOverlap`. PvP01 has two copies of a
~72 bp tandem repeat in its target (161 bp), and a common allele has one copy (89 bp). With its arms and barcodes that
allele is about as long as 2x150 reads, so its pairs read through or overlap perfectly, which the genomes don't predict.
In PRJNA1117913 (2x150) the genome statuses alone keep 224 of its 3,895 UMIs; with these, all of them.

| panel | mipsets | mips |
|---|---|---|
| DR23K | DR23KE | 185 |
| IBC2 | IBC2FULL | 2,128 |
| DR2 | DR2 | 814 |
| IBC | IBC | 1,793 |
| PvG | PvG | 741 |
| PvFST | PvFST | 890 |
| PvMAF5 | PvMAF5 | 306 |
| PvMAF40 | PvMAF40 | 426 |

The four Pv panels are from Popkin-Hall et al. 2024 (Nat Commun 15:10219). PvG is a tiled gene panel and is captured on
its own. PvFST, PvMAF5 and PvMAF40 are SNP panels that are captured together.

`stitchingFails_2x150.tsv` lists mips whose reads should overlap at 2x150, according to the genomes, but don't stitch in
real 2x150 data. The cause is almost always a long homopolymer. Each listed mip had:

- at least 1000 pairs;
- under 10% of them stitched;
- at least 30% failed on overlap;
- at least one half still usable, meaning at least 75% of its pairs pass and it has at least 40 insert bases once it
  stops before the homopolymer (`mipSplitCutLengths`).

Setting them to `NoOverlap` analyses them as R1/R2 halves. On the IBC2 controls that raised the share of UMIs matching
a 3D7, 7G8 or Dd2 target from 58% to 91–94%. Mips that stitch at 10–50% aren't listed.

The data came from the DR23K controls (none listed), the IBC2 controls, PRJNA926345 (DR2 and IBC) and PRJNA1117913 (the Pv panels).
