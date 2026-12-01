# Arms tables per panel

Each `<panel>/mipArms.txt` is an arms table for `mipSetup --mipArmsFilename`. It has no
`pairOverlapStatusesAllowed` column, because how a mip's read pairs overlap depends on the read length. Each project
gets its statuses from the genomes at its own read length: `ExtractTargetsFromGenomes --measureReadLengthFrom <fastqs>`
writes an arms table that includes them.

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
