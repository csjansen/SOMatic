# The clean-up, December 2026

All programs, their names, their options and their file formats stayed the
same, so existing scripts keep working. The code moved from one long file per
program in `bin/` to a shared library in `src/somatic/` and a short file per
program in `src/tools/`.

`make test` builds the version from before the clean-up out of this
repository's history and compares every program with it, byte for byte.

## New

- `trainsom -Device gpu` trains on a graphics card through OpenCL.
- `-Seed` gives the same result every time, with any number of trials and
  threads. Before, trials shared one random number generator and one shuffled
  list, so runs with more than one trial could not be repeated.
- `metasom -Seed` and `metasom -KMeansRounds`.
- `-Threads` on the programs that use several. The trainer used to start one
  thread per trial, however many there were.
- Missing files, wrong sizes and misspelt options are reported. They used to be
  ignored, or to crash later.

## Speed

Measured on 4 threads of a 2.1 GHz Xeon, with g++ 13. Best of 2 or 3 runs, in
seconds. The outputs were identical, except for `cluster`, where the old version
was timed with its bug fixed.

| Step | Data | Before | After |
| --- | --- | ---: | ---: |
| Train, 4 trials | 4,000 x 60 rows, 40 x 60 map, 10 epochs | 2.52 | 0.69 |
| Train, 1 trial | 12,380 x 128 rows, 40 x 60 map, 2 epochs | 6.26 | 1.37 |
| Train, Pearson | 4,000 x 60 rows, 20 x 30 map, 10 epochs | 2.03 | 0.29 |
| Score | 26,041 x 60 rows, 20 x 30 map | 1.68 | 0.42 |
| Cluster units | 1,200 units | 4.5 | 0.06 |
| Metacluster | 600 units, 5 to 14 clusters, 4 trials | 3.4 | 0.03 |
| Genes near regions | 4,000 regions, 12,380 genes | 3.3 | 0.05 |
| Link units | 600 x 600 units | 6.6 | 0.06 |

The last four are single runs. Most of the training time went into comparing
each row with every unit, one unit at a time. The trainer now compares many
units at once, and stops early on groups of units that cannot win. The other
steps went through all pairs over and over; they now keep an index.

**The GPU code has not run on a real GPU.** It was tested with pocl, which runs
OpenCL on the processor. There it gave the same maps as the processor code, byte
for byte in double precision. Its speed on a graphics card is unknown.
Everything was tested on Linux, with g++ 13 and clang 18, and not on a Mac.

## Fixed, and results change

| Where | What was wrong |
| --- | --- |
| `scoresom -Log2` | Scored with log2(x), while the trainer uses log2(x+1). A row with any zero in it became minus infinity and landed on unit 0,0. In the code since August 2023. |
| `scoresom -DistanceMetric Pearson` | Wrote past the end of its memory, and gave every row a distance of 0. |
| `cluster` | Each unit was divided by a running total that was never set to 0, instead of by its own mean. `-NoNormalize` was not affected. |
| `cutree` | Compared each sample with the wrong height, rounded the tallest height down to a whole number, and could leave the last group out. It usually gave too many dimensions: 32 instead of 19 at `-CutLevel 40` on the example data. That number sets the penalty in `metasom`, so it can change how many metaclusters you get. |
| `trainsom` with a header line | A first line that starts with `#`, as in `example.matrix`, counted as a row, and any extra tab in it as a sample. The map then had an extra empty sample. |
| `buildSiteMT.sh` | Its `-Timesteps` never reached the trainer, which always did 100 epochs. The script now passes everything on to `buildSite.sh`. |
| `metasom -DistanceMetric Cosine` | Never finished, because Cosine was missing. It is there now, and in `cluster` too. |
| Pearson with a flat profile | Gave "not a number", which could send every row to unit 0,0. A flat profile now counts as least similar. |
| `getgenes`, `LinkUnits` with TwoClosest | A gene near the start of a chromosome (50 kb, or 1 Mb when linking) got a region that ended at 0. |
| `regionCounts` | A run that resumed from its `temp_` files used a different total number of reads, and so other RPKMs. Two files with the same name in different folders shared one count. |
| `metasom` | If two clusters picked the same first unit, leftovers of the first attempt stayed in the second. Rare: it never came up in the comparisons. |
| Repeated names | When two rows had the same name, `scoresom` used the last row's values for both. |

## Left as it was, for you to decide

These work, but may not be what you meant. Changing them changes results.

- `metasom` does a single round of k-means. The loop looks as if it should go
  on until nothing changes, but it stops after the first round.
  `-KMeansRounds 0` does go on.
- `metasom`'s AIC uses each cluster's sum of squares where the usual formula has
  its variance.
- `LinkUnits` had a filter for links without support from a neighbouring unit,
  but it tested the link itself and so let everything through. It is gone, with
  the same result.
- `LinkUnits` drops a peak that starts before a gene's region and ends inside it.
- `getgenes` and `LinkUnits` round region boundaries by up to 8 bases beyond
  position 16,777,216.
- `getGO` only recognises Ensembl IDs, and `-Sanity` has no effect.
- The R scripts and the website in `Som_Package.tgz` were not touched.

## Licence and sources

- `LICENSE` is the GPL version 2, but the notices in the code say version 3 or
  later. One of them needs to change.
- `getGO` and two others held code for the incomplete beta function that
  appears to come from the book Numerical Recipes, whose licence does not allow
  sharing it. Nothing used it, and it is gone. The Fisher's exact test was
  written anew.

## Removed

- `trainQuick`, an older copy of the trainer that no script used.
- `-Rows auto`, which needed a program that was never in the repository.
- Four compiled programs and an old cluster job script.
