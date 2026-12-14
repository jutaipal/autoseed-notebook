# Autoseed v2.3 (notebook + pip version)

This package installs:

- A Jupyter notebook interface (`autoseed_v2.2.ipynb`)
- Four compiled C programs:
  - `localmax-motif`
  - `seedextender`
  - `motifsimilarity`
  - `genint-PWM`

During installation (`pip install .` or via GitHub), the C source is downloaded
from the original repositories and compiled automatically.

## Installation (from GitHub)

```bash
pip install git+https://github.com/jutaipal/autoseed-notebook.git
```

## What is new in v2.3

The pipeline follows the current algorithm, and each change has a switch at the top of
`src/autoseed/core.py` (v2.2 behaviour is `SEED_SORT = "signal"`, `USE_COLUMN_RULE = False` and an explicit
count threshold):

- **Seeds are ranked by excess** (signal - lambda x background) rather than by raw signal count. Ranking by
  count lets abundant low-enrichment k-mers fill the seed list; on ATAC peaks GATA's best k-mer is rank 31 by
  excess but far down by count, so it never became a seed. Over four datasets this took matched database
  motifs from 45 to 60.
- **The count threshold scales with the data** when given as `auto` or left out: one count per 40 kb of
  signal, clamped to 5..100. A fixed threshold drops real motifs in small sets - in 1,000 sequences of 200 bp a
  motif present in a third of them has about 35 exact k-mer matches, below the old default of 100. On 1,000
  cell-type-specific ATAC peaks this took matched motifs from 2 to 5, and on a 2,000-peak set from 3 to 14.
- **Duplicates are decided by the column statistic** instead of a correlation cutoff: the matrices are aligned
  and each aligned column tested for a base-frequency difference larger than its own sampling error (z >= 4)
  and large enough to matter (shift >= 0.25). ETS class I and class II no longer collapse into one, while
  replicates of the same motif still merge whatever the sequencing depth.
- **Written `.svg` files carry a provenance comment**: version, UTC timestamp, source `.pfm`, seed ordering,
  resolved count threshold and the similarity rule in force.

The compiled programs are pinned to the versions that carry the matching features: `localmax-motif` with the
shard length rule (`-shardlen`), `seedextender` with the shard extension (on by default) and the fixed
local-max table reader, and `motifsimilarity_v3`, which reports the cosine and the column statistic on every
run.
