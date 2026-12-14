# Changes

## v2.3.0 (2026-12-14)

### Changed
- `src/autoseed/core.py` follows the current pipeline: seeds ranked by excess, count threshold scaled to the
  size of the signal set (`auto`), duplicates decided by the column statistic, and a provenance comment in
  every written `.svg`. Each is switchable at the top of the file; v2.2 behaviour is `SEED_SORT = "signal"`,
  `USE_COLUMN_RULE = False` and an explicit count threshold. The logic is identical to `autoseed_v2.3.py` in
  the autoseed repository - the helpers are the same code.
- `setup.py` pins current commits of the compiled programs. The previous pins were months old and predate the
  shard extension, the shard length rule and the column statistic:
  - localmax-motif 6a03607 -> ca45ec6
  - seedextender 07eb219 -> 244b8b3
  - motifsimilarity 33fd738 -> b963099
  genint is unchanged (226eb7f).
- `setup.py` builds `motifsimilarity_v3.c`; upstream renamed the old file to `motifsimilarity_v1_legacy.c`, so
  the previous source name would no longer be found.
