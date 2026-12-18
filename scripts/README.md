# scripts

| File | Does |
|---|---|
| `benchmark.sh <label> <stage ...>` | runs short pieces of each stage of the chain and writes content digests of the artifacts to `output/benchmark/<label>/`; stages and what each runs: header of the script. A label is never overwritten |
| `benchmark_compare.sh <label a> <label b>` | compares two benchmark records artifact by artifact |
| `config_get.sh <KEY>` | prints the value of one key of `configs/analysis.config` (with `DIJET_MODE=stored`: of `configs/stored_result.config` where it sets the key); stops with exit 9 if the key is missing. Used by the wrappers so that they and the macros read the same file |
| `root_digest.C` | content digest of a ROOT file (histogram contents and errors, tree entries, stored text), independent of the file's write date and compression |
| `make_flavor_split.sh [store]` | flavor-split response trees for the quark / gluon cross check (`macros/analysis/crosschecks/split_flavor_f84.C`); stops if the output exists |
| `make_manifest.sh [baseline commit]` | rewrites `docs/history/MANIFEST.tsv`: every file against the baseline commit (identical, modified, renamed, new, removed), on a temporary git index |
