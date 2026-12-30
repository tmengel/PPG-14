# scripts

| File | Does |
|---|---|
| `compare_root.sh <A> <B> [pattern]` | content comparison of two ROOT files or two directories of ROOT files with `root_digest.C`; SAME / DIFF per file |
| `compare_results.sh <driver output> <published directory>` | compares the output of `macros/analysis/make_final_results.sh` with a published result: text tables number by number, ROOT files object by object, PDFs pixel by pixel; lists the published files the driver does not make |
| `config_get.sh <KEY>` | prints the value of one key of `configs/analysis.config` (with `DIJET_MODE=stored`: of `configs/stored_result.config` where it sets the key); stops with exit 9 if the key is missing. Used by the wrappers so that they and the macros read the same file |
| `root_digest.C` | content digest of a ROOT file (histogram contents and errors, tree entries, stored text), independent of the file's write date and compression |
| `make_flavor_split.sh [store]` | flavor-split response trees for the quark / gluon cross check (`macros/analysis/crosschecks/split_flavor_f84.C`); stops if the output exists |
| `make_manifest.sh` | rewrites `docs/MANIFEST.tsv`: path and md5 of every tracked file |
