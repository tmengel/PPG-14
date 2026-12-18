# src: code built for the nominal chain

| Directory | What | Origin |
|---|---|---|
| `coresoftware_cand6` | sPHENIX coresoftware packages changed for the analysis: `jetbase`, `jetbackground` (rho candidate 6: UE subtraction with calibrated rho payloads), `rhouecalib` | jet-UE task force repository (jstgtf03) at a16f2d6b3 |
| `myana` | tree makers (data, embedding, MDC2), `AnaUtils` | `../../src/myana` |
| `mbskim`, `rhocalsel` | event selection used by the Fun4All macros | `../../src/{mbskim,rhocalsel}` |
| `embedana` | HIJING tower loader and EPD geometry of the MDC2 chain | `../../src/embedana` |
| `dijetana` | headers shared by the macros, installed as `<dijetana/*.h>`: `DijetUtils.h` (analysis config, centrality table, pair helpers), `read_binning.h` (unfolding config), `histo_opps.h`, `dlUtility.h`, `PlotUtils.h`, `EmcalMask.h`, `priorReweightQA.h` | the macro directories of the working area; `read_binning.h`, `histo_opps.h`, `dlUtility.h` from D. Lis's code, reduced to what the chain uses |

Build: `../build.sh [package ...]` into `../install/<release>` (default `ana.589`), autotools, `-Wall -Werror -Wextra -Wshadow`.
`setup.sh` uses this prefix only; there is no fallback to an install of the parent directory.
Static checks: `.clang-tidy` of the directory above (copy of the sPHENIX coresoftware file); results in `../docs/CLEANUP_REPORT.md`.
