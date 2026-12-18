# JES in-situ factor

`jes_insitu_v3.root`: copy of the CDB payload `JES_Insitu/42/66/4266c547e44fecb5e15f25c7f19449bf_jes_insitu_v3.root`
(the md5 in the CDB file name is the md5 of the file; `MANIFEST.md5`), copied 2026-12-16 on Tanner's order. Per radius: `fJES_pa_R0x`
(constant p_a, 10.5-91 GeV), `gJES_pa_{low,high}_R0x`, `gJES_err_{up,down}_R0x` (total JES uncertainty in %), tree `insitu`
(p_a with statistical, systematic and total errors). Source named in the file: PPG18 production, v3, EM-fraction JES.

Values read 2026-12-16: R = 0.3: p_a = 0.9311 (total -0.0190 / +0.0245; uncertainty graphs 2.07 % up, 2.66 % down at 30 GeV);
R = 0.4: p_a = 0.9347.

The chain reads the R = 0.3 function of this file (`INSITU_SOURCE: file` in `configs/analysis.config`): pT / 0.9311.

`funcs_insitu.root`: older file (R = 0.4, 0.6, 0.8 functions only), not read by the chain.
