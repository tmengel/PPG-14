# JER smearing

`JERSmear_dlis_2026-12-09.root`: copy of `/sphenix/user/tmengel/ppg14/JERSmear_dlis_2026-12-09.root` (D. Lis, 2026-12-09), copied
2026-12-16 on Tanner's order; md5 in `MANIFEST.md5`. Additional relative smearing of the simulated jet pT as a function of pT:
histograms `h_jer_smear_r0{2..8}_{EMfracJES,legacyJES}_{nominal,sysup,sysdown}`, 970 bins of 0.1 GeV from 3 to 100 GeV.

For this analysis: `h_jer_smear_r03_EMfracJES_*`. Values read 2026-12-16 (nominal / up / down):
10 GeV 0.094 / 0.129 / 0.058, 20 GeV 0.065 / 0.073 / 0.054, 30 GeV 0.053 / 0.064 / 0.041, 40 GeV 0.047 / 0.063 / 0.030.

**Not the smearing of the result of 2026-12-15**, which used a flat 6.0 % (+- 2.4 points): `JER_SOURCE: flat` with
`JER_FLAT` / `JER_STEP` of `configs/analysis.config` (the mode `DIJET_MODE=stored`). The default is now `JER_SOURCE: file`
(this file); no response trees were made with it yet, see `docs/RERUN_NEW_NOMINAL.md`.
