# HEPData tables of the external data in the End Matter figures

Downloaded 2026-12-29 from hepdata.net (`/download/submission/ins<ID>/<version>/yaml`), unchanged. Only the tables used are
kept, with the `submission.yaml` of each record. `../make_hepdata_points.py` turns them into `../*_hepdata.txt`, which the
`paper_endmatter_*.C` macros read.

| Directory | Paper (bib key) | Record, version | Record DOI | Tables used (table DOI) |
|---|---|---|---|---|
| `ins1127262_phenix/` | PHENIX, PRC 87, 034911 (2013), arXiv:1208.2254 (`PHENIX:2012jha`) | ins1127262, v2 | 10.17182/hepdata.96561.v2 | Figure 11, `fig11.yaml`: pi0 R_AA per centrality (10.17182/hepdata.96561.v2/t3) |
| `ins1496050_cms/` | CMS, JHEP 04 (2017) 039, arXiv:1611.01664 (`CMS:2016xef`) | ins1496050, v2 | 10.17182/hepdata.77101.v2 | Table 14, `data14.yaml`: h+- R_AA 0-10 % (.../t14); Table 7, `data7.yaml`: p+p per-event yield, used as the weight (.../t7) |
| `ins2075431_atlas/` | ATLAS, PRC 107, 054908 (2023), arXiv:2205.00682 (`ATLAS:2022zbu`) | ins2075431, v1 | 10.17182/hepdata.145875.v1 | "pp self norm", `pp_self_norm.yaml` (.../t7); "PbPb self norm cent0", `pbpb_self_norm_cent0.yaml` (.../t8); column 158-178 GeV |

## What is computed (`../make_hepdata_points.py`)
- PHENIX: points at the bin centers; bar = "pT Uncorr", box = "pT Corr"; "Global" (about 12 %) not drawn. 10-30 % =
  Ncoll-weighted mean of the 10-20 % and 20-30 % columns (Ncoll 602.6, 373.8 from the same paper).
- PHENIX 0-10 %, 7-14 GeV (x position of Fig. 5; that figure is made elsewhere): inverse-stat-variance mean 0.2007, total
  (stat, corr, global in quadrature) 0.0359. Simple mean 0.2123.
- CMS: R_AA over 14.4-28.8 GeV, three bins weighted by the p+p yield x bin width: 0.2848 +0.0298 -0.0305 (stat, sys, T_AA,
  lumi). Simple mean 0.3134.
- ATLAS: <x_J> at the bin centers, 0.316 < x_J < 1, tables taken as densities: p+p 0.7642, Pb+Pb 0.6778, Delta -0.0864.
  Box: stat (+) "tilt" of each system (bins above the mean up by their systematic, below down, renormalized) = +0.0219 -0.0207.
  Moving all bins together instead changes <x_J> by at most 0.003 per system (normalization cancels).
