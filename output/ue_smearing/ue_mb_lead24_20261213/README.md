# ue_mb_lead24_20261213: UE term from min-bias samples only (lead 24, CEO order of 12-13, steps 1-3)

Tanner, 12-13: the random-cone widths of the UE term come only from min-bias samples, MB HIJING vs MB data, never from embedded
(jet-sample) cones. These tables replace the 12-12 sum-E_T tables (`../ue_sumet_lead24_20261212`) and the v4 class term
(`../ueterm_v4_calo004_20261211`), which used embedded cones with a truth-jet veto. Deck: `slides/ue_mb_lead24_20261213/`.
Large files: `N = /sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004`, below `$N/ue_mb_lead24_20261213/`.

## Samples (the same for every term of one mode)

| role | sample | files | events | cones |
|---|---|---|---|---|
| data | data_v002 MB, calo004 trees, every 45th tree (`chain45`) | 213 | 12,128,203 | one R = 0.3 rho_nf cone per event |
| sim, unscaled | MDC2 MB HIJING (`mdc2_mb_tree_v1_unscaled`, segments 0-99), towers unscaled | 100 | 270,708 | one per event |
| sim, scaled | the same 100 segments (`mdc2_mb_tree_v1_scaled`), central-tower scales 0.99 / 1.29 / 1.34 as mdc2_v003 | 100 | 270,708 | one per event |

- Cones: `rc_cones_v6.C` on both sides. Data: `$N/ue_sumet_lead24_20261212/cones/cevents_data.root` (the 12-12 file, unchanged).
  Unscaled sim: `$N/ue_sumet_lead24_20261212/cones/cevents_mb_unscaled.root` (12-12, unchanged). Scaled sim:
  `$N/ue_mb_lead24_20261213/cones/cevents_mb_scaled.root`.
- **No veto on either side.** The MB trees have no `truth_jet_pT` branch, so rc_cones_v6 keeps every cone ("dropped near truth jets 0"
  in its log), the same as for data. Selection on both sides: is_minbias, |z_vtx| < 60 cm (data: no untimed MBD tube).
- No embed_v002, mdc2_v003 jet samples or other jet-triggered simulation enter any table here.

## Terms (`ue_mb_terms_v1.C`, R = 0.3 rho_nf cones, d = w_data² − w_sim², s = sign(d)·√|d|)

| file | term | classes / x |
|---|---|---|
| `ue_mb_mb_<mode>_class.txt` | (i) class term | each sample in its own centrality; 4 analysis classes, then 10 % classes |
| `ue_mb_mb_<mode>_uesumet_core.txt`, `_plain.txt` | (ii) sum-E_T term, uesumet format (knots every 25 GeV) | x = event reco sum E_T; unscaled sim: x = E'_T = 0.99 et_cemc + 1.29 et_ihcal + 1.34 et_ohcal; scaled sim and data: the sum E_T itself. d(x) = pol2 fit of the merged bins (≥ 4000 cones per bin) |
| `ue_mb_mb_<mode>_ppg22.txt` | (iii) PPG22 class term | sim events weighted with w_c(x) = n_data,c / n_sim in 10 GeV bins of x; no class cut on the sim |
| `ue_mb_mb_<mode>_weight.txt` | weight function for lead 25 | w(x) = (n_data/N_data)/(n_sim/N_sim) for 0-90 %, and the per-class w_c, 10 GeV bins of x |
| `ue_mb_mb_<mode>.txt` | full log of the run | widths of data and sim, cone counts, fit parameters |

Width: "core" = iterated ±3σ RMS / 0.9866; "plain" = RMS. The tables give both; the core width is the nominal one.

### Applied (clamped) terms (Tanner 12-13: "Put negative UE terms to 0")

`macros/preprocessing/ue_smearing/make_ue_applied_v1.sh` writes, from the signed tables above:
- `ue_mb_mb_<mode>_{class,ppg22,uesumet_core,uesumet_plain}_applied.txt`: d -> max(0, d), s = sqrt(d), errors unchanged; a zeroed flag per row
  (per class; pointwise in sum E_T). These are the tables handed to the response.
- `ueterm_A1_<mode>/` (class term) and `ueterm_A2_<mode>/` (PPG22 class term): `ueterm_{emb,mdc2}_nom.txt` in the format of `cand_match_v4.sh`
  (applied by `sim_match_calib_v3.C`; classes 0-10, 10-30, 30-50, 50-90, core width; identical for both chains).

| mode | A1 class term s [GeV] | A2 PPG22 term s [GeV] | sum-E_T core: points zeroed |
|---|---|---|---|
| unscaled | 1.306, 1.332, 0.788, 0 | 0.844, 0.780, 0.281, 0 | 9 of 81 (sum E_T <= 200 GeV) |
| scaled | 0, 0.923, 0.558, 0 | 0, 0, 0, 0 (= flat only) | 81 of 81 (= flat only) |

The signed values stay in the tables and plots (`d_class`, `d_sumet` mark d < 0 in grey). No systematic is taken from the negative part.

## Truth → reco sum E_T map (`ue_truth_reco_map_v3.C`)

`map_mb_<mode>_vtx_v3.txt` (nominal) and `map_mb_<mode>_eta_v3.txt` (ROOT files `$N/ue_mb_lead24_20261213/map/map_mb_<mode>_{vtx,eta}_v3.root`).
The `map_mb_<mode>_{vtx,eta}.txt` files without `_v3` (`ue_truth_reco_map_v2.C`) are WRONG: v2 joined on evtseq alone, but evtseq
restarts every 50 segments (evtseq = 200 (segment mod 50) + i + 1), so most reco events got the truth of an event in segments 0-49
(mu = 319 + 0.011 t). v3 joins on (segment, evtseq); the segment of a reco event is the one among the 15 DSTs of its job
(lines of `lists/sim/mdc2_ue_central/mb_central_calocluster.list`, which skips segments) whose segment mod 50 matches evtseq. All 270,708
selected events join, no duplicate keys.
- truth: HIJING truth sum E_T of the same MB events, `hijing_truth_sumet_v2.C` (condor `mdc2_mb_truth_v2`, cluster 1027842, tree H):
  HIJING GenEvent with the lowest embedding id, status 1, no neutrinos (muons kept), E_T = E / cosh(eta_p). Two acceptances:
  - `_vtx` (nominal; Tanner 12-13: "the sum eT of the particles in the towers. not the whole event"): `et_truth_vtx[1]`. A particle counts
    if its straight line from the production point (collision vertex + displacement) crosses the IHCal radius 127.503 cm inside
    |z| < 170.299 cm, i.e. the eta range of the towers seen from the event vertex, as the reco `calc_sumeT` (all 24 × 64 towers of
    each layer, eta corrected for the vertex). `et_truth_vtx[0]`, `[2]` are the same for the CEMC (93.5 / 130.23 cm) and the OHCal
    (225.87 / 301.683 cm) radii.
  - `_eta` (v1): `et_truth`, |eta_p| < 1.1 from the origin, ignoring the vertex.
  Never the whole event. The v1 truth (`mdc2_mb_truth_v1`, |eta_p| < 1.1 only) is kept for comparison; `plot_truth_def_compare_v1.C`
  compares the two definitions (ratio vtx / eta: mean 0.998, RMS 0.018 for truth > 20 GeV; 0.95 at |z| = 50 cm).
- reco: x as above (E'_T for unscaled, sum E_T for scaled).
- `# MU p0 p1 p2`: mean reco sum E_T, mu(t) = p0 + p1 t + p2 t² (pol2 fit of the Gaussian means in truth slices).
- `# SIGMA2 q0 q1 q2`: Gaussian width² of x − mu(t), sigma²(t) = q0 + q1 t + q2 t².
- slice table: `t_lo t_hi <t> n_ev mean_reco rms_reco mu err sigma err scale sigma/mu rms_resid` (≥ 2000 events per slice).
  PPG22 form: reco = mu(t) + Gaussian(sigma(t)).

## Status

- unscaled: terms done (12-12 cones). Map v3 done 12-13: mu(t) = -0.538 + 0.9131 t - 9.83e-6 t², sigma²(t) = 29.28 + 0.3124 t + 2.76e-5 t² [GeV²]; closure holds in every simulated centrality class.
- scaled: trees (cluster 1027836, 100 files, peak RSS 705 MB), cones and terms done 12-13 (270,708 events, the same events as unscaled). Map v3 done; equal to unscaled to 0.01 % (E'_T on unscaled towers = plain sum on scaled towers).
- truth v2: cluster 1027842, 10 jobs, 300,000 events, peak RSS 245 MB (request 768 MB).
- Unscaled vs scaled: in the unscaled mode the cones are built from unscaled towers (the scales enter only x), so the sim cone is narrower and d > 0; with the towers scaled the sim cone is as wide as data in 0-10 % and wider than data in every class after sum-E_T matching (iii), d < 0. Plot fix 12-13: plot_ue_mb_lead24_v1.C showed unscaled histograms in the scaled panels (TH1::Clone shadowing), fixed with TH1::AddDirectory( kFALSE ); the tables were never affected.
