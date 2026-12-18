# efficiency: sub-leading jet efficiency of the nominal data set

Copies (2026-12-16) of the efficiency files of the nominal data set (127 runs, `candidate_v002_127cnn`), so that the
correction is a calibration file read through a config key like the others.

| File | What |
|---|---|
| `probability_hists_AA_r03_rhonf_emf_div_notube.root` | **nominal**: main + +-5 ns bunches, events without an untimed MBD tube. Read by the unfolding (`SUBLEADING_EFF_FILE` in `configs/analysis.config`; exported as `UNFOLD_EFF_FILE`) |
| `probability_hists_AA_r03_rhonf_emf_div_main_notube.root` | main bunch only: used by the main-bunch cross check of `condor/analysis/unfold.sh` |
| `subleading_eff_rhonf_emf_div.txt` | event counts and the efficiencies of the first bins, as printed by the producer |
| `MANIFEST.md5` | checksums; the files are byte-identical to `$DATA_MERGED/efficiency/` on tg01 |

- **Producer**: `macros/preprocessing/efficiency/subleading_eff.C`, run by `condor/data/merge.sh` (last step of the
  data pass) on the merged ntuple `$DATA_MERGED/dijetnt_rhonf_emf_div.root` of `macros/preprocessing/efficiency/dijet_ntuple.C`.
- **Inputs**: data only (calibrated jets of the 127 runs; in-situ factor as in the stored result: pT / 0.935, constant).
  No simulation and no response enter: the efficiency is the Poisson probability that no other jet of the event hides a
  sub-leading jet of that pT (header of `subleading_eff.C`).
- **Content**: `h_pt2_correction_<1 % bin>` and per class `h_pt2_bin_correction_<c>`, `h_pt2_bin_log_correction_<c>`,
  `h_jet_spectra_meas_<c>`; the unfolding divides the subtracted data by the efficiency per p_T,2 bin.
- A new data pass (new in-situ source, new run list) makes a new efficiency file in its own `$DATA_MERGED/efficiency/`;
  it becomes the nominal by copying it here under a new name and changing the key. Do not overwrite these files.
