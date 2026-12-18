# configs/closure_half

`binning_AA_ctl.config`: the configuration with which the A2wv16 closure halves (note figures `legfix_v2/closure_half_cent*`) were filled,
copied unchanged from the desk (`desks/work-sphnxuser03/condor_kappasim/binning_AA_ctl.config`, 2026-12-15). It is an older copy of the
unfolding configuration (flow trends of 2026-12-01 / 12-02, constrained-fit keys) with `reco_leading_bin_buffer: 4` so that the fill keeps
the control rows (reco leading 17.4-25 GeV). It is NOT the nominal configuration (`configs/unfolding_aajes_is/binning_AA.config`); it only
reproduces the halves. Used by `condor/sim/kappasim_A2wv16.sh` (`CC_CONFIG` overrides).
