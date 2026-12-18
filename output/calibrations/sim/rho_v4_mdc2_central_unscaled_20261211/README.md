# Rho UE payload v4, MDC2 central towers, UNSCALED HIJING (2026-12-11)

This is the payload directory for `mdc2_v003_unscaled`: MDC2 reconstruction with `MDC2_HIJ_SCALE="1, 1, 1"`, and the MB HIJING
pass `condor/sim/mdc2_mb_tree_v1.job`. Lead 21 made it on 12-11 at about 22:40; the md5 sums are in `MANIFEST.md5`.

- `rho_ue_payload.root` is the ue2 step of cluster 788505 (sphnxuser02, submitted as a replacement of 1026759).
  - 600 of 600 jobs, 0 failed, 2,997,600 events read.
  - The job log says "scales 1.00 1.00 1.00".
  - It was merged with `NEXPECT=600 macros/calibrations/mdc2_ue_central/merge.sh ue2 N/mdc2_ue_central_v003_unscaled`.
  - Per layer, 20,664 of 24,960 bins were fitted and 4,296 were filled from neighbours.
  - Library ana.589 + rho candidate 6, CDB tag MDC2.
- `knee.txt` is a copy of `../rho_cand4_mdc2_central_20261209/knee.txt`.
- `smap_payload.root` is a copy of `remake_20261206/mdc2_ue_central_v001/smap_payload.root`. Neither file depends on the scales.

## Check against the scaled payload `../rho_v4_mdc2_central_20261211` (whole-tower scales 0.99 / 1.29 / 1.34)

`compare_payloads.C`, unscaled / scaled, ratio of the sums (bin mean in brackets):

| table | CEMC | HCALIN | HCALOUT |
|---|---|---|---|
| alpha | 1.002 (0.97) | 0.996 (1.03) | 0.995 (1.00) |
| beta | 0.994 | 0.761 (0.77) | 0.732 (0.71) |
| w | 1.011 (0.997) | 0.692 (1.016) | 0.328 (1.003) |

- **beta** is expected to scale as 1/scale: 1.010 / 0.775 / 0.746. The ratios found are 1-2 % below that, as found in
  `N/check_beta_scaling_20261211/`. That is why the payload was remade from jobs and not obtained by rescaling.
- **alpha** and the bin-mean **w** are about 1.
- The HCal **w** sum ratios are dominated by a few low-Q' bins with sx near 0, as in the scaled payload.

No configuration uses this payload (HOLD of 12-11). It is input only to the unscaled simulation passes.
