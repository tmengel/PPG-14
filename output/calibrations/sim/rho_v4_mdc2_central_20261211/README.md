# Rho UE payload v4 for the MDC2 jet samples on the central towers (2026-12-11)

Payload directory of `condor/sim/mdc2_reco_v5_v4rho_campaign.job` (mdc2_v003). Made 2026-12-11 18:15 by
`condor/sim/mdc2_ue_v4_payload.sh` (md5 in `MANIFEST.md5`).

- `rho_ue_payload.root`: step ue2 of cluster 1024910 (sphnxuser05), 300 of 300 jobs, 0 failed, 2,997,600 events read, merged with
  `macros/calibrations/mdc2_ue_central/merge.sh` from `/sphenix/tg/tg01/jets/tmengel/ppg14/remake_20261211_calo004/mdc2_ue_central_v002/`.
  HIJING scales on the whole towers EMCal / IHCal / OHCal 0.99 / 1.29 / 1.34 (job log: "scales 0.99 1.29 1.34"). Library ana.589 +
  rho candidate 6. 20,664 of 24,960 (ieta, z, Q') bins fitted per layer, 4,296 filled from neighbours.
- `knee.txt`: copy of `../rho_cand4_mdc2_central_20261209/knee.txt` (MBD only, independent of the scales).
- `smap_payload.root`: copy of `remake_20261206/mdc2_ue_central_v001/smap_payload.root` (tower shape ratios, independent of the scales).

Check against `../rho_cand4_mdc2_central_20261209` (scales 0.99 / 1.24 / 1.31), `compare_payloads.C`, new / old:

| table | CEMC sum ratio (bin mean) | HCALIN | HCALOUT |
|---|---|---|---|
| alpha | 1.000 (1.000) | 0.999 (0.97) | 1.006 (1.02) |
| beta | 1.0016 (1.003) | 1.042 (1.04) | 1.024 (1.01) |
| w | 1.000 (1.000) | 0.772 (1.004) | 1.569 (1.0005) |

Expected beta ratios = scale ratios 1.00 / 1.040 / 1.023: matched. alpha and the bin-mean w are 1. The HCal w sum ratios (0.77, 1.57) are
dominated by a few bins with small or negative fitted values (bin ratios from -0.18 to 2.0 in IHCal, -2.0 to 7.6 in OHCal); not
investigated further.

w bins with new / old outside 0.5-2: CEMC 0; HCALIN 120 (all in Q' bin 0); HCALOUT 192 (24 in Q' bin 0, 168 in Q' bin 1), of 24,960 per
layer: only the two lowest Q' bins (most peripheral, rho near 0, w = sy / sx with sx near 0; some old values negative). Used for mdc2_v003
(cluster 1026868, sphnxuser05, submitted 18:17 on the CEO's go).
