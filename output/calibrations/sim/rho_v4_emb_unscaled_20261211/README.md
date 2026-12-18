# Embedding rho payloads v4, UNSCALED HIJING (x 1.00 / 1.00 / 1.00), 2026-12-11
Read by `condor/sim/embed_reco_v5.sh` (campaign `embed_v002_unscaled`) through `EMBED_CALIB`, with `EMBED_HIJ_SCALE="1.00, 1.00, 1.00"` and `EMCAL_MASK=54424`.
Scaled companion: `../rho_v4_emb_scaled_20261211` (campaign `embed_v002`).

**The file names say "scaled", the content is the UNSCALED payload.** The wrapper reads the fixed names
`rho_ue_payload_emb_scaled{,_mask54424}_v4.root` from `EMBED_CALIB`; the wrapper is not edited while jobs read it, so the names are kept.

| File | Content |
|---|---|
| `rho_ue_payload_emb_scaled_v4.root` | copy of the UNSCALED v4 embedding UE payload, `/sphenix/user/tmengel/jstgtf03/calibrations/rho_ue_cdb_v4/JET_RHO_UE_CALIB_EMB/jet_rho_ue_calib_emb_hijing31_unscaled_v4_000030_000031.root` |
| `rho_ue_payload_emb_scaled_mask54424_v4.root` | the first with the EMCal dead mask of run 54424: `macros/calibrations/rho_ue_calib_sim/make_masked_payload.C(unscaled, ../rho_v4_emb_scaled_20261211/rho_ue_payload_emb_scaled_v4.root, ../rho_v4_emb_scaled_20261211/rho_ue_payload_emb_scaled_mask54424_v4.root, out)`; valid since mask and EMCal scale (1.00) are the same; ratio per eta bin alpha / w 0.967-1.021, beta 0.962-1.015 |
| `knee.txt`, `smap_payload_emb_unscaled_v4.root`, `emcal_mask_54424.root` | copies, identical to `../rho_v4_emb_scaled_20261211` |

Test (lead 21, 2026-12-11): one DST of Jet5_v000, 100 of 100 events, mask applied; sum E_T scaled / unscaled on the same 96 events EMCal 1.000, IHCal 1.277, OHCal 1.302.
