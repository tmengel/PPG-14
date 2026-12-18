# t0_fallback: main-bunch t0 of the runs without bunch classes in the centrality payload

`t0_fallback.txt` (columns run, t0 [ns], t0_rms [ns], source) holds the main-bunch t0 centre of the 15 runs of the nominal
127 whose calo004 `CentralityScale` payload has no bunch classes: 54423, 54485, 54487, 54488, 54591, 54932 (six of the
118 runs) and the nine late runs 54677, 54684, 54689, 54693, 54697, 54754, 54768, 54794, 54798.

- **Read by** `RhoUECalibEventVeto::set_t0_fallback_table` in `macros/fun4all/data/Fun4All_DijetTree_Data.C` (path:
  `DATA_T0_FALLBACK` in `configs/paths/data.env`). For these runs the event's bunch class is set from
  t0' = t0(MbdOut) - t0(run): main |t0'| < 2.5 ns, satellites up to 7.5 ns; events outside are rejected. In the other 112
  runs the class comes from the MinimumBiasClassifier (payload with `Dt0offset`, `_m5`, `_p5`). A run that is not in this
  table and has an event without a classifier class stops the job.
- **Values**: copied unchanged from the columns `t0`, `t0_rms` of
  `../rho_v4_cand6_20261211/knee_v6.txt` (`RhoUECalibPayload::FitMbdKnees`). That table stays as the record; the data
  macro no longer reads it. The MBD charge knee of a run is read from the knee payloads of the rho calibration
  (`DATA_KNEE_PAYLOAD_DIR`).
- **How the set of runs was established (2026-12-16)**: for each of the 127 runs of `lists/data/runs_nominal_127.txt` the
  payload returned by `CDBInterface::getUrl( "CentralityScale" )` with the global tag calo004 was opened and its leaves
  listed. 112 payloads (file name `cdb_centrality_scale_calo001_<run>.root`, tree `Multiple` with 8 leaves) contain a
  `t0offset` leaf and `_m5` / `_p5` leaves; 15 payloads (file name `cdb_centrality_scale_<run>.root`, 2 leaves) contain
  none of them. The six agree with `provenance/data_v002_calo004_20261211/README.md` of the repository root. A change of
  the calo004 payloads would change this set: repeat the scan before a new production.
- `MANIFEST.md5`: checksum of the table.
