#!/usr/bin/env python3
# make_ovl_configs_v1.py (2026-12-29): writes the pair of variation configs <name>UP / <name>DN of configs/unfolding_ncorr_v1/ from the
# GROUP lines of an overlay_closure_ana_v3.C table (closure of the combinatoric subtraction on PYTHIA embedded into minimum-bias data):
# subtracted yield x (1 +- delta), delta = max(|1 - S/MM|, statistical error) with S/MM of shape (a) (own trend), per class, leading
# range (W0 = 25-30 GeV, W1 = 30-43.2 GeV, W2 = above: the W1 values) and group of sub-leading bins (bins 1-3 = 8.4-14.5 GeV: the
# value of the 10.1-14.5 GeV group, also used for 8.4-10.1 GeV; bins 4-11: the value of the >= 14.5 GeV group; bin 0: none).
# Bookkeeping only (no analysis): reads a text table, writes two TEnv config files. Refuses to overwrite.
#   make_ovl_configs_v1.py <overlay_closure.txt> <name, e.g. OVLMIX> [base config, default configs/unfolding_final_v2/binning_AA.config]
import os, re, sys
table, name = sys.argv[1], sys.argv[2]
repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
base = sys.argv[3] if len(sys.argv) > 3 else os.path.join(repo, "configs/unfolding_final_v2/binning_AA.config")
pat = re.compile(r"GROUP c(\d) leading (\S+) GeV, pT2 (.+?) GeV: S/MM \(a\) ([\d.]+), .* \+- ([\d.]+)")
d = {}
for line in open(table):
    m = pat.match(line)
    if not m: continue
    c, w, g = int(m.group(1)), (0 if m.group(2) == "25-30" else 1), (0 if m.group(3).startswith("10.1") else 1)
    d[(c, w, g)] = max(abs(1.0 - float(m.group(4))), float(m.group(5)))
if len(d) != 16: sys.exit("ERROR: expected 16 GROUP lines in %s, found %d" % (table, len(d)))
text = open(base).read()
for suffix, sign in (("UP", 1), ("DN", -1)):
    out = os.path.join(repo, "configs/unfolding_ncorr_v1", name + suffix)
    if os.path.exists(out): sys.exit("ERROR: %s exists" % out)
    s = ("# Variation %s%s (made by macros/analysis/crosschecks/make_ovl_configs_v1.py; do not edit): %s plus the closure of the\n"
         "# combinatoric subtraction on PYTHIA jets embedded into minimum-bias Au+Au data as a variation of the subtracted yield, x (1 %s delta),\n"
         "# delta = max(|1 - S/MM|, statistical error), table %s\n") % (name, suffix, os.path.relpath(base, repo), "+" if sign > 0 else "-", table)
    s += text + "\n# closure on embedded data as a variation of the subtracted yield\nCOMB_NC_SIGN: %d\n" % sign
    for c in range(4):
        for w in range(3):
            g1, g2 = d[(c, min(w, 1), 0)], d[(c, min(w, 1), 1)]
            s += "COMB_NC_C%d_W%d: " % (c, w) + ":".join("%.4f" % v for v in [0.0] + [g1] * 3 + [g2] * 8) + "\n"
    os.makedirs(out); open(os.path.join(out, "binning_AA.config"), "w").write(s)
    print("Wrote", out)
