#!/usr/bin/env python3
# make_variation_configs.py: writes the unfolding configs of the variations that scale the subtracted yield per sub-leading bin
# (COMB_NC_* keys of <dijetana/read_binning.h>: yield x (1 + sign x delta) per class, leading range W0 = 25-30, W1 = 30-43.2,
# W2 = above 43.2 GeV, and value per sub-leading bin 0-11). Bookkeeping only: reads a text table, writes TEnv config files.
#
#   closure <overlay_closure.txt> <name> [--base B] [--outdir D]
#       Non-closure of the combinatoric subtraction on PYTHIA jets embedded into minimum-bias Au+Au data, from the GROUP lines of
#       overlay_closure_ana_v3.C: delta = max(|1 - S/MM|, statistical error) with S/MM of shape (a) (own trend), per class, leading
#       range (W2 takes the W1 value) and group of sub-leading bins (bins 1-3 = 8.4-14.5 GeV take the 10.1-14.5 GeV group; bins
#       4-11 the >= 14.5 GeV group; bin 0 none). Writes <outdir>/<name>UP and <name>DN (sign +1 / -1).
#   efficiency <subleading_efficiency.txt> [--base B] [--outdir D]
#       Sub-leading jet efficiency from PYTHIA embedded into minimum-bias data (overlay_eff_ana_v2.C), block "leading 25-43.2 GeV"
#       of each class: kappa = true / Poisson efficiency (column k_data for EFFK, k_own with the background of the embedded
#       sample itself for EFFKOWN); delta = 1 - 1 / kappa where kappa > 1, else 0, for the 7 sub-leading bins 8.4-30 GeV (bins
#       1-7), the same for all leading ranges; sign -1 (yield x 1 / kappa).
#
# --base: the nominal config (default configs/unfolding_final_v2/binning_AA.config); --outdir: where the config directories are
# written (default configs/unfolding_ncorr_v1). Each config is a comment header, the base config, and the keys. Refuses to overwrite.
import argparse, os, re, sys

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
ap = argparse.ArgumentParser()
ap.add_argument("mode", choices=["closure", "efficiency"])
ap.add_argument("table")
ap.add_argument("name", nargs="?", default="")
ap.add_argument("--base", default=os.path.join(repo, "configs/unfolding_final_v2/binning_AA.config"))
ap.add_argument("--outdir", default=os.path.join(repo, "configs/unfolding_ncorr_v1"))
a = ap.parse_args()
base_rel = os.path.relpath(os.path.abspath(a.base), repo)
table_rel = os.path.relpath(os.path.abspath(a.table), repo)
text = open(a.base).read()


def write(name, header, keys):
    out = os.path.join(a.outdir, name)
    if os.path.exists(out):
        sys.exit("ERROR: %s exists" % out)
    os.makedirs(out)
    open(os.path.join(out, "binning_AA.config"), "w").write(header + text + keys)
    print("Wrote", out)


def keyline(c, w, vals):
    return "COMB_NC_C%d_W%d: " % (c, w) + ":".join("%.4f" % v for v in vals) + "\n"


if a.mode == "closure":
    if not a.name:
        sys.exit("ERROR: closure needs a name")
    pat = re.compile(r"GROUP c(\d) leading (\S+) GeV, pT2 (.+?) GeV: S/MM \(a\) ([\d.]+), .* \+- ([\d.]+)")
    d = {}
    for line in open(a.table):
        m = pat.match(line)
        if not m:
            continue
        c, w, g = int(m.group(1)), (0 if m.group(2) == "25-30" else 1), (0 if m.group(3).startswith("10.1") else 1)
        d[(c, w, g)] = max(abs(1.0 - float(m.group(4))), float(m.group(5)))
    if len(d) != 16:
        sys.exit("ERROR: expected 16 GROUP lines in %s, found %d" % (a.table, len(d)))
    for suffix, sign in (("UP", 1), ("DN", -1)):
        h = ("# Variation %s%s (made by macros/analysis/systematics/make_variation_configs.py; do not edit): %s plus the closure of the\n"
             "# combinatoric subtraction on PYTHIA jets embedded into minimum-bias Au+Au data as a variation of the subtracted yield, x (1 %s delta),\n"
             "# delta = max(|1 - S/MM|, statistical error), table %s\n") % (a.name, suffix, base_rel, "+" if sign > 0 else "-", table_rel)
        k = "\n# closure on embedded data as a variation of the subtracted yield\nCOMB_NC_SIGN: %d\n" % sign
        for c in range(4):
            for w in range(3):
                g1, g2 = d[(c, min(w, 1), 0)], d[(c, min(w, 1), 1)]
                k += keyline(c, w, [0.0] + [g1] * 3 + [g2] * 8)
        write(a.name + suffix, h, k)
else:
    # class blocks "# class <lo>-<hi> %  leading 25-43.2 GeV", then a column header, then 7 rows
    rows, cls, take = {}, -1, False
    cmap = {"0-10": 0, "10-30": 1, "30-50": 2, "50-90": 3}
    for line in open(a.table):
        m = re.match(r"# class (\S+) %\s+leading (\S+) GeV", line)
        if m:
            cls, take = cmap.get(m.group(1), -1), (m.group(2) == "25-43.2")
            if take:
                rows[cls] = []
            continue
        if not take or cls < 0 or line.startswith("pT2") or not line.strip():
            continue
        f = line.split()
        if len(f) < 10 or "-" not in f[0]:
            take = False
            continue
        # columns: pT2, Neff, effT, e_data, e_dpct, e_own, e_MB, k_data, k_own, k_MB, ...
        rows[cls].append((float(f[7].split("+-")[0]), float(f[8].split("+-")[0])))
    if sorted(rows) != [0, 1, 2, 3] or any(len(rows[c]) != 7 for c in rows):
        sys.exit("ERROR: expected 7 rows of the leading 25-43.2 GeV block for each of the 4 classes in %s" % a.table)
    for name, col, what in (("EFFK", 0, "k_data"), ("EFFKOWN", 1, "k_own, background of the embedded sample itself")):
        h = ("# Variation %s (made by macros/analysis/systematics/make_variation_configs.py; do not edit): %s with the ratio kappa of the\n"
             "# true sub-leading efficiency measured with PYTHIA dijets embedded into minimum-bias Au+Au data to the Poisson efficiency of the analysis\n"
             "# (%s) taken out of the corrected yield: yield x 1 / kappa per sub-leading bin, the same for all leading bins, where kappa > 1;\n"
             "# table %s\n") % (name, base_rel, what, table_rel)
        k = "\n# kappa of the sub-leading efficiency from embedded data taken out of the subtracted yield (factor 1 - delta = 1 / kappa)\nCOMB_NC_SIGN: -1\n"
        for c in range(4):
            vals = [0.0] + [(1.0 - 1.0 / r[col]) if r[col] > 1.0 else 0.0 for r in rows[c]] + [0.0] * 4
            for w in range(3):
                k += keyline(c, w, vals)
        write(name, h, k)
