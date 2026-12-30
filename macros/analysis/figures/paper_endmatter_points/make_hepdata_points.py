#!/usr/bin/env python3
# make_hepdata_points.py
# Purpose: replace the external-data points that were read off J. Nagle's figures (PHENIX pi0 R_AA, CMS h+- R_AA, ATLAS
#   dijet x_J) by values computed from the HEPData tables in hepdata/ (README there: records, tables, DOIs, download date).
#   The model curves stay as read off his figures. Writes new files next to the read-off ones; those are kept as records.
# Inputs:  hepdata/<record>/*.yaml, hybrid_raa.txt, xscape_eloss_modules.txt, lhc_dxj_raa.txt (read-off versions)
# Outputs: hybrid_raa_hepdata.txt, xscape_eloss_modules_hepdata.txt, lhc_dxj_raa_hepdata.txt
# Choices (also printed into the headers of the outputs):
#   PHENIX: point at the bin center; stat bar = "pT Uncorr"; box = "pT Corr"; "Global" (12 %) not drawn. 10-30 % is the
#     Ncoll-weighted mean of the 10-20 % and 20-30 % tables (Ncoll 602.6 and 373.8 of PRC 87 034911), which reproduces his points.
#   CMS: R_AA over 14.4-28.8 GeV = mean of the three bins weighted by the p+p yield (Table 7) times bin width, i.e. the
#     ratio of the summed yields; errors propagated with the same weights (sys, T_AA, lumi linear; stat in quadrature).
#   ATLAS: <x_J> from the self-normalized tables at the bin centers, 0.316 < x_J < 1, 158 < pT1 < 178 GeV, R = 0.4; the tables
#     are densities in x_J (bin content x width). Systematic = tilt: bins above <x_J> moved up by their systematic and bins below
#     moved down (and the reverse), renormalized; p+p and Pb+Pb tilts and the stat added in quadrature, the sides taken so that
#     Pb+Pb up / p+p down gives the upper edge of Delta<x_J>. The coherent shift (all bins up together) is printed as well.
# Run (from this directory): python3 -I make_hepdata_points.py
import math
import os
import sys

import yaml

here = os.path.dirname(os.path.abspath(__file__))
hd = os.path.join(here, 'hepdata')


def load_yaml(rel):
    with open(os.path.join(hd, rel)) as f:
        return yaml.safe_load(f)


def read_sections(path):
    head, order, sec = [], [], {}
    cur = None
    with open(path) as f:
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('@ '):
                cur = line[2:]
                order.append(cur)
                sec[cur] = []
            elif cur is None:
                head.append(line)
            else:
                sec[cur].append(line)
    return head, order, sec


def write_sections(path, head, order, sec):
    with open(path, 'w') as f:
        for line in head:
            f.write(line + '\n')
        for s in order:
            f.write('@ ' + s + '\n')
            for line in sec[s]:
                f.write(line + '\n')
    print('Wrote', path)


# ---- PHENIX pi0 R_AA (ins1127262, Figure 11)
ph = load_yaml('ins1127262_phenix/fig11.yaml')
ph_x = ph['independent_variables'][0]['values']


def phenix_rows(cent):
    for dv in ph['dependent_variables']:
        if dv['qualifiers'][0]['value'].startswith('$' + cent + '\\%'):
            out = []
            for x, v in zip(ph_x, dv['values']):
                e = {er['label']: er['symerror'] for er in v['errors']}
                out.append((x['low'], x['high'], v['value'], e['$p_{T}$ Uncorr'], e['$p_{T}$ Corr'], e['Global']))
            return out
    sys.exit('make_hepdata_points - PHENIX class %s not found' % cent)


ncoll = {'10-20': 602.6, '20-30': 373.8}
phx = {'0-10': phenix_rows('0-10')}
r1, r2 = phenix_rows('10-20'), phenix_rows('20-30')
w1, w2 = ncoll['10-20'], ncoll['20-30']
W = w1 + w2
phx['10-30'] = [(a[0], a[1], (w1 * a[2] + w2 * b[2]) / W, math.hypot(w1 * a[3], w2 * b[3]) / W,
                 (w1 * a[4] + w2 * b[4]) / W, (w1 * a[5] + w2 * b[5]) / W) for a, b in zip(r1, r2)]
k_marker = 0.0125   # marker half-height in R_AA (as in the read-off files)


def phenix_block(cent, ptmax):
    lines = ['# pt raa stat_low stat_high sys_low sys_high stat_hidden_flag (HEPData; flag = stat below the marker half-height)']
    for lo, hi, y, st, co, gl in phx[cent]:
        if hi > ptmax + 1e-6:
            continue
        lines.append('%.4f %.4f %.4f %.4f %.4f %.4f %d' % (0.5 * (lo + hi), y, st, st, co, co, 1 if st < k_marker else 0))
    return lines


def phenix_ptmax(sec_lines):
    pts = [float(l.split()[0]) for l in sec_lines if l and not l.startswith('#')]
    return max(pts) + 1.0


hepdata_note = ['# HEPData replacement (make_hepdata_points.py, hepdata/README.md): external data points are from HEPData,',
                '#   the model curves are as read off his figure (lines above).']

for name in ('hybrid_raa', 'xscape_eloss_modules'):
    head, order, sec = read_sections(os.path.join(here, name + '.txt'))
    for s in order:
        if s.startswith('phenix_pi0_'):
            cent = s[len('phenix_pi0_'):]
            sec[s] = phenix_block(cent, phenix_ptmax(sec[s]))
    head = [h.replace('PHENIX pi0 R_AA as drawn in his figure', 'PHENIX pi0 R_AA from HEPData ins1127262 Fig. 11')
            for h in head] + hepdata_note + [
        '# PHENIX: point at bin center, bar = "pT Uncorr", box = "pT Corr", "Global" (about 12 %) not drawn;',
        '#   10-30 % = Ncoll-weighted mean of 10-20 % (602.6) and 20-30 % (373.8).']
    write_sections(os.path.join(here, name + '_hepdata.txt'), head, order, sec)

# PHENIX 0-10 % average over 7-14 GeV (x position of Fig. 5 of the Letter; that figure is not made here)
sel = [t for t in phx['0-10'] if t[0] >= 7 - 1e-6 and t[1] <= 14 + 1e-6]
iw = [1 / t[3] ** 2 for t in sel]
S = sum(iw)
av = sum(w * t[2] for w, t in zip(iw, sel)) / S
av_st = 1 / math.sqrt(S)
av_co = sum(w * t[4] for w, t in zip(iw, sel)) / S
av_gl = sum(w * t[5] for w, t in zip(iw, sel)) / S
simple = sum(t[2] for t in sel) / len(sel)
print('PHENIX 0-10 %% 7-14 GeV: inverse-stat-variance mean %.4f stat %.4f corr %.4f global %.4f total %.4f; simple mean %.4f'
      % (av, av_st, av_co, av_gl, math.sqrt(av_st ** 2 + av_co ** 2 + av_gl ** 2), simple))

# ---- CMS h+- R_AA 0-10 % (ins1496050, Tables 14 and 7)
cms = load_yaml('ins1496050_cms/data14.yaml')
cpp = load_yaml('ins1496050_cms/data7.yaml')
ppy = {round(x['low'], 2): v['value'] for x, v in zip(cpp['independent_variables'][0]['values'], cpp['dependent_variables'][0]['values'])}
crow = []
for x, v in zip(cms['independent_variables'][0]['values'], cms['dependent_variables'][0]['values']):
    if x['low'] >= 14.4 - 1e-6 and x['high'] <= 28.8 + 1e-6:
        e = {}
        for er in v['errors']:
            e[er['label']] = (er['symerror'], er['symerror']) if 'symerror' in er else (er['asymerror']['plus'], -er['asymerror']['minus'])
        crow.append((x['low'], x['high'], v['value'], e))
cw = [ppy[round(r[0], 2)] * (r[1] - r[0]) for r in crow]
CW = sum(cw)
c_raa = sum(w * r[2] for w, r in zip(cw, crow)) / CW
c_st = math.sqrt(sum((w * r[3]['stat'][0]) ** 2 for w, r in zip(cw, crow))) / CW
c_sy = sum(w * r[3]['sys'][0] for w, r in zip(cw, crow)) / CW
c_tp = sum(w * r[3]['sys,TAA'][0] for w, r in zip(cw, crow)) / CW
c_tm = sum(w * r[3]['sys,TAA'][1] for w, r in zip(cw, crow)) / CW
c_lu = sum(w * r[3]['sys,lumi'][0] for w, r in zip(cw, crow)) / CW
c_up = math.sqrt(c_st ** 2 + c_sy ** 2 + c_tp ** 2 + c_lu ** 2)
c_dn = math.sqrt(c_st ** 2 + c_sy ** 2 + c_tm ** 2 + c_lu ** 2)
print('CMS 0-10 %% 14.4-28.8 GeV: R_AA %.4f stat %.4f sys %.4f TAA +%.4f -%.4f lumi %.4f total +%.4f -%.4f (simple mean %.4f)'
      % (c_raa, c_st, c_sy, c_tp, c_tm, c_lu, c_up, c_dn, sum(r[2] for r in crow) / len(crow)))

# ---- ATLAS dijet x_J (ins2075431, tables "pp self norm", "PbPb self norm cent0"), 158-178 GeV


def atlas_rows(rel):
    d = load_yaml(rel)
    xs = d['independent_variables'][0]['values']
    for dv in d['dependent_variables']:
        if '158 - 178' in dv['header']['name']:
            out = []
            for x, v in zip(xs, dv['values']):
                st = sp = sm = 0.0
                for e in v['errors']:
                    if 'stat' in e['label']:
                        st = e['symerror']
                    else:
                        sp, sm = e['asymerror']['plus'], -e['asymerror']['minus']
                out.append((x['low'], x['high'], v['value'], st, sp, sm))
            return out
    sys.exit('make_hepdata_points - ATLAS 158-178 GeV not found in ' + rel)


def xj_mean(rows, shift=None):
    num = den = 0.0
    for i, (lo, hi, y, st, sp, sm) in enumerate(rows):
        n = (y + (shift[i] if shift else 0.0)) * (hi - lo)
        num += n * 0.5 * (lo + hi)
        den += n
    return num / den


def xj_stat(rows):
    m = xj_mean(rows)
    den = sum(r[2] * (r[1] - r[0]) for r in rows)
    return math.sqrt(sum(((hi - lo) * (0.5 * (lo + hi) - m) / den * st) ** 2 for lo, hi, y, st, sp, sm in rows))


def xj_tilt(rows):
    m = xj_mean(rows)
    up = xj_mean(rows, [r[4] if 0.5 * (r[0] + r[1]) > m else -r[5] for r in rows]) - m
    dn = xj_mean(rows, [-r[5] if 0.5 * (r[0] + r[1]) > m else r[4] for r in rows]) - m
    return up, dn


def xj_coherent(rows):
    m = xj_mean(rows)
    return xj_mean(rows, [r[4] for r in rows]) - m, xj_mean(rows, [-r[5] for r in rows]) - m


pp = atlas_rows('ins2075431_atlas/pp_self_norm.yaml')
aa = atlas_rows('ins2075431_atlas/pbpb_self_norm_cent0.yaml')
m_pp, m_aa = xj_mean(pp), xj_mean(aa)
d = m_aa - m_pp
s_pp, s_aa = xj_stat(pp), xj_stat(aa)
t_pp, t_aa = xj_tilt(pp), xj_tilt(aa)
c_pp, c_aa = xj_coherent(pp), xj_coherent(aa)
d_up = math.sqrt(t_aa[0] ** 2 + t_pp[1] ** 2 + s_pp ** 2 + s_aa ** 2)
d_dn = math.sqrt(t_aa[1] ** 2 + t_pp[0] ** 2 + s_pp ** 2 + s_aa ** 2)
print('ATLAS 0-10 %% 158-178 GeV: <x_J> p+p %.4f Pb+Pb %.4f Delta %.4f; stat %.4f / %.4f; tilt p+p %+.4f %+.4f Pb+Pb %+.4f %+.4f;'
      ' coherent p+p %+.4f %+.4f Pb+Pb %+.4f %+.4f; Delta +%.4f -%.4f'
      % (m_pp, m_aa, d, s_pp, s_aa, t_pp[0], t_pp[1], t_aa[0], t_aa[1], c_pp[0], c_pp[1], c_aa[0], c_aa[1], d_up, d_dn))

head, order, sec = read_sections(os.path.join(here, 'lhc_dxj_raa.txt'))
head = [h for h in head if not h.startswith('# Data: ATLAS')] + hepdata_note + [
    '# Data from HEPData: ATLAS ins2075431 (pp / PbPb self norm cent0, 158-178 GeV), CMS ins1496050 (Tables 14, 7).',
    '#   ATLAS <x_J> at bin centers over 0.316-1: p+p %.4f, Pb+Pb %.4f, Delta %.4f; box = stat (+) tilt of each system,' % (m_pp, m_aa, d),
    '#   +%.4f -%.4f (coherent shift of all bins together: p+p %+.4f / %+.4f, Pb+Pb %+.4f / %+.4f).' % (d_up, d_dn, c_pp[0], c_pp[1], c_aa[0], c_aa[1]),
    '#   CMS R_AA 14.4-28.8 GeV, p+p-yield-weighted: %.4f, stat (+) sys (+) T_AA (+) lumi +%.4f -%.4f.' % (c_raa, c_up, c_dn)]
sec['boxes'] = [l if not l.startswith('data_atlas_cms') else
                'data_atlas_cms %.4f %.4f %.4f %.4f' % (c_raa - c_dn, c_raa + c_up, d - d_dn, d + d_up) for l in sec['boxes']]
sec['data_point'] = ['# raa dxj (HEPData)', '%.4f %.4f' % (c_raa, d)]
write_sections(os.path.join(here, 'lhc_dxj_raa_hepdata.txt'), head, order, sec)
