#!/usr/bin/env python3
"""QW7_TWOFLUID_BOGOLIUBOV / R2 / scripts / r2_clause_a.py — R2 clause (a), control C3, the
v_c sensitivity and the section-4 amount band (harness-native), per DEPARTURES RD1, RD2, RD7, RD8.

usage: nice -n 10 python3 -B scripts/r2_clause_a.py      (from R2/)
writes R2/R2_CLAUSE_A.out and R2/_scratch/r2a_clause.json
Information only; adopts nothing; changes no gate word. Footings never pooled.
"""
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import r2_harness as H

T0 = time.time()
LOG = []


def P(s=''):
    LOG.append(str(s))
    print(s, flush=True)


KEYS = [(v, f) for v in H.VARIANTS for f in H.FOOTS]
VC_STAR = 250.0
VC_GRID = [250.0 + 10.0 * i for i in range(14)]          # 250..380 step 10
BASE_REF = {'canonical': 199.11175882823207, 'alt': 195.82665415200586}
M10_REF = {'c|canonical': 70.5911, 'm|canonical': 72.3518, 'p|canonical': 72.9159,
           'c|alt': 68.4094, 'm|alt': 71.8533, 'p|alt': 68.4512}
VARJ = json.loads((H.ASTRA / 'variants.json').read_text())
RES = dict(lane='QW7_TWOFLUID_BOGOLIUBOV', regime='R2', clause='a', v_c_star=VC_STAR,
           v_c_grid=VC_GRID, controls={}, graded={}, sensitivity={}, band={}, info_table={},
           hosts={})


def row_line(tag, g):
    zs = ' '.join(f"{k} {g['z'][k]:+6.2f}" for k in H.GROUPS)
    return (f"  {tag:<14s} {zs} | chi2 {g['chi2']:9.4f} p {g['p']:.3e} max|z| "
            f"{max(abs(v) for v in g['z'].values()):5.2f}")


def passes(g):
    return bool(g['p'] >= 0.01 and all(abs(v) <= 2.0 for v in g['z'].values()))


P('=' * 100)
P('QW7_TWOFLUID_BOGOLIUBOV R2 (G11a KiDS groups) clause (a): G11R1 harness, M3_formB -> mass model (S)')
P('harness: replay.run(fxg11.py up to K0) = G11R1 prefix = GLX1 prefix of ISO1 build; C0 rule 6,')
P('CENTRAL, a1 neighbours, c_F 0.013, W1 counts; KRR1 grade on B21 (48 points).')
P(f'harness a0: canonical {H.A0_HARNESS["canonical"]!r}, alt {H.A0_HARNESS["alt"]!r} (m/s^2)')
P('=' * 100)

# ------------------------------------------------------------------ C3 control
P('')
P('[C3] unpatched harness: base chi2 (exact) and the record compensated table m = 1.0 rows (1e-3)')
c3 = True
for v, f in KEYS:
    k = f'{v}|{f}'
    g = H.grade(H.model(f, v, H.record_profile))
    ref = VARJ[k]['base']['chi2']
    ok = (g['chi2'] == ref)
    if v == 'c':
        ok = ok and (g['chi2'] == BASE_REF[f])
    c3 &= ok
    RES['controls'][k + '|base'] = dict(chi2=g['chi2'], ref=ref, exact=bool(g['chi2'] == ref), z=g['z'])
    P(f'  base  {k:<12s} chi2 {g["chi2"]!r} vs variants.json {ref!r} -> {"EXACT" if ok else "DIFF"}')
for v, f in KEYS:
    k = f'{v}|{f}'
    g = H.grade(H.model(f, v, H.twofluid_factory(f_force=0.0, table=True)))
    ok = abs(g['chi2'] - M10_REF[k]) <= 1e-3
    c3 &= ok
    RES['controls'][k + '|m1.0'] = dict(chi2=g['chi2'], ref=M10_REF[k], ok=bool(ok), z=g['z'])
    P(f'  m=1.0 {k:<12s} chi2 {g["chi2"]:.6f} vs {M10_REF[k]:.4f} (|d| {abs(g["chi2"] - M10_REF[k]):.1e}) '
      f'-> {"PASS" if ok else "FAIL"}')
# f = 0 identity of the (S) wrapper
for f in H.FOOTS:
    g0 = H.grade(H.model(f, 'c', H.twofluid_factory(f_force=0.0)))
    ok = g0['chi2'] == BASE_REF[f]
    c3 &= ok
    RES['controls'][f'c|{f}|S_f0_identity'] = dict(chi2=g0['chi2'], exact=bool(ok))
    P(f'  (S) at f = 0, c|{f}: chi2 {g0["chi2"]!r} -> {"EXACT identity" if ok else "NOT identity"}')
RES['controls']['C3_pass'] = bool(c3)
P(f'  CONTROL C3: {"PASS" if c3 else "FAIL"}')

# ------------------------------------------------------------------ graded at v_c* = 250
P('')
P(f'[R2 (a)] graded at v_c* = {VC_STAR:.0f} km/s; pass = every group |z| <= 2 AND p >= 0.01, in every')
P('         variant on both footings')
hostlog = {}
word = {}
for f in H.FOOTS:
    allok = True
    for v in H.VARIANTS:
        k = f'{v}|{f}'
        g = H.grade(H.model(f, v, H.twofluid_factory(v_c=VC_STAR, log=hostlog)))
        ok = passes(g)
        allok &= ok
        RES['graded'][k] = dict(**g, passed=ok)
        P(row_line(k, g) + f' -> {"PASS" if ok else "FAIL"}')
    word[f] = 'PASS' if allok else 'FAIL'
    P(f'  R2 (a) {f}: {word[f]}')
RES['word'] = word

# ------------------------------------------------------------------ hosts: v_vir and f_norm
P('')
P(f'[hosts] every body the harness builds through M3_formB at v_c* = {VC_STAR:.0f} km/s')
P('        (centrals per population mass point, neighbours outside r_ta, c_F host term at 3 M_b)')
for f in H.FOOTS:
    for v in H.VARIANTS:
        rows = sorted((lg, vv, fn) for (ff, vv_, lg), (vv, fn) in hostlog.items() if ff == f and vv_ == v)
        fs = [r[2] for r in rows]
        n1 = sum(1 for x in fs if x >= 1.0)
        RES['hosts'][f'{v}|{f}'] = dict(n=len(rows), f_min=min(fs), f_max=max(fs), n_f_eq_1=n1,
                                        rows=[dict(lgMb=r[0], v_vir=r[1], f_norm=r[2]) for r in rows])
        P(f'  {v}|{f}: {len(rows)} bodies, log10 M_b {rows[0][0]:.3f}..{rows[-1][0]:.3f}, v_vir '
          f'{min(r[1] for r in rows):.2f}..{max(r[1] for r in rows):.2f} km/s, f_norm {min(fs):.5f}..{max(fs):.5f}, '
          f'f_norm = 1 for {n1}/{len(rows)}')
P('  per-body table (c variant, canonical / alt):')
for f in H.FOOTS:
    rows = sorted((lg, vv, fn) for (ff, vv_, lg), (vv, fn) in hostlog.items() if ff == f and vv_ == 'c')
    for lg, vv, fn in rows:
        P(f'    {f:<9s} log10 M_b {lg:8.4f}  v_vir {vv:8.3f} km/s  f_norm {fn:.6f}')
BIN_LG = [b['lmG_med'] + 0.095 + b['fe'] * 0.15 for b in H.S['BINS']]
P('  the four W1 lens bins (median stellar-population node, log10 M_b): ' + ', '.join(f'{x:.4f}' for x in BIN_LG))
for f in H.FOOTS:
    for i, lg in enumerate(BIN_LG):
        b = H.body_numbers(f, 'c', 10 ** lg)
        fn = min(1.0, (b['v_vir'] / VC_STAR) ** 3)
        RES['hosts'].setdefault('bins', {})[f'{f}|bin{i + 1}'] = dict(lgMb=lg, v_vir=b['v_vir'], f_norm=fn,
                                                                      R_out_Mpc=b['Rout'], Md_over_Mb=b['Md'])
        P(f'    bin {i + 1} {f:<9s} log10 M_b {lg:.4f}: R_out {b["Rout"]:.4f} Mpc, M_d,tot/M_b {b["Md"]:.4f}, '
          f'v_vir {b["v_vir"]:.3f} km/s, f_norm {fn:.6f}  (v_vir >= v_c needs v_c <= {b["v_vir"]:.1f})')
P('  M7 ("every group has f_norm = 1") is checked above against these numbers.')

# ------------------------------------------------------------------ sensitivity
P('')
P('[sensitivity, printed not gated] v_c = 250..380 km/s step 10, all six keys')
for vc in VC_GRID:
    line = []
    allp = True
    for v, f in KEYS:
        k = f'{v}|{f}'
        if vc == VC_STAR:
            g = {kk: RES['graded'][k][kk] for kk in ('chi2', 'p', 'z')}
        else:
            g = H.grade(H.model(f, v, H.twofluid_factory(v_c=vc)))
        ok = passes(g)
        allp &= ok
        RES['sensitivity'][f'{vc:.0f}|{k}'] = dict(chi2=g['chi2'], p=g['p'], z=g['z'], passed=ok)
        line.append(f'{k} chi2 {g["chi2"]:.2f} max|z| {max(abs(x) for x in g["z"].values()):.2f}')
    P(f'  v_c {vc:.0f}: ' + '; '.join(line) + f' -> {"ALL PASS" if allp else "fails"}')

# ------------------------------------------------------------------ section-4 band (RD8)
P('')
P('[section 4 band, printed not gated] f forced to 0 and to 1 for every body; logA = log10(data/model)')
for v, f in KEYS:
    k = f'{v}|{f}'
    g0 = H.grade(H.model(f, v, H.twofluid_factory(f_force=0.0)))
    g1 = H.grade(H.model(f, v, H.twofluid_factory(f_force=1.0)))
    RES['band'][k] = dict(f0=g0, f1=g1)
    parts = []
    for gname in H.GROUPS:
        lo, hi = sorted((g0['logA'][gname], g1['logA'][gname]))
        inside = lo <= 0.0 <= hi
        RES['band'][k][gname] = dict(logA_f0=g0['logA'][gname], logA_f1=g1['logA'][gname],
                                     datum_in_band=bool(inside))
        parts.append(f"{gname} [{g0['logA'][gname]:+.3f} @f0, {g1['logA'][gname]:+.3f} @f1]"
                     f"{' in' if inside else ' OUT'}")
    P(f'  {k:<12s} ' + ' '.join(parts) + f' | chi2 f0 {g0["chi2"]:.2f}, f1 {g1["chi2"]:.2f}')
P('  enclosed dark mass band [f=0, f=1] (units M_b) at each group outer radius, four W1 bins, c variant:')
GR_OUT = {'G100': 0.13, 'G200': 0.25, 'G300': 0.45, 'G1M': 1.10, 'G3M': 2.70}
for f in H.FOOTS:
    for i, lg in enumerate(BIN_LG):
        b = H.body_numbers(f, 'c', 10 ** lg)
        s = []
        for gname, R in GR_OUT.items():
            m3 = float(H.E.M3(b['p'], np.array([R / b['rm']]))[0])
            mq = b['Md'] * min(R / b['Rout'], 1.0)
            s.append(f'{gname}@{R}Mpc [{m3:.2f}, {mq:.2f}]')
            RES['band'].setdefault('mass', {})[f'{f}|bin{i + 1}|{gname}'] = dict(R_Mpc=R, M_f0=m3, M_f1=mq)
        P(f'    {f:<9s} bin {i + 1}: ' + '  '.join(s))

RES['seconds'] = round(time.time() - T0, 1)
P('')
P(f'R2 (a) word: canonical {word["canonical"]}, alt {word["alt"]}; C3 {"PASS" if c3 else "FAIL"}')
P(H.TERM)
R2 = Path(__file__).resolve().parents[1]
(R2 / '_scratch').mkdir(exist_ok=True)
(R2 / '_scratch' / 'r2a_clause.json').write_text(json.dumps(RES, indent=1, default=float) + '\n')
(R2 / 'R2_CLAUSE_A.out').write_text('\n'.join(LOG) + '\n')
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
