#!/usr/bin/env python3
"""QW6_GATE_SCOPE controls (G7 K1-K8) run standalone, on committed files only.

K1 aggregate block == compensated_results.json ; K2 the equal-shell pair criterion straddles
c_max ; K3 exact union volume vs deterministic Monte Carlo ; K4 zero demand -> zero flow ;
K5 a planted deficient pair is caught by both the flow and the exact pair certificate ;
K6 flow conservation ; K7 Overlap.lean + Leverage.lean compile, standard axioms ;
K8 grid refinement leaves the lattice verdict and the deficient deficit unchanged.

usage: python3 -B twins/controls/qw6gs_controls.py
Information only; adopts nothing; changes no gate word.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LANE = HERE.parents[1]
sys.path.insert(0, str(LANE / 'scripts'))
import qw6gs_common as C
import qw6gs_g11a as G

OUT = []
OK = {}


def P(s=''):
    print(s, flush=True)
    OUT.append(str(s))


def chk(name, ok, **kw):
    OK[name] = bool(ok)
    P(f'  {name}: {"PASS" if ok else "FAIL"} ' + ' '.join(f'{k}={v}' for k, v in kw.items()))


def main():
    P('QW6_GATE_SCOPE · controls K1-K8 (standalone)')
    H = G.cfg()
    comp = C.jload(G.COMP)
    pop = np.load(LANE / '_scratch' / 'pop.npz')
    cuts = np.array(comp['log10_Mb_edges'])
    w = np.array(comp['tenths_of_XMb']) / 10.0
    ref = C.jload(G.SUPPLY)['supply']
    dev = 0.0
    for f in C.FOOTS:
        for z in ('0.0', '0.3'):
            lg, weight = pop[f + 'lg'], pop[f + z]
            F = float(weight[lg >= min(pop['cut'], cuts[0])].sum())
            masses = np.array([weight[(lg >= a) & (lg < b)].sum() for a, b in zip(cuts, cuts[1:])])
            S = float(masses.sum())
            E = float(masses @ w.sum(axis=1))
            D = float(pop['DTA'])
            got = dict(F=F, S=S, extra=E, available=1 - F, aggregate_depletion=E / (1 - F),
                       max_local_depletion=float(w.sum(axis=1).max() * (D - F) / ((1 - F) * (3.5 ** 3 - 1))),
                       volume=float((F + (3.5 ** 3 - 1) * S) / D))
            dev = max(dev, max(abs(got[k] - ref[f + '|' + z][k]) for k in got))
    chk('K1_aggregate', dev == 0.0, max_dev=dev)

    F = ref['canonical|0.3']['F']
    d, cmax = C.two_host_bound(F, 1.0)
    ok2 = True
    for eps in (-1e-6, +1e-6):
        c = cmax + eps
        lo, hi = 0.0, 2.0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if 1 - 0.75 * mid + mid ** 3 / 16.0 > c:
                lo = mid
            else:
                hi = mid
        U = C.shell_union(0.0, 1.0, 0.0, 1.0, 0.5 * (lo + hi))
        infeasible = 2 * d * C.shell_volume(0, 1) > U
        ok2 = ok2 and (infeasible == (eps > 0))
    chk('K2_pair_bound_sides', ok2, cmax=round(cmax, 10))

    rng = np.random.default_rng(7)
    rel = []
    for R1, R2, s in ((1.0, 0.6, 1.2), (1.0, 1.0, 1.1), (2.0, 1.0, 0.7)):
        n = 400000
        mx = max(R1, s + R2)
        lo = np.array([min(-R1, s - R2), -mx, -mx])
        hi = np.array([mx, mx, mx])
        p = rng.uniform(lo, hi, (n, 3))
        ina = (p * p).sum(1) <= R1 * R1
        inb = ((p - np.array([s, 0, 0])) ** 2).sum(1) <= R2 * R2
        est = float(np.prod(hi - lo)) * float((ina | inb).mean())
        rel.append(abs(est / C.shell_union(0.0, R1, 0.0, R2, s) - 1))
    chk('K3_union_volume', max(rel) < 5e-3, rel=[round(r, 5) for r in rel])

    cat = G.make_catalog(0.3, G.X_NODE['canonical'], comp, H, 'lattice', 0)
    z0 = G.flow_solve(cat, F, zero=True)
    chk('K4_zero_demand', z0['flow'] == 0 and z0['n_over'] == 0, flow=z0['flow'])

    planted = dict(cat)
    planted['pos'] = cat['pos'].copy()
    same = [j for j in range(len(cat['ids'])) if cat['ids'][j] == cat['ids'][0] and j != 0]
    planted['pos'][same[0]] = planted['pos'][0]
    p5 = G.exact_pairs(planted, F)
    f5 = G.flow_solve(planted, F)
    chk('K5_planted', p5['n_pairs_fail'] > 0 and not f5['saturated'],
        pair_fails=p5['n_pairs_fail'], flow=f5['flow'], demand=f5['demand'])

    lat = G.flow_solve(cat, F)
    chk('K6_conservation', lat['flow'] == lat['demand'] and lat['n_over'] == 0,
        flow=lat['flow'], demand=lat['demand'], cells_over=lat['n_over'])

    import subprocess
    r = subprocess.run([sys.executable, '-B', str(LANE / 'scripts' / 'qw6gs_lean.py'),
                        '/tmp/qw6gs_lean_controls'], capture_output=True, text=True)
    chk('K7_lean', r.returncode == 0 and 'QW6GS LEAN BUILD OK' in r.stdout, rc=r.returncode)

    lat9 = G.flow_solve(cat, F, cells_per_a=9)
    cat0 = G.make_catalog(0.3, G.X_NODE['canonical'], comp, H, 'poisson', 0)
    defs = []
    for cpa in (6, 9, 12):
        rr = G.flow_solve(cat0, F, cells_per_a=cpa)
        defs.append(round((rr['demand'] - rr['flow']) / G.SCALE, 2))
    chk('K8_refine', lat9['saturated'] == lat['saturated'] and lat9['n_over'] == 0
        and defs[1] >= 0.95 * defs[0] and defs[2] >= 0.95 * defs[1],
        lattice9=lat9['saturated'], deficit_by_h=defs)

    ok = all(OK.values())
    P(f'controls: {sum(OK.values())}/{len(OK)} PASS')
    return ok


if __name__ == '__main__':
    ok = main()
    (HERE / 'QW6GS_CONTROLS.out').write_text('\n'.join(OUT) + '\n' + C.TERM + '\n')
    print(C.TERM)
    sys.exit(0 if ok else 1)
