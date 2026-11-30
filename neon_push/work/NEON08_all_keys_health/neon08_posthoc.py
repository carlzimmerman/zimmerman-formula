#!/usr/bin/env python3
"""NEON08 POST HOC (AMENDMENTS.md A2; decided after the graded run's numbers; no frozen word changes).
  nice -n 10 python3 -I -B neon08_posthoc.py -> neon08_posthoc.out / .json
PH1: how much of the lift point's own dust must already be gone, under P1, before its polarization passes the key's drop
     (largest constant density at which each passing member of family C stays healthy where its key drops).
PH2: bound T2 (constant density N on [s1, s_b], cleared state visited, key BBN-flat at s1 and landed at s_b, u' > 0 on
     [s_g, s_b)): (2N(u_b - u_K) - I1)^2 < L (I2 + N u_b sqrt(F'_b) + N u_K sqrt(F'_1)); for which N and s_b it excludes
     u(s_g) >= 1/mu_lift,1 on each footing. Integrals in p: I1 = a0 int sqrt(F') ds, I2 = a0 int F' ds, L = a0 (s_b - s1).
Written by Claude (Opus) as a follow-up to NEON07; not Neon's work. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import io, contextlib, json, sys, runpy
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
LOG = []
def out(s=''):
    LOG.append(str(s)); print(s, flush=True)
# reuse the graded script's definitions without re-grading: run it in main mode with output captured
sys.argv = ['neon08.py']
with contextlib.redirect_stdout(io.StringIO()):
    NS = runpy.run_path(str(HERE / 'neon08.py'), run_name='neon08_lib')
(HERE / 'neon08.out').exists()
A0, LIFT, KK, MPC, KPC, MU_K, S1 = NS['A0'], NS['LIFT'], NS['KK'], NS['MPC'], NS['KPC'], NS['MU_K'], NS['S1']
member, margin_interval, cell, rho_ref, r_of_s, rho_hi_P3core = (NS[k] for k in ('member', 'margin_interval', 'cell', 'rho_ref', 'r_of_s', 'rho_hi_P3core'))
sqFp, Fp, passing = NS['sqFp'], NS['Fp'], NS['passing']
RES = {'lane': 'NEON08', 'part': 'POST HOC A2'}
out('NEON08 POST HOC (A2). Adopts nothing. kappa = 1/2 and 5.41 FITTED.')

# ---------------- PH1
ph1 = {}
for ft in A0:
    sg = LIFT[ft]['s_g']
    rho_g = {lM: float(rho_ref(cell(ft, lM), r_of_s(cell(ft, lM), np.array(sg)))) for lM in (9.4, 10.45, 11.5)}
    ph1[ft] = {'rho_ref_at_s_g': rho_g, 'members': {}}
    for key in passing[ft]:
        sb = float(key.split('_')[0][2:]); lam = float(key.split('lam')[1])
        s = np.geomspace(S1, sb, 40001)
        (al, be, ga), _, _ = member(ft, s, sb, lam)
        def ok(rho): return margin_interval(s, al, be, ga, np.full_like(s, KK * rho)).min() > 1e-3
        lo, hi = 1e-30, 1e-15
        for _ in range(200):
            mid = np.sqrt(lo * hi)
            lo, hi = (mid, hi) if ok(mid) else (lo, mid)
        ph1[ft]['members'][key] = dict(rho_max_drop=lo, frac_of_lift_point_10p45=lo / rho_g[10.45], frac_of_9p4_at_s_g=lo / rho_g[9.4])
    out(f"PH1 {ft}: rho_ref at s_g (cells 9.4 / 10.45 / 11.5) = " + ' / '.join(f'{v:.2e}' for v in rho_g.values()) + ' kg/m^3')
    for key, v in ph1[ft]['members'].items():
        out(f"   {key}: healthy where the key drops up to rho = {v['rho_max_drop']:.2e} kg/m^3 = {v['frac_of_lift_point_10p45']:.2e} of the lift point's"
            f" reference density (10.45 cell, 10 kpc), {v['frac_of_9p4_at_s_g']:.2e} of the 9.4 cell's at s_g")
RES['PH1'] = ph1

# ---------------- PH2: bound T2
def t2_excludes(ft, N, sb):
    a0 = A0[ft]; s = np.geomspace(S1, sb, 20001)
    I1 = a0 * np.trapz(sqFp(s), s); I2 = a0 * np.trapz(Fp(s), s); L = a0 * (sb - S1)
    uK = 1 / MU_K; x = LIFT[ft]['u_lift1']; fb = sqFp(sb); f1 = sqFp(S1)
    lhs_arg = 2 * N * (x - uK) - I1
    if lhs_arg <= 0: return False, dict(I1=I1, I2=I2, L=L)
    lhs = lhs_arg**2; rhs = L * (I2 + N * x * fb + N * uK * f1)
    grow = 4 * N * lhs_arg - L * N * fb        # d/dx (lhs - rhs) at x; > 0 keeps the violation for every larger u_b
    return bool(lhs >= rhs and grow > 0), dict(I1=I1, I2=I2, L=L, lhs=lhs, rhs=rhs, grow=grow)
ph2 = {}
SBS = [0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99]
for ft in A0:
    sg = LIFT[ft]['s_g']
    dens = {'P3core': float(rho_hi_P3core(ft, np.array([0.5]))[0]),
            'lift point 10.45 (10 kpc)': float(rho_ref(cell(ft, 10.45), r_of_s(cell(ft, 10.45), np.array(sg)))),
            '9.4 cell at s_g': float(rho_ref(cell(ft, 9.4), r_of_s(cell(ft, 9.4), np.array(sg))))}
    # smallest constant density that T2 excludes, per landing point
    ph2[ft] = {'densities': dens, 'rows': {}}
    for sb in [max(sg + 1e-3, 0.45)] + SBS:
        if sb <= sg: continue
        row = {lab: t2_excludes(ft, KK * rho, sb)[0] for lab, rho in dens.items()}
        lo, hi = 1e-26, 1e-10
        for _ in range(200):
            mid = np.sqrt(lo * hi); lo, hi = (lo, mid) if t2_excludes(ft, KK * mid, sb)[0] else (mid, hi)
        row['rho_min_excluded'] = hi
        ph2[ft]['rows'][f'{sb:.3f}'] = row
    out(f"PH2 {ft}: densities " + ', '.join(f'{k} {v:.2e}' for k, v in dens.items()))
    for sb, row in ph2[ft]['rows'].items():
        out(f"   landed by s_b = {sb}: T2 excludes lifting for constant density >= {row['rho_min_excluded']:.2e} kg/m^3; "
            + '; '.join(f"{k}: {'EXCLUDED' if v else 'not excluded'}" for k, v in row.items() if k != 'rho_min_excluded'))
RES['PH2'] = ph2
(HERE / 'neon08_posthoc.json').write_text(json.dumps(RES, indent=1, default=float))
(HERE / 'neon08_posthoc.out').write_text('\n'.join(LOG) + '\n')
