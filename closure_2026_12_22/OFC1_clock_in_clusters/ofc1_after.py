#!/usr/bin/env python3
"""OFC1, AFTER THE FACT: rows written after the real run was read. They have no vote. What could fake the words?
1. P2's error: the planted halos of the null reach 1e15 near 210 kpc, the real clusters near 110 kpc, where the listed errors weigh more.
   Here every cluster's own ln Q error, from its own draws, makes the null; then the real scatter; then one cluster out at a time.
2. The five clusters without a star file: the largest of seven empties their cores. Here the median of the seven at the same radius.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. information only; adopts nothing; changes no gate word"""
import json
import numpy as np
from ofc1_core import *
from ofc1_real import p1_cluster, p1_word, p2_word, SEED
import ofc1_real as OR
def own_null(C, F, r2, names):
    ok = [n for n in names if np.isfinite(r2['Q'][n]) and np.isfinite(r2['sQ'][n])]; rng = np.random.default_rng(SEED+21)
    x = np.log([C[n]['M500'] for n in ok]); y = np.log([r2['Q'][n] for n in ok]); s = np.array([r2['sQ'][n] for n in ok]); fx = np.array([C[n]['fx'] for n in ok])
    b = slope(x, y)[0]; nb = np.nanstd(slope(x+fx*rng.standard_normal((NDRAW, len(ok))), s*rng.standard_normal((NDRAW, len(ok)))))
    w = 1/(s**2+0.0); mx = (w*x).sum()/w.sum(); my = (w*y).sum()/w.sum(); chi = float((w*(y-my)**2).sum())
    jk = [slope(np.delete(x, i), np.delete(y, i))[0] for i in range(len(ok))] if len(ok) > 7 else [np.nan]
    return dict(n=len(ok), beta=float(b), err_own=float(nb), sig_own=float(abs(b)/nb), err_scatter=r2['scatter_err'], sig_scatter=float(abs(b)/r2['scatter_err']), one_out=[float(min(jk)), float(max(jk))], chi2_one_value=chi, dof=len(ok)-1)
if __name__ == '__main__':
    C = load(); med = np.median([C[n]['star'] for n in STARS], axis=0); CM = {n: c if c['measured'] else dict(c, star=med) for n, c in C.items()}; out = {}
    with open(os.path.join(HERE, 'ofc1_after.out'), 'w') as f:
        def P(*a): s = ' '.join(map(str, a)); print(s); f.write(s+'\n')
        P('OFC1 AFTER THE FACT, no vote')
        for F, a0 in A0.items():
            P('\n==', F); PL = king_set(C, a0)[0]; o = out[F] = {}
            P('  why a cluster gives no Q: cold density (1e15 Msun/Mpc^3) at 50, 70, 100, 150, 200 kpc from the cold mass by differences')
            for n in NAMES:
                Mc = cold(C[n], a0)[1][0]; rr = np.array([50., 70., 100., 150., 200.]); d = [(at(Mc, r*1.1)-at(Mc, r/1.1))/(4*np.pi/3*((r*1.1)**3-(r/1.1)**3))/1e6 for r in rr]
                P(f"    {n:8s}", ' '.join(f'{v:7.2f}' for v in d), f"  cold mass there (1e12)", ' '.join(f'{at(Mc, r)/1e12:7.2f}' for r in rr))
            for lab, CC in (('as in the run', C), ('five clusters with the median star mass', CM)):
                r2 = {k: p2_word(CC, PL, F, k, NAMES) for k in (5e5, 1e6, 2e6)}
                for k, r in r2.items(): o[f'P2 {lab} {k*1e9:.0e}'] = v = own_null(CC, F, r, NAMES); P(f'  P2 {lab}, {k*1e9:.0e}: page null {r["err"]:.3f}', json.dumps({a: (round(b, 3) if isinstance(b, float) else b) for a, b in v.items()}))
                if CC is CM: b = [p1_cluster(CC[n], a0, i)[0] for i, n in enumerate(NAMES)]; o['P1 median stars'] = p1_word(b); P('  P1', lab, json.dumps(o['P1 median stars'])); P('    D:', '; '.join(f"{n} {v['D']:.2f}@{v['R']:.0f}" for n, v in zip(NAMES, b)))
        P('\n'+END)
    json.dump(out, open(os.path.join(HERE, 'ofc1_after.json'), 'w'), indent=1, default=float)
