"""PSC4, checked after the reading; no vote. python3 -I check_after.py
1. The discs most short of hydrogen: Yoon and others 2017 place every disc cut back this far past the middle, whatever its Pi. If the history reading holds,
   such a disc should fall short by the full loss L, not by a share of it set by Pi. Middle shortfall against the middle of L, with the made-up samples' spread for the same discs.
2. Virgo: the split's two slopes with their own errors, and discs at the field's level of hydrogen with Pi under 0.4.
3. Shortfall against deficiency among Virgo's discs, rank correlation, with the made-up samples' spread."""
import sys, pathlib, runpy
import numpy as np
H = pathlib.Path(__file__).resolve().parent; sys.argv = ['psc4.py']; G = runpy.run_path(str(H / 'psc4.py'), run_name='psc4')
P, VD, THR, NEAR = G['P'], G['VD'], G['THR'], G['NEAR']
from scipy.stats import spearmanr
def say(*a): print(*a, flush=True)
def mock_y(S, eG, L, times=300, seed=7):
    g = np.random.default_rng(seed); i = np.arange(len(S)); tot = eG[L[:, :NEAR]].sum(1); o = []
    for _ in range(times): e = eG[L[i, g.integers(0, NEAR, len(S))]]; o.append(e - (tot - e) / (NEAR - 1))
    return np.array(o)
R = G['reference']()
for f in ('canonical', 'alt'):
    S, F, K = P.sample(widths=True); S = S[(S.W50 > 0).values].reset_index(drop=True); F = F[(F.W50 > 0).values].reset_index(drop=True)
    eF, mF = P.far_e(F, f, 'W50', .5); L = VD.like(S, F, 2 * NEAR); eG, pf = G['field'](F, mF); y = G['short25'](S, VD.miss(f, S, 'W50', .5), pf, eG, L)
    dS = G['deficiency'](S, R); Lf = P.full_loss(S, f); P2 = P.p2(S, K, f); Y = mock_y(S, eG, L); vir = (S.cl == -1).values; inn = S.x.values < 1
    say(f'== {f}')
    for nm, k in (('short by 0.6 or more', dS >= .6), ('short by 0.4 or more', dS >= THR), ('short by 0.4 to 0.6', (dS >= THR) & (dS < .6)), ('field level, inside 1 r200', (dS < THR) & inn), ('field level, Virgo', (dS < THR) & vir)):
        m = np.median(y[k]); mm = np.median(Y[:, k], 1); say(f'1. {nm:27s}: {int(k.sum()):3d} discs | middle shortfall {m:+.4f}, made-up samples {mm.mean():+.4f} +- {mm.std():.4f} -> less them {m - mm.mean():+.4f} ({(m - mm.mean()) / mm.std():+.1f} errors) | middle full loss L {np.median(Lf[k]):+.4f}; if every one has passed the middle the shortfall less the made-up samples would be near L')
    A = lambda k: np.c_[np.ones(k.sum()), P2[k], np.where(dS[k] >= THR, 0., P.p3(S, f)[k]), np.where(dS[k] >= THR, P.p3(S, f)[k], 0.)]
    bv = VD.rob(A(vir), y[vir])[0]; bm = np.array([VD.rob(A(vir), Y[j, vir])[0] for j in range(len(Y))])
    say(f'2. Virgo, the split: at the field\'s level b_n {bv[2]:+.2f} +- {bm[:, 2].std():.2f}, short b_s {bv[3]:+.2f} +- {bm[:, 3].std():.2f} (reading 3 for gas discs: 0 and 1; PSC1\'s reading: 1 and 1)')
    k = vir & (dS < THR) & (S.Pi.values < .4); m = np.median(y[k]); mm = np.median(Y[:, k], 1); say(f'   Virgo, field level of hydrogen, Pi under 0.4: {int(k.sum())} discs, shortfall less the made-up samples {m - mm.mean():+.4f} +- {mm.std():.4f}; PLAIN forecast for them {np.median(P.p3(S, f)[k]):+.4f}')
    r = spearmanr(dS[vir], y[vir])[0]; rm = np.array([spearmanr(dS[vir], Y[j, vir])[0] for j in range(len(Y))]); say(f'3. Virgo, shortfall against deficiency: rank correlation {r:+.3f}, made-up samples {rm.mean():+.3f} +- {rm.std():.3f} (the history reading wants it below 0: more gas lost, slower)')
