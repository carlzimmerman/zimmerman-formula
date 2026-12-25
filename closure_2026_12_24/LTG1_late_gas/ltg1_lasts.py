"""LTG1, after the word, no measured speed: how long does the gas of gas-rich discs last? If a disc stays gas-rich for a time L after a jump of gas, only a share T / L of all gas-rich discs seen today can be within T of their jump. For the others the charge has long caught up.
L = gas mass / (birth rate x (1 - .43)): what is there now, used at today's pace, nothing added. 1,082 line-width discs with their own fitted birth rates.
python3 -W ignore -B ltg1_lasts.py      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); import numpy as np, ltg1_limit as Q; Z, S, L10 = Q.Z, Q.S, Q.L10; OUT = []; rng = np.random.default_rng(5)
def P(s=""): print(s, flush=True); OUT.append(s)
W = np.load(os.path.join(Z.EXT, "ltg1_widths.npz")); f = np.isfinite(W["ls"]); ms, mg, x, mb, ls, es = (W[k][f] for k in ("ms", "mg", "x", "mb", "ls", "es")); L = 10 ** (mg - ls - 9) / (1 - Z.BACK); hi, lo = x > np.percentile(x, 67), x < np.percentile(x, 33)
P(f"{f.sum()} discs. Gas lasts, billion years, 16/50/84 per cent: gas-rich third {np.percentile(L[hi], [16, 50, 84]).round(1)}, gas-poor third {np.percentile(L[lo], [16, 50, 84]).round(1)}; slope of log(time) on gas share {S.A.beta(L10(L), x, mb):+.2f}")
r = 1.1 * 10 ** (.506 * (mg - S.A.HE) - 3.293) / 2; st, gs = 1.12 * Q.Q * 10 ** ms / r, 1.28 * Q.Q * 10 ** mg / r
for ft, a0 in S.A0.items():
    for T in (.5, 1, 2, 3):
        so, go = Q.step(ls - ms + .3, T, 1., 10 ** (mg - ms)); y = Z.dv(st, gs, r, a0, so, go); full = S.A.beta(y, x, mb); m = [S.A.beta(np.where(rng.random(len(L)) * L < T, y, 0.), x, mb) for _ in range(30)]; m3 = [S.A.beta(np.where(rng.random(len(L)) * L / 3 < T, y, 0.), x, mb) for _ in range(30)]
        P(f"{ft:9s} T = {T}: gas-rich discs within T of a jump, at most {np.mean(np.minimum(T / L[hi], 1)):.0%}; slope on gas share if every disc had just jumped {full:+.3f}, if jumps came at any time {np.mean(m):+.3f}, and if the gas lasted only a third as long {np.mean(m3):+.3f}")
P("Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(HERE, "ltg1_lasts.out"), "w").write("\n".join(OUT) + "\n")
