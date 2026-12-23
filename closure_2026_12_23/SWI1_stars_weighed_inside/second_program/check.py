#!/usr/bin/env python3
"""SWI1 blind second program: hand checks of its own code. Changes no word. python3 -B check.py
Information only. Adopts nothing. kappa = 1/2, 5.41 and L* are FITTED."""
from blind import *
import blind as Z
E, SS = load(); a0 = E.P.A0["canonical"]
for lab, S in SS.items():
    W = rings(S); worst = 0
    for f in (1.0, 0.0, 0.5):
        y = Cal(S, W, S["last"], a0, f).miss(S["V"])[0][0]
        for a in range(0, len(y), 9):   # one galaxy at a time, plain loops
            num = den = 0.0; l = S["last"][a]; lo = []
            for u in U:
                def lv(j): b = max(10 ** u * S["st"][a, j] + f * S["gs"][a, j], 1.0); return 0.5 * math.log10(max(0.5 * (b + math.sqrt(b * b + 4 * a0 * S["r"][a, j] * b)) + (1 - f) * S["gs"][a, j], 1.0))
                c = sum((math.log10(S["V"][a, j]) - lv(j)) ** 2 / ((S["eV"][a, j] / S["V"][a, j] / math.log(10)) ** 2 + 0.0009) for j in range(l) if S["r"][a, j] >= S["Rd"][a] and S["r"][a, j] <= 0.5 * S["r"][a, l]); lo.append((c, math.log10(S["V"][a, l]) - lv(l)))
            m = min(c for c, _ in lo); num = sum(math.exp(-0.5 * (c - m)) * q for c, q in lo); den = sum(math.exp(-0.5 * (c - m)) for c, _ in lo); worst = max(worst, abs(num / den - y[a]))
    say(f"{lab}: plain loops against the program, largest difference in edge miss {worst:.1e} dex")
    y = Cal(S, W, S["last"], a0, 1.0).miss(S["V"])[0][0]; X = design(S["x"], S["mb"]); say(f"  slope, nothing taken off: robust {huber(X, y[None])[0, 0]:+.4f}, plain least squares {np.linalg.lstsq(X, y, rcond=None)[0][0]:+.4f}, GSH1's own fit {E.A.beta(y, S['x'], S['mb'], None, 0.5, 5):+.4f}")
    L = np.stack([L10(S["Ms"]), L10(S["Mg"]), L10(S["Rd"])], 1); C = np.cov(L.T); A = np.array([[1, 0, 0, 2], [0, 1, 0, 2], [0, 0, 1, 1.0]])
    for nm, err in (("as used", ERR[S["sparc"]]), ("gas 0.15", (ERR[S["sparc"]][0], 0.15) + ERR[S["sparc"]][2:]), ("distance 0.09", ERR[S["sparc"]][:3] + (0.09,)), ("distance 0.12", ERR[S["sparc"]][:3] + (0.12,))):
        left = np.linalg.eigvalsh(C - A @ np.diag(np.array(err) ** 2) @ A.T).min(); say(f"  errors {nm:14s}: smallest spread left for the true galaxies {left:+.4f} dex^2 ({'possible' if left > 0 else 'impossible: more error than there is spread'})")
    rng = np.random.default_rng(1); sg = np.array(ERR[S["sparc"]]); Q = np.diag(sg ** 2); t = rng.multivariate_normal(np.zeros(3), C - A @ Q @ A.T, 400000); e = rng.normal(size=(400000, 4)) * sg; l = t + e @ A.T; K = np.linalg.lstsq(l, e, rcond=None)[0].T; say(f"  draw of the truth, forward simulation against the formula: largest difference {abs(K - Q @ A.T @ np.linalg.inv(C)).max():.4f}")
save("check")
