"""OBY1, beside, on paper (FROZEN_CRITERIA.md section 5): lumps that are never torn keep a body of their own, so they do not settle; for the galaxy's own body they are weight without a push, like ordinary matter. How far does that lift a galaxy above the law?
  python3 -B oby1_price.py -> oby1_price.out.   Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import numpy as np, math, os; HERE = os.path.dirname(os.path.abspath(__file__)); G, D0, EPS = 4.30091e-6, .0741, .003; A0 = dict(canonical=9.3603e-11 * 3.0856776e13, alt=1.1312e-10 * 3.0856776e13); L = []
def P(s): print(s); L.append(s)
def pull(b, a0): x = b / a0; A = 1 - EPS; q = x + EPS; hi = (q + np.sqrt(q * q + 4 * A * x)) / (2 * A); return a0 * np.where(hi / (1 + hi) >= D0, hi, (x + D0) / (1 - EPS))
def nfw(M, r, c=8.): r2 = (3 * M / (4 * math.pi * 200 * 126.1)) ** (1 / 3); m = lambda x: np.log1p(x) - x / (1 + x); return M * m(r / r2 * c) / m(c)
P("lift of the whole pull over the law, dex (the line for 'on the law' is 0.10). Lumps: a share of all cold charge that an ordinary halo has inside each radius; that share is held the same at every radius, which is unkind inside, where tides tear most")
r = np.array([10., 20., 50., 100.])
for f, a0 in A0.items():
    for M in (1e10, 6.6e10, 3e11):
        for X in (20, 34):
            P("  %-9s %.1e Msun, supply %d: " % (f, M, X) + "; ".join("share %.0f per cent: %s" % (100 * s, " ".join("%.0f kpc %.2f" % (x, y) for x, y in zip(r, np.log10(pull(G * (M + s * nfw(X * M, r)) / r ** 2, a0) / pull(G * M / r ** 2, a0))))) for s in (.03, .1)))
P("OBY1; information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(HERE + "/oby1_price.out", "w").write("\n".join(L) + "\n")
