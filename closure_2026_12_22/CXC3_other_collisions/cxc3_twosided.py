"""CXC3, after the fact, no vote (DEPARTURES.md D8): the same count with the lens peak asked to BE where it is seen, on both sides. The page counts only lens peaks that lag too far; a peak 500 kpc ahead of the galaxies then counts as a fit. The blind program saw this fault first.
  python3 -B cxc3_twosided.py -> cxc3_twosided.out.  Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, json; sys.dont_write_bytecode = True
import numpy as np, cxc3_grid as G
from scipy.stats import chi2
LG = []; P = lambda s="": (print(s, flush=True), LG.append(s)); DT = json.load(open(G.HERE + "/cxc3_data.json"))["count"]; T = G.TILT[:10][None, :]
def fit(o, s, sm=1, two=True):
    F = o["F"]; F = F[(F[:, 3] < 2) & (F[:, 21] > .99)]; H = list(s["halves"].values()); best = (9e9, None)
    if not len(F): return best
    near = np.abs(1000 * F[:, 1:2] * T / s["D"] - 1) <= s["dD"]
    for od in ((0, 1), (1, 0)):
        X = np.zeros(near.shape)
        for h, a in zip(H, od): g = 1000 * F[:, 5 + 8 * a][:, None] * T; x = 1000 * F[:, 6 + 8 * a + sm][:, None] * T; d = x - h["x"] if two else np.maximum(0, np.maximum(x, 0) - max(0, h["x"])); X = X + d ** 2 / (h["e"] ** 2 + 400) + (g - h["s"]) ** 2 / (h["es"] ** 2 + (.2 * h["s"]) ** 2)
        X = np.where(near, X, 9e9); i, j = np.unravel_index(X.argmin(), X.shape)
        if X[i, j] < best[0]: best = (float(X[i, j]), (o["name"], [(round(1000 * float(F[i, 5 + 8 * a] * T[0, j])), round(1000 * float(F[i, 6 + 8 * a + sm] * T[0, j]))) for _, a in zip(H, od)]))
    return best
def count(R, sm=1, two=True): w = {c: min((fit(o, s, sm, two) for o in R), key=lambda z: z[0]) for c, s in DT.items()}; return sum(z[0] for z in w.values()), w
if __name__ == "__main__":
    C, B = G.load(), G.load("bodies"); bad = [o["name"] for o in C + B if o["mom"] > .01 and o["F"][-1, 21] > .99]; C = [o for o in C if o["name"] not in bad]; B = [o for o in B if o["name"] not in bad]; nu = sum(len(d["halves"]) for d in DT.values()); x1 = count(C, two=False)[0]; X0 = json.load(open(G.HERE + "/cxc3_grade.json"))["X"]; P("%s the page's one-sided count comes back: %.2f (grade: %.2f)" % ("PASS" if abs(x1 - X0) < .01 else "FAIL", x1, X0))
    P("lens peak on both sides, %d halves. SHUT from X %.1f, CANNOT TELL from %.1f" % (nu, chi2.isf(5.733e-7, nu), chi2.isf(2.7e-3, nu)))
    for lab, S in (("clock, all start speeds", C), ("clock, start speeds up to 2.2", [o for o in C if o["vf"] < 2.3]), ("clock, start speeds up to 1.5", [o for o in C if o["vf"] < 1.6]), ("bodies that pass, all (up to 2.2)", B), ("bodies that pass, up to 1.5", [o for o in B if o["vf"] < 1.6])):
        r = []
        for sm in (1, 0, 2): X, w = count(S, sm); r.append("%.1f, %.1f errors, %s" % (X, G.err(X, nu), G.word(X, nu)) if X < 9e8 else "a cluster has no scene"); w1 = w if sm == 1 else w1
        P("   %-34s maps of 100 kpc: %s; of 50: %s; of 150: %s" % (lab, *r)); P("        by cluster: " + "; ".join("%s %.1f" % (c, z[0]) if z[0] < 9e8 else c + " no scene" for c, z in w1.items()))
    for R in sorted({o["R"] for o in C}): r = [count([o for o in C if o["R"] == R and o["vf"] < v])[0] for v in (9, 2.3)]; P("   clock of one size, R %.1f: all speeds %.1f (%.1f errors), up to 2.2 %s" % (R, r[0], G.err(r[0], nu), "%.1f (%.1f errors)" % (r[1], G.err(r[1], nu)) if r[1] < 9e8 else "no scene for one cluster"))
    for R in sorted({o["R"] for o in B}): x = count([o for o in B if o["R"] == R])[0]; P("   bodies of one size, R %.1f: up to 2.2 %s" % (R, "%.1f (%.1f errors)" % (x, G.err(x, nu)) if x < 9e8 else "no scene for one cluster"))
    P("CXC3; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(G.HERE + "/cxc3_twosided.out", "w").write("\n".join(LG) + "\n")
