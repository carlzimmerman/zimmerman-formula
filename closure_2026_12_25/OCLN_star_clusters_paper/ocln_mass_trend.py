"""OCLN, after the last review (no word hangs on it): do the listed speeds of near clusters rise with mass? With the mass inside the Jacobi radius they do not, with the total mass (the report's) they do. Which part of the total mass carries it, and is it still there in the middle star?
  python3 -B -W ignore ocln_mass_trend.py -> ocln_mass_trend.out
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys; H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "OCL1_do_star_clusters_follow_the_galaxy_law"))
from ocl1_lib import *
C = table(); rng = np.random.default_rng(5); cat = K * C["dist50"] / 1e3 * np.sqrt((C["s_pmRA"] ** 2 + C["s_pmDE"] ** 2) / 2); z = np.load(os.path.join(H, "ocln_points.npz")); c = np.array([np.flatnonzero((C["MassJ"] == a) & (C["r50Jpc"] == b) & (C["dist50"] == d)) for a, b, d in zip(z["M"], z["R"], z["D"])])[:, 0]
mid, own = np.full(len(cat), np.nan), np.full(len(cat), np.nan); mid[c], own[c] = (np.sqrt(z[k] / UN * z["R"] / 3) for k in ("mid", "own"))
rep = (C["Type"] == "o") & (C["dist50"] < 3000) & (abs(C["Z"]) < 150) & (C["N"] <= 250) & np.isfinite(C["MassTot"]) & np.isfinite(C["r50pc"]) & np.isfinite(cat) & (C["MassJ"] > 0) & (C["r50Jpc"] > 0); rn = np.flatnonzero(rep & (C["dist50"] < 1000)); q = np.flatnonzero(rep); l = np.log10
X = {"total mass": l(C["MassTot"]), "total radius": l(C["r50pc"]), "Jacobi mass": l(C["MassJ"]), "Jacobi radius": l(C["r50Jpc"]), "total over Jacobi mass": l(C["MassTot"] / C["MassJ"]), "distance": l(C["dist50"])}
def fit(i, s, names):
    i = i[np.isfinite(s[i])]; A = np.stack([X[n][i] for n in names] + [np.ones(len(i))], 1); y = l(s[i]); f = lambda w: np.linalg.lstsq(A[w], y[w], rcond=None)[0][:-1]; b = f(slice(None)); e = np.std([f(w) for w in rng.integers(0, len(i), (300, len(i)))], 0); return ", ".join("%s %+.2f +- %.2f" % x for x in zip(names, b, e))
for lab, i, s in (("264 near clusters, listed speed", c, cat), ("539 near ones of the report's, listed speed", rn, cat), ("its whole small sample, listed speed", q, cat), ("264, the middle star of our own list", c, mid), ("264, doubles modelled and taken out", c, own)):
    say(lab)
    for n in (["total mass"], ["Jacobi mass"], ["Jacobi mass", "total over Jacobi mass"], ["total mass", "total radius"], ["Jacobi mass", "Jacobi radius"], ["total mass", "distance"], ["total mass", "total radius", "distance"]): say("   ", fit(i, s, n))
r = C["MassTot"][c] / C["MassJ"][c]; o = np.argsort(r); say("264 clusters by share of the total mass that lies outside the Jacobi radius, in four groups: middle share, listed speed, middle star of our list, total mass, Jacobi mass")
for g in np.array_split(o, 4): say("    %.2f  %.2f  %.2f km/s  %.0f  %.0f" % (np.median(1 - 1 / r[g]), np.median(cat[c][g]), np.median(mid[c][g]), np.median(C["MassTot"][c][g]), np.median(C["MassJ"][c][g])))
open(os.path.join(H, "ocln_mass_trend.out"), "w").write("\n".join(OUT) + "\n")
