"""OCLN, after the review (no word hangs on it): is it a minority of fast stars that carries the listed speed? On the report's own kind of star list, not on ours: every listed member (probability above one half, RUWE below 1.4, 12 < G < 17), both parts of the motion.
  python3 -B -W ignore ocln_fast_stars.py -> ocln_fast_stars.out
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys; H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "OCL1_do_star_clusters_follow_the_galaxy_law"))
from ocl1_lib import *; from math import erf; from scipy.optimize import brentq
gd = 1.2e-10; rar = lambda gn: gn / (1 - np.exp(-np.sqrt(gn / gd))); C, m = table(), members(); med = np.median; rng = np.random.default_rng(7)
def off(c, s): R, M = C["r50Jpc"][c], C["MassJ"][c]; return np.log10(3 * s ** 2 / R * UN / rar(GN * M / (2 * R ** 2) * UN))
def boot(x): return np.std([med(rng.choice(x, len(x))) for _ in range(400)])
def middle(v, e): q = med(np.abs(v)); f = lambda s: np.mean([erf(q / np.sqrt(2 * (s * s + 1.21 * x * x))) for x in e]) - .5; return .02 if f(.02) < 0 else brentq(f, .02, 9)
k, U = pick(m, C); o = []
for i in U: j = np.flatnonzero(k & (m["c"] == i)); vx = across(m["RA_ICRS"][j], m["DE_ICRS"][j], m["pmRA"][j], m["pmDE"][j], m["e_pmRA"][j], m["e_pmDE"][j], m["pmRApmDECor"][j], C["dist50"][i])[0]; o.append((abs(vx) < WIN).sum() >= 20)
c = U[(C["NJ"][U] <= 250) & np.array(o)]; T = {n: [] for n in ("spread", "spread less the fastest tenth of the stars", "middle star, scaled to a bell curve")}; F = []; G_ = []; g = rng
def one(vv, ee):
    """spread of both parts, errors off; the same without the fastest tenth, put back to what a bell curve would give; the middle star"""
    sp = np.sqrt(max(np.mean([np.var(v) for v in vv]) - 1.21 * np.mean([np.mean(e ** 2) for e in ee]), 1e-4)); r = np.hypot(vv[0] - med(vv[0]), vv[1] - med(vv[1])); w = r <= np.quantile(r, .9); t = -np.log(.1); cut = np.sqrt(1 - .1 * t / .9); tr = np.sqrt(max(np.mean([np.var(v[w]) for v in vv]) / cut ** 2 - 1.21 * np.mean([np.mean(e ** 2) for e in ee]), 1e-4)); mi = np.sqrt(np.mean([middle(v - med(v), e) ** 2 for v, e in zip(vv, ee)])); return sp, tr, mi
for i in c:
    j = np.flatnonzero((m["c"] == i) & (m["Gmag"] > 12) & (m["Gmag"] < 17) & (m["RUWE"] < 1.4) & (m["NSS"] == 0) & (m["Prob"] >= .5)); f = K * C["dist50"][i] / 1e3; vv = [f * m[x][j] for x in ("pmRA", "pmDE")]; ee = [f * m[x][j] for x in ("e_pmRA", "e_pmDE")]; q = one(vv, ee); [T[n].append(x) for n, x in zip(T, q)]; F.append(len(j))
    s = q[0]; G_.append(one([g.normal(0, np.hypot(s, 1.1 * e)) for e in ee], ee))   # control: a plain bell curve of the listed spread
say(f"{len(c)} small clusters, {med(F):.0f} stars in the middle one; measuring errors taken off in every row"); G_ = np.array(G_)
for n, z in zip(T, G_.T): s = np.array(T[n]); say(f"   {n:45s} {med(s):.2f} km/s, {med(off(c, s)):+.2f} +- {boot(off(c, s)):.2f} dex from the relation | the same reading of a plain bell curve with the full spread {med(z):.2f} km/s, {med(off(c, z)):+.2f}")
say("From the report's recheck list to ours, one change at a time: spread and middle star, errors off (km/s; dex from the relation)"); inn = m["inrj"] == 1; bas = (m["RUWE"] < 1.4) & (m["NSS"] == 0) & np.isfinite(m["pmRA"]); e_ = K * C["dist50"][m["c"]] / 1e3 * np.hypot(m["e_pmRA"], m["e_pmDE"]) / 2 ** .5; mag = (m["Gmag"] > 12) & (m["Gmag"] < 17) & (m["Prob"] >= .5); E, Z = [], []
for n, w, how in (("the report's recheck list, each part of the motion less its middle", bas & mag, 0), ("   only inside the Jacobi radius", bas & mag & inn, 0), ("   the motion of the cluster in space taken out, both parts (perspective)", bas & mag & inn, 1), ("   the part across only (depth)", bas & mag & inn, 2), ("   stars with errors below 0.15 km/s in place of the magnitude cut (ours)", bas & inn & (e_ < .15), 2), ("the outer stars of the recheck list, outside the Jacobi radius", bas & mag & ~inn, 0)):
    A_ = []
    for i in c:
        j = np.flatnonzero(w & (m["c"] == i)); f = K * C["dist50"][i] / 1e3
        if len(j) < 10: A_.append((np.nan, np.nan)); continue
        if how == 0: vv = [f * (m[x][j] - med(m[x][j])) for x in ("pmRA", "pmDE")]; ee = [f * m[x][j] for x in ("e_pmRA", "e_pmDE")]
        else: vx, vl, ex, el, V = across(m["RA_ICRS"][j], m["DE_ICRS"][j], m["pmRA"][j], m["pmDE"][j], m["e_pmRA"][j], m["e_pmDE"][j], m["pmRApmDECor"][j], C["dist50"][i]); vv, ee = ([vx], [ex]) if how == 2 else ([vx, vl], [ex, el])
        A_.append((np.sqrt(max(np.mean([np.var(v) for v in vv]) - 1.21 * np.mean([np.mean(e ** 2) for e in ee]), 1e-4)), np.sqrt(np.mean([middle(v, e) ** 2 for v, e in zip(vv, ee)]))))
    A_ = np.array(A_); ok = np.isfinite(A_[:, 0]); x = [off(c[ok], A_[ok, q]) for q in (0, 1)]; say(f"   {n:78s} {ok.sum()} clusters | spread {med(A_[ok, 0]):.2f}, {med(x[0]):+.2f} | middle star {med(A_[ok, 1]):.2f}, {med(x[1]):+.2f} +- {boot(x[1]):.2f}")
open(os.path.join(H, "ocln_fast_stars.out"), "w").write("\n".join(OUT) + "\n")
