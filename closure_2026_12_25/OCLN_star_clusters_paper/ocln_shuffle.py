"""OCLN, after the readings (no word hangs on it): how much of the report's plot is built in? Its own cuts, its own formulas, the catalogue's speeds; then the same speeds dealt out at random among the clusters, and one speed for all.
g_obs = 3 s^2 / R and g_bar = G M / (2 R^2) share R, so one common speed already gives slope 1/2 at fixed mass, the slope of the relation at weak pull.
  python3 -B -W ignore ocln_shuffle.py -> ocln_shuffle.out
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys; H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "OCL1_do_star_clusters_follow_the_galaxy_law"))
from ocl1_lib import *
C = table(); D = C["dist50"]; t = (C["Type"] == "o") & (D < 3000) & (abs(C["Z"]) < 150) & (C["N"] <= 250) & (C["MassJ"] > 0) & (C["r50Jpc"] > 0); M, R, D = C["MassJ"][t], C["r50Jpc"][t], D[t]; s = K * D / 1e3 * np.sqrt((C["s_pmRA"][t] ** 2 + C["s_pmDE"][t] ** 2) / 2)
z = np.load(os.path.join(H, "ocln_points.npz")); gd = 1.2e-10; rar = lambda gn: gn / (1 - np.exp(-np.sqrt(gn / gd))); rng = np.random.default_rng(3)
def one(gb, go):
    x, y = np.log10(gb), np.log10(go); d = y - np.log10(rar(gb)); return np.median(d), 1.4826 * np.median(abs(d - np.median(d))), np.polyfit(x, y, 1)[0], np.corrcoef(x, y)[0, 1]
def show(name, gb, R, s, own=False):
    go = lambda v: 3 * v ** 2 / R * UN; f = lambda q: "middle %+.3f dex, scatter %.2f dex, slope %.2f, correlation %.2f" % tuple(q); say(name, f"({len(s)} clusters)"); say("   speeds as they are            ", f(one(gb, go(s)))); q = np.array([one(gb, go(rng.permutation(s))) for _ in range(500)])
    say("   dealt out at random, mean of 500", f(q.mean(0)), "| spread over the 500 " + " ".join(f"{x:.3f}" for x in q.std(0))); say("   one speed for all, the middle one", f(one(gb, go(np.full(len(s), np.median(s)))))); say("   the relation itself: slope %.2f" % np.polyfit(np.log10(gb), np.log10(rar(gb)), 1)[0])
    l = np.log10(s); say("   log speed against log mass alone: slope %+.2f; against log(mass) and log(size): %+.2f %+.2f (the relation asks for +0.25 and 0)" % (np.polyfit(np.log10(M_), l, 1)[0], *np.linalg.lstsq(np.stack([np.log10(M_), np.log10(R), np.ones(len(R))], 1), l, rcond=None)[0][:2]))
M_ = M; show("the report's small clusters, the catalogue's speeds", GN * M / (2 * R ** 2) * UN, R, s)
gb = GN * M / (2 * R ** 2) * UN; go = lambda v: 3 * v ** 2 / R * UN; o_ = np.argsort(D); q = []
for _ in range(500): v = s.copy(); [v.__setitem__(b, rng.permutation(s[b])) for b in np.array_split(o_, 30)]; q.append(one(gb, go(v)))
q = np.array(q); say("   dealt out only among clusters at the same distance (30 slices): middle %+.3f dex, scatter %.2f dex, slope %.2f, correlation %.2f" % tuple(q.mean(0)))
X = np.stack([np.log10(M), np.log10(R), np.log10(D), np.ones(len(R))], 1); say("   log speed against log(mass), log(size), log(distance): %+.2f %+.2f %+.2f" % tuple(np.linalg.lstsq(X, np.log10(s), rcond=None)[0][:3])); say("   middle distance %.0f pc" % np.median(D))
M_ = z["M"]; show("our near ones, the catalogue's speeds", z["gb"], z["R"], np.sqrt(z["cat"] * z["R"] / 3 / UN)); show("our near ones, our widths", z["gb"], z["R"], np.sqrt(z["own"] * z["R"] / 3 / UN))
open(os.path.join(H, "ocln_shuffle.out"), "w").write("\n".join(OUT) + "\n")
