"""Step 15: (a) do the samples agree with each other, near and far hosts too; (b) how often would each world give each word; (c) how many red galaxies are lone, real against simulated."""
import sys
sys.argv = ["s15"]
import s10_words as W
from lib import *
from sample import pick, raw
from scipy.stats import chi2
P = W.P = Log("s15_more")
M = W.load("main")
W.MAIN = M
ft = "canonical"
S = {n: W.cov(M, n, ft, "main") for n in "BCAD"}
y = {n: M["%s_%s_p" % (n, ft)] for n in "BCAD"}
for names in ("BC", "BCD", "AC", "AB", "BCAD"):
    I = {n: np.linalg.inv(S[n]) for n in names}
    m = np.linalg.solve(sum(I.values()), sum(I[n] @ y[n] for n in names))
    c = sum((y[n] - m) @ I[n] @ (y[n] - m) for n in names)
    P("one common line (free level and slope) through %-4s canonical: level %.2f, slope %+.2f +- %.2f, chi2 %.1f for %d (p %.3f)" % (names, np.exp(m[0]), m[1], np.linalg.inv(sum(I.values()))[1, 1]**.5, c, 2*len(names) - 2, chi2.sf(c, 2*len(names) - 2)))
d, v = [], []
for n in "BAC":
    f = "BC" if n != "A" else "A"
    lo, hi = (np.load(os.path.join(CACHE, "row_%s_%s.npz" % (r, f))) for r in ("zlow", "zhigh"))
    a, b = hi["%s_%s_p" % (n, ft)] - lo["%s_%s_p" % (n, ft)], np.hypot(hi["%s_%s_bt" % (n, ft)].std(0), lo["%s_%s_bt" % (n, ft)].std(0))
    sm = ""
    if n != "A":
        q = hi["%s_%s_n1" % (n, ft)] - lo["%s_%s_n1" % (n, ft)]
        sm = " (simulated, 0.1 dex: %+.2f, %+.2f)" % tuple(q)
    else:
        d.append(a[0]); v.append(b[0]**2)
    if n == "B":
        d.append(a[0]); v.append(b[0]**2)
    P("far less near half of %s: ln level %+.2f +- %.2f, slope %+.2f +- %.2f%s" % (n, a[0], b[0], a[1], b[1], sm))
d, v = np.array(d), np.array(v)
P("   A and B together: ln level far less near %+.2f +- %.2f" % ((d/v).sum()/(1/v).sum(), (1/v).sum()**-.5))
# (b)
L = W.seeds()
N = dict(L)
r1 = np.load(os.path.join(CACHE, "rich_n1.npz"))
import s9_real as R
for vv, sd in (("n0", ("n0", "s0a", "s0b")), ("n1", ("n1", "s1a", "s1b"))):
    L[("D", ft, vv)] = np.mean([R.sim("D", ft, {}, k) for k in sd], 0)
rng = np.random.default_rng(3)
sl1 = {n: np.load(os.path.join(CACHE, "simline_n1.npz"))["%s_%s" % (n, ft)][:2] for n in "BC"}
rw = {n: r1["line_%s_%s_b" % (n, ft)] - sl1[n] + L[(n, ft, "n1")] for n in "BC"}
rw["D"] = L[("D", ft, "n1")] + rw["B"] - L[("B", ft, "n1")]
P("simulated line with 0.1 dex and real companion numbers: ", {n: "level %.2f slope %+.2f" % (np.exp(x[0]), x[1]) for n, x in rw.items()})
show = W.judge
W.P = lambda *a: None
for names in ("BC", "BCD"):
    for world, tr in (("law, level 0.76", {n: np.array([np.log(.76), 0.]) for n in names}), ("halos, 0", {n: L[(n, ft, "n0")] for n in names}), ("halos, 0.1 dex", {n: L[(n, ft, "n1")] for n in names}), ("halos, 0.1 dex, real companion numbers", rw)):
        w = {}
        for _ in range(1500):
            a_, b_ = rng.normal()*.15*(world[0] == "h"), rng.normal()*.20
            q = dict(M)
            for n in names:
                q["%s_%s_p" % (n, ft)] = rng.multivariate_normal(tr[n], S[n]) + np.array([a_, b_])
            k = W.judge(q, ft, "main", names, lines=L, show=False)[0]
            w[k] = w.get(k, 0) + 1/1500
        P("%s, world = %s:" % (names, world), ", ".join("%s %.0f per cent" % (k, 100*x) for k, x in sorted(w.items(), key=lambda t: -t[1])))
# (c)
D = np.load(os.path.join(CACHE, "desi.npz"))
qd = np.load(os.path.join(CACHE, "depth.npz"))
g = np.load(os.path.join(CACHE, "um.npy")).astype("f8")
import s7_sim as T
lm = T.scale(g[:, 6])
red = g[:, 8] - g[:, 6] < -11
hs = np.load(os.path.join(CACHE, "sim_n0.npz"))["hosts_B"]
h = raw("desi")[0]
e = np.array([10.3, 10.6, 10.9, 11.1, 11.3, 11.5, 11.8])
lim = np.interp(h["z"], qd["zc"], qd["desi"][:, 1])
ok = (h["z"] > .02) & (h["z"] < .16) & (lim < h["lm"] - 1)
lone = ok & (h["mx"] < -1)
a, b = np.histogram(h["lm"][lone], e)[0], np.histogram(h["lm"][ok], e)[0]
c, f = np.histogram(hs[:, 1], e)[0], np.histogram(lm[red], e)[0]*3*.804
P("share of red galaxies that are lone by the 1.0 dex rule, by star mass: DESI", np.round(a/b, 3), "+-", np.round(np.sqrt(a)/b, 3), "| simulated", np.round(c/f, 3))
