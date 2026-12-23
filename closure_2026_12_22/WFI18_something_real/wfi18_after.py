"""WFI18, post hoc (written after the readings; no vote): 1. what the word hangs on; 2. mixtures in the ring pattern, and how odd the tie between one factor and lighter halos is; 3. a core against the speeds inside 150 kpc. python3 -W ignore -B wfi18_after.py -> wfi18_after.out
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing."""
import sys; sys.argv = [sys.argv[0], "none"]
from wfi18_joint import *; import wfi18_ring as Q_; from wfi18_ring import Pat, sky_cov, speeds_io, SKN, TP, PT; OUT = []; N3 = ("desi", "fresh")
def P_(s=""): print(s, flush=True); OUT.append(s)
W = {n: World(("kids", "new"), n) for n in N3}; qs = np.linspace(0, 1, 6)
P_("1. Joint fit, halo masses free, both skies' light; chi-square DESI / fresh and chances")
for lab, g in (("N 0.15, K 1.4, G 1.0 (the word's own limits)", dict(N=[0, .075, .15], K=[1., 1.2, 1.4], G=[0, .5, 1.])), ("K at most 1.2", dict(N=[0, .075, .15], K=[1., 1.1, 1.2], G=[0, .5, 1.])), ("half the gas at most", dict(N=[0, .075, .15], K=[1., 1.2, 1.4], G=[0, .25, .5])), ("noise at most 0.12", dict(N=[0, .06, .12], K=[1., 1.2, 1.4], G=[0, .5, 1.])), ("K at most 1.2, half the gas", dict(N=[0, .075, .15], K=[1., 1.1, 1.2], G=[0, .25, .5])), ("K up to 2", dict(N=[0, .075, .15], K=[1., 1.5, 2.], G=[0, .5, 1.])), ("those three and light 10 per cent low (calibration, sources)", dict(N=[.15], K=[1., 1.2, 1.4], G=[0, .5, 1.], S=[.9])), ("those three with K 1.2, half the gas, and light 10 per cent low", dict(N=[.15], K=[1., 1.1, 1.2], G=[0, .25, .5], S=[.9])), ("slip free, noise 0.15, K 1.2", dict(S=FREE["S"][::2], N=[0, .075, .15], K=[1., 1.1, 1.2]))):
    b = {n: W[n].best(True, g, qs) for n in N3}; d = 2; P_(f"   {lab}: {b['desi'][0]:.1f} / {b['fresh'][0]:.1f} (chance for 2: {chi2.sf(b['desi'][0], 2):.3f} / {chi2.sf(b['fresh'][0], 2):.3f}); " + " | ".join(" ".join(f"{k} {v:.2f}" for k, v in b[n][4].items()) for n in N3))
s = {}
for n in N3: c = np.array([min(W[n].chi(q, {"S": x, "N": .15}, True)[0] for q in qs) for x in FREE["S"]]); y = FREE["S"][c < c.min() + 1]; s[n] = (FREE["S"][c.argmin()], c.min(), np.interp(1., FREE["S"], c)); P_(f"   {n}: slip beside noise of 0.15 dex: {s[n][0]:.2f} [{y.min():.2f}, {y.max():.2f}], chi-square {c.min():.1f}, at no slip {s[n][2]:.1f}")
P_(""); P_("2. Rings, both skies, 66 numbers"); o = pickle.load(open(TP, "rb")); Ys, Cs = [], np.zeros((66, 66))
for a, n in enumerate(SKN): y, c = sky_cov(n, Sky(n)); Ys.append(y); q = slice(a * 33, a * 33 + 33); Cs[q, q] = c
Y = np.concatenate(Ys); P = Pat(o, Cs); X = lambda M: float((Y - M) @ P.Ci @ (Y - M)); at = lambda k, x: P.M[k][np.abs(P.g[k] - x).argmin()]
P_(f"   within physical limits: all the gas out {X(at('G', 1.)):.1f}, half {X(at('G', .5)):.1f}; noise 0.15 {X(at('N', .15)):.1f}; core 0.2 {X(at('C', .2)):.1f}; for comparison one factor {min(X(m) for m in P.M['S']):.1f}, lighter halos {min(X(m) for m in P.M['D']):.1f}, as simulated {X(P.T):.1f}")
ss = np.linspace(.5, 1.2, 71)
for k in ("D", "N", "G", "C", "E"):
    c = np.array([[X(x * m) for x in ss] for m in P.M[k]]); i, j = np.unravel_index(c.argmin(), c.shape); lim = {"N": .15, "G": 1., "C": .2}.get(k); t = ""
    if lim: u = P.g[k] <= lim + 1e-9; c2 = c[u]; a, b = np.unravel_index(c2.argmin(), c2.shape); t = f"; within its limit {c2.min():.1f} (factor {ss[b]:.2f}, {k} {P.g[k][u][a]:.2f})"
    P_(f"   one factor times {k}: {c.min():.1f} for 64 (factor {ss[j]:.2f}, {k} {P.g[k][i]:.2f}){t}")
g = np.random.default_rng(5)
for lab, C_ in (("errors of the reading", P.C),):
    L = np.linalg.cholesky(C_); r = {}
    for k in "SD": j = np.abs(P.g[k] - (.62 if k == "S" else .94)).argmin(); Z = P.M[k][j] + g.standard_normal((2000, 66)) @ L.T; c = P.chi(Z); r[k] = c["D"].min(1) - c["S"].min(1)
    d = min(X(m) for m in P.M["D"]) - min(X(m) for m in P.M["S"]); P_(f"   {lab}: lighter halos less one factor on the sky {d:+.1f}; truth one factor: middle {np.median(r['S']):+.1f}, at or below the sky's {np.mean(r['S'] <= d):.3f}, worse by 9 in {np.mean(r['S'] >= 9):.2f}; truth lighter halos: middle {np.median(r['D']):+.1f}, at or above the sky's {np.mean(r['D'] >= d):.3f}, worse by 9 in {np.mean(r['D'] <= -9):.2f}")
L0 = lit(("kids", "new"), 0.); sh = lambda k: f2([np.interp(k, K, L0["D"][:, i]) for i in range(3)]); P_(f"   mean log halo mass for the weights k 0.58: {sh(.58)} dex; for k 0.94: {sh(.94)}")
P_(""); P_("3. Speeds inside over outside 150 kpc, ln, sky less box, mean of the classes, and what a candidate would give")
for n in N3:
    d, e3, e1, bx = speeds_io(n); w = W[n]; z = {q: float(np.mean(d - v)) for q, v in bx.items()}; t = lambda k, x: float(np.mean(w.resp * np.log([np.interp(x, GRID[k], w.T[0][0]["Q"][k][:, i, 1]) / np.interp(x, GRID[k], w.T[0][0]["Q"][k][:, i, 2]) for i in range(3)]))); P_(f"   {n}: {z[.5]:+.3f} +- {e1:.3f} (orphans none {z[0.]:+.3f}, all {z[1.]:+.3f}); a core of 0.2 gives {t('C', .2):+.2f}, of 0.26 {t('C', .26):+.2f}; all gas out {t('G', 1.):+.3f}; edge at 0.2 {t('E', .2):+.2f}, at 0.4 {t('E', .4):+.2f}")
P_(""); P_("4. The row with DECADE's far distance bins prints a core as favoured: the rings of that same row")
Yf, Cf = sky_cov("new", farsky()); Y4 = np.concatenate([Ys[0], Yf]); C4 = Cs.copy(); C4[33:, 33:] = Cf; ri = np.arange(66) % NR
for lab, sel in (("KiDS and the far bins", None), ("the far bins alone", np.arange(66) > 32), ("KiDS and the far bins, 60 to 300 kpc", ri < IN)):
    p = Pat(o, C4, sel); c = {k: (x[0].min(), p.g[k][x[0].argmin()]) for k, x in p.chi(Y4).items()}; u = p.g["C"] <= .2 + 1e-9; P_(f"   {lab}, {int(p.sel.sum())} rings: " + ", ".join(f"{k} {v[0]:.1f} at {v[1]:.2f}" for k, v in c.items()) + f"; core of 0.2: {p.chi(Y4)['C'][0][np.abs(p.g['C'] - .2).argmin()]:.1f}")
open(os.path.join(HERE, "wfi18_after.out"), "w").write("\n".join(OUT) + "\n")
