#!/usr/bin/env python3
"""KMP1B, written after the second program handed back: (1) row r13 in the units of the main row; (2) the line-shape objection and a disc's own entry, asked of KMP1's own program.
python3 -B b_samples.py first (makes scratch/), then python3 -B compare.py   After the fact; changes no word by itself.
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os
sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(HERE, "..", "KMP1_kappa_as_a_gauge")]
import b_lib as L, kmp1 as K, numpy as np
from scipy.spatial import cKDTree
say, L10 = K.Out(), np.log10
say("1. Second program: what would r13 read if the main slope were exactly true on the same discs?")
big = L.Big()
for ft, a0 in L.A0.items():
    P = [L.Prep(L.load(k), k, a0, big) for k in "FA"]; o = []
    for p in P:
        u = p.use; y2 = L10(p.n + .5 / p.Nm); m = p.slope(boot=False); s = p.slope(y=y2, boot=False)
        o.append((m.q(), s.q(), s.q(m.q() * (p.S / p.s * p.y)[u])))
    for lab, (a, b, c) in zip(("FASHI", "ALFALFA"), o): say(f"  [{ft}] {lab:7s} main {a:+.4f}; r13 read {b:+.4f}, expected from the main slope {c:+.4f}; r13 is {b / c:.2f} of it")

say("2. KMP1's own program: line shape W20/W50 (and its square) taken out too; a disc's own 2MRS entry left out")
a = np.genfromtxt(K.M2, delimiter=",", names=True); l, b = np.radians(264.02), np.radians(48.25)
c = 369.8 * K.GAL.T @ np.array([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)])
n2 = K.unit(a["RAJ2000"], a["DEJ2000"]); D2 = (a["cz"] + n2 @ c) / 70
k = (D2 > 5) & (D2 < 140) & (a["Ktmag"] - 5 * L10(np.maximum(D2, .1) * 1e5) < -24); n2, D2 = n2[k], D2[k]; T2 = cKDTree(n2 * D2[:, None])
def number(t, use, own):
    q = T2.query_ball_point(t["pos"], 8); N = np.array([len(x) for x in q], float)
    if not own:
        for i, x in enumerate(q):
            if x: N[i] -= np.any((np.linalg.norm(n2[x] - t["n"][i], axis=1) < 2 * np.sin(np.radians(1 / 60) / 2)) & (abs(D2[x] - t["D"][i]) < 8))
    return L10(1 + N / np.maximum(np.polyval(np.polyfit(t["D"][use], N[use], 2), t["D"]), .1))
def slope(m, y, use, extra=()):
    N = np.hstack([m.N, m.S[:, None]] + [e[:, None] for e in extra])[use] / m.sd[use][:, None]; N = N[:, abs(N).sum(0) > 0]
    fit = lambda v: v - N @ np.linalg.lstsq(N, v, rcond=None)[0]; Z, u = fit((m.a * y)[use]), fit(m.u[use])
    g = np.unique(np.floor(m.t["pos"][use] / 40).astype(int), axis=0, return_inverse=True)[1].ravel(); hi, lo = np.bincount(g, Z * u), np.bincount(g, Z * Z)
    w = np.random.default_rng(5301).multinomial(len(hi), np.ones(len(hi)) / len(hi), 1000); return hi.sum() / lo.sum(), ((w @ hi) / (w @ lo)).std()
for ft in K.A0:
    R = {}
    for src, t, T in (("FASHI", K.discs(), dict(np.load(K.A.B.OUT))), ("ALFALFA", K.discs("alfalfa"), K.X.T0)):
        m = K.Map(t, ft); use = (t["D"] > 20) & (t["D"] < 120); key = {(round(float(r), 5), round(float(d), 5)): j for j, (r, d) in enumerate(zip(T["ra"], T["dec"]))}
        j = np.array([key[(round(float(r), 5), round(float(d), 5))] for r, d in zip(t["ra"], t["dec"])]); s = L10(T["W20"][j] / T["W"][j]); bad = ~np.isfinite(s); s[bad] = np.median(s[~bad]); s = np.clip(s, *np.percentile(s, (.5, 99.5))); s = (s - s.mean()) / s.std()
        R[src] = [slope(m, number(t, use, True), use), slope(m, number(t, use, False), use), slope(m, number(t, use, False), use, (s, s * s))]
    for i, lab in enumerate(("as KMP1 counted", "own entry left out", "own entry left out, line shape out too")):
        p, q = R["FASHI"][i], R["ALFALFA"][i]; w = np.array([p[1] ** -2, q[1] ** -2]); say(f"  [{ft}] {lab:40s} FASHI {p[0]:+.3f} +- {p[1]:.3f}  ALFALFA {q[0]:+.3f} +- {q[1]:.3f}  both {(w @ [p[0], q[0]]) / w.sum():+.3f} +- {w.sum() ** -.5:.3f}")
open(os.path.join(HERE, "compare.out"), "w").write("\n".join(say.L) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
