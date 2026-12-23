"""ALFALFA repeat: other telescope, SDSS g-i colour (not the colour that made the star masses). After the fact, one program."""
import sys, os; sys.dont_write_bytecode = True
UP = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for d in ("GSH1_gas_share_of_equal_discs", "DSC2_line_width_ladder", "DSC1_disc_ladder_fair_halos", "APF1_apertif_fresh_outer_speeds"): sys.path.insert(0, os.path.join(UP, d))
import gsh1 as S, numpy as np
L10 = np.log10; rng = np.random.default_rng(6); t = S.sample(alfalfa=True); T = S.X.T0; key = {}
for n, (a, b) in enumerate(zip(T["msS"], T["mhi"] + S.HE)):
    if a == a: key[(round(float(a), 6), round(float(b), 6))] = n
j = np.array([key.get((round(float(a), 6), round(float(b), 6)), -1) for a, b in zip(t["ms"], t["mg"])])
D = T["D"][j]; Re = T["a50"][j] * D * 1e3 / 206265; gi = T["gi"][j]
k = (j >= 0) & np.isfinite(Re) & (Re > .3) & (Re < 40) & np.isfinite(gi) & (gi > -.3) & (gi < 2)
print("ALFALFA", len(j), "found", (j >= 0).sum(), "used", k.sum(), flush=True)
mb, x, c1, Re = t["mb"][k], t["x"][k], gi[k], Re[k]; lR = L10(Re); hs = Re / 1.678
hg = .55 * 10 ** (0.506 * (t["mg"][k] - S.HE) - 3.293) / 2 / 1.678; s, g = 10 ** t["ms"][k], 10 ** t["mg"][k]
r = np.geomspace(.05, 80, 90); f = lambda h: 1 - (1 + r[None] / h[:, None]) * np.exp(-r[None] / h[:, None])
M = s[:, None] * f(hs) + g[:, None] * f(hg); M /= M[:, -1:]; hm = L10(r[(M >= .5).argmax(1)]); n = len(mb)
def fit(y, cols, w0=None):
    b = np.floor((mb - 9) / .25).astype(int); w0 = np.ones(n) if w0 is None else w0; w = w0.copy()
    for _ in range(20):
        c = np.maximum(np.bincount(b, w), 1e-12); q = lambda a: a - (np.bincount(b, w * a) / c)[b]
        A = np.stack([q(z) for z in (*cols, mb)], 1); yy = q(y); p = np.linalg.solve((A.T * w) @ A, (A.T * w) @ yy)
        e = yy - A @ p; sc = 1.4826 * np.median(abs(e)); w = w0 * np.minimum(1, 1.5 * sc / np.maximum(abs(e), 1e-9))
    return p[:len(cols)]
C = {"gas share alone": (x,), "+ star size": (x, lR), "+ colour g-i": (x, c1), "+ star size + colour": (x, lR, c1), "+ half-mass size + colour": (x, hm, c1)}
boot = [np.bincount(rng.integers(0, n, n), minlength=n).astype(float) for _ in range(30)]
for nm, mod, a0 in (("LAW canonical", "law", S.P.A0["canonical"]), ("LAW alt", "law", S.P.A0["alt"]), ("MOSTER", "moster", None)):
    y = (t["v"] - S.fore(t, mod, a0))[k]; a, b = t["sl"]; null = {c: [] for c in C}
    for _ in range(8):
        m = dict(t); N = len(a); m["ms"] = t["ms"] + .0144 * a + .12 * rng.normal(size=N); m["mg"] = t["mg"] + t["eg"] ** 2 * b + t["eg"] * rng.normal(size=N); m["sl"] = (np.zeros(N),) * 2
        yy = (S.fore(m, mod, a0, e=1e-6) + rng.normal(0, .08, N) - S.fore(t, mod, a0))[k]
        for c in C: null[c].append(fit(yy, C[c]))
    print("---", nm)
    for c in C:
        p = fit(y, C[c]) - np.mean(null[c], 0); er = np.std([fit(y, C[c], w) for w in boot], 0)
        print(f"  {c:28s} gas share {p[0]:+.3f} +- {er[0]:.3f}  others " + " ".join(f"{u:+.3f}({v:.3f})" for u, v in zip(p[1:], er[1:])), flush=True)
