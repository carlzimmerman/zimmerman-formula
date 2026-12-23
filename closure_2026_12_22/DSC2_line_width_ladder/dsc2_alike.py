#!/usr/bin/env python3
"""DSC2, after addendum A1 and not in its rules: how alike would the halos of discs have to be? C (line + spread) as the halo-to-halo scatter is turned down, for the four recipes and for a FREE halo:
halo mass = any power law of ordinary mass (two free numbers), concentration free within 0.10 dex.   python3 -B dsc2_alike.py free|recipes
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys; sys.dont_write_bytecode = True
import dsc2_spread as Z, numpy as np
X, D, P, ES = Z.X, Z.D, Z.P, Z.ES; S = P.Out(); FS = (0.0, 0.25, 0.5, 0.75, 1.0)
class Free(X.Fit):
    """the counted halo with its mass table shifted and tilted at will: two free numbers, solved by repeated linear steps"""
    def __init__(s, t, a=0.0, b=0.0):
        mb = np.log10(10 ** t["ms"] + 10 ** t["mg"]) - 10.5; sh = X.EMS ** 2 * X.crowd(t["ms"]); s.t, s.model = t, "count"; s.idx, m = X.steps(t); s.mb = np.array([np.median(m[j]) for j in s.idx]); f = lambda a_=0.0, b_=0.0, dc=0.0, **k: X.fore(t, "count", None, shift=sh, dm=a + a_ + (b + b_) * mb, dc=dc, **k); s.f = f(); h = 0.02
        pri = dict(s=0.10, sm=0.03, g=0.04, D_=0.02, dc=0.10, a_=3.0, b_=3.0); s.keys = list(pri); d = [(f(**{k: h}) - f(**{k: -h})) / (2 * h) * v for k, v in pri.items()]; Lc = np.linalg.cholesky(np.array(X.W0["cov"])); d += [-(Lc[0, i] + Lc[1, i] * t["x"]) for i in (0, 1)]; s.keys += ["w0", "w1"]; s.gal = np.stack(d, 1); s.Z = np.stack([[np.median(q[j]) for j in s.idx] for q in d], 1); s.a, s.b, s.dm = a, b, a + b * mb
def free(t, e):
    X.EMS = e; a = b = 0.0; best = None
    for _ in range(4):
        F = Free(t, a, b); r = F(t["v"]); r["c2"] = r["c2"] - r["pulls"]["a_"] ** 2 - r["pulls"]["b_"] ** 2
        if best is None or r["c2"] < best[1]["c2"]: best = (F, r)
        a += float(np.clip(3 * r["pulls"]["a_"], -0.3, 0.3)); b += float(np.clip(3 * r["pulls"]["b_"], -0.3, 0.3))
    return best
def spread(t, model, F, e, f, rng, extra=0.0):
    """smallest spread with the recipe's halo-to-halo scatter times f (concentration scatter 0.11 kept)"""
    o = Z.STD; key = ("behroozi" if model == "behroozi" else "moster", False); keep = Z.WD[key]; Z.WD[key] = (keep[0], keep[1] * f); y = []
    hold = D.fore
    if model == "free": D.fore = lambda T, m, a0, dm=0.0, **k: hold(T, "count", a0, dm=dm + extra, **k)
    try: y = np.stack([Z.draw(t, "count" if model == "free" else model, None, e, rng, o) - F.f for _ in range(Z.K)])
    finally: D.fore = hold; Z.WD[key] = keep
    return np.array([1.4826 * np.median(abs(y[:, j] - np.median(y[:, j]))) for j in F.idx])
t = Z.ready(); Z.curve(t["ms"]); x, q = Z.WD["moster", False]; S("halo-to-halo scatter of the full recipe (Moster 0.15 dex) at star mass 10^9, 10^10, 10^10.5, 10^11: " + ", ".join(f"{np.std(q[int(np.argmin(abs(x - m)))]):.2f}" for m in (9, 10, 10.5, 11)) + " dex; Behroozi: " + ", ".join(f"{np.std(Z.WD['behroozi', False][1][int(np.argmin(abs(x - m)))]):.2f}" for m in (9, 10, 10.5, 11)))
for ft, a in P.A0.items(): B = Z.Both(t, "law", a, Z.STD); S(f"  the law [{ft}]: C = {B(t['v'])['C']:.1f}")
G = {}
for m in (("free",) if sys.argv[1] == "free" else X.FAIR):
    pick = []
    for e in ES: X.EMS = e; pick.append(free(t, e) if m == "free" else (lambda F: (F, F(t["v"])))(X.Fit(t, m, None)))
    n = np.array([len(j) for j in pick[0][0].idx])
    for f in FS:
        c = []
        for e, (F, r) in zip(ES, pick): s = spread(t, m, F, e, f, np.random.default_rng(5), F.dm if m == "free" else 0.0); c.append((r["c2"] + float((np.maximum(0, (s - r["sd"]) / np.hypot(1.17 * r["sd"] / np.sqrt(n), 0.003)) ** 2).sum()), e, r["c2"], F))
        b = min(c, key=lambda u: u[0]); S(f"  {m:9s} scatter x {f:.2f}: C = {b[0]:6.1f} (line {b[2]:.1f}), star-mass error {b[1]:.2f}" + (f"; halo mass at ordinary mass 10^10.5 shifted {b[3].a:+.2f} dex, slope changed by {b[3].b:+.2f}" if m == "free" else ""))
open(f"{X.HERE}/dsc2_alike_{sys.argv[1]}.out", "w").write("\n".join(S.L) + "\nAfter the fact. Adopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
