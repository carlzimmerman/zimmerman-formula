#!/usr/bin/env python3
"""KMP1, after the fact: can the link with crowding be broken? Changes no word.
python3 -B kmp1_after.py canonical|alt
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os
sys.dont_write_bytecode = True
import kmp1 as K, numpy as np
from scipy.spatial import cKDTree
A, P, X, L10 = K.A, K.P, K.X, np.log10
ft = sys.argv[1]
say, R, rng = K.Out(), {}, np.random.default_rng(5201)
a = np.genfromtxt(K.M2, delimiter=",", names=True)
l, b = np.radians(264.02), np.radians(48.25)
c = 369.8 * K.GAL.T @ np.array([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)])
n2 = K.unit(a["RAJ2000"], a["DEJ2000"]); D2 = (a["cz"] + n2 @ c) / 70
MK = a["Ktmag"] - 5 * L10(np.maximum(D2, .1) * 1e5)
k = (D2 > 5) & (D2 < 140) & (MK < -24)
POS, LK = n2[k] * D2[k][:, None], 10 ** (-.4 * (MK[k] - 3.28)); TREE = cKDTree(POS)


def number(pos, D, use, r=8):
    N = np.array([len(q) for q in TREE.query_ball_point(pos, r)], float)
    return N, N / np.maximum(np.polyval(np.polyfit(D[use], N[use], 2), D), .1)


def slope(m, x, use, extra=None, draws=300):
    """slope of the reading on x; error from redrawing cubes of 40 Mpc, so that neighbours count together"""
    Z = (m.a * x)[use]
    N = [m.N, m.S[:, None]] + ([m.S[:, None] * e[:, None] for e in extra[1]] + [e[:, None] for e in extra[0]] if extra else [])
    N = np.hstack(N)[use] / m.sd[use][:, None]; N = N[:, abs(N).sum(0) > 0]
    fit = lambda v: v - N @ np.linalg.lstsq(N, v, rcond=None)[0]
    Z, u = fit(Z), fit(m.u[use])
    g = np.unique(np.floor(m.t["pos"][use] / 40).astype(int), axis=0, return_inverse=True)[1].ravel()
    top, low = np.bincount(g, Z * u), np.bincount(g, Z * Z)
    w = rng.multinomial(len(top), np.ones(len(top)) / len(top), draws)
    q = top.sum() / low.sum()
    return float(q), float(((w @ top) / (w @ low)).std()), len(top)


def sdss(mass):
    """ALFALFA's discs with SDSS star masses, made from other pictures and by another recipe"""
    T, KT = X.T0, K.B2.tilt; t = X.table(mass=mass, mmin=9, mmax=11.5); i, i2 = KT(T["ba"]), KT(T["sba"])
    used = set(K.json.load(open(os.path.join(K.HERE, "..", "DSC2_line_width_ladder", "used_in_width.json"))))
    q = ((T["code"] == 1) & (T["snr"] * np.sqrt(T["W"] / 200) >= 12) & (T["D"] > 15) & (i >= 45) & (i <= 80) & (abs(i - i2) < 8) & (T["eW"] < .2 * T["W"])
         & np.isfinite(T["msS"]) & np.isfinite(T[mass]) & (T["mhi"] > 7) & np.array([n not in used for n in T["n"]]))
    mb = L10(10 ** T[mass] + 10 ** (T["mhi"] + K.math.log10(1.33))); q &= (mb >= 9) & (mb < 11.5); assert np.allclose(t["ms"], T[mass][q])
    t.update(eg=np.full(len(t["ms"]), .06), xw=t["x"], p1=X.W0["p1"], mb=mb[q], inc=i[q], D=T["D"][q], ra=T["ra"][q], dec=T["dec"][q])
    t["x"] = t["mg"] - t["ms"] - A.mid(np.clip(t["mb"], 8.5, 11.5)); t["n"] = K.unit(t["ra"], t["dec"]); t["pos"] = t["n"] * t["D"][:, None]; t["north"] = t["dec"] > 32.375
    return t


def colour(src, t):
    if src == "FASHI":
        T = dict(np.load(A.B.OUT)); key = {(round(float(r), 5), round(float(d), 5)): j for j, (r, d) in enumerate(zip(T["ra"], T["dec"]))}; g = T["gr"]
    else:
        T = X.T0; key = {(round(float(r), 5), round(float(d), 5)): j for j, (r, d) in enumerate(zip(T["ra"], T["dec"]))}; g = T["gi"]
    g = np.array([g[key[(round(float(r), 5), round(float(d), 5))]] for r, d in zip(t["ra"], t["dec"])]); g = np.where(np.isfinite(g), g, np.nanmedian(g)); g = np.clip(g, *np.percentile(g, (1, 99)))
    return (g - g.mean()) / g.std()


nu = lambda y: .5 + np.sqrt(.25 + 1 / np.maximum(y, 1e-12)); MU, WT = np.polynomial.legendre.leggauss(16)
def angle(e):
    def f(b, r, a0):
        y = np.asarray(b, float) / r / a0; g = np.zeros(np.shape(y))
        for u, w in zip(MU, WT): t = np.sqrt(y * y + e * e + 2 * y * e * u); g = g + .5 * w * nu(t) * (y + e * u)
        return np.sqrt(np.maximum(g, 1e-12) * r * a0)
    return f


def pull(t, a0):
    """Newtonian pull of the seen big galaxies (stars 0.6 of K light, doubled for the fainter ones and gas) within 60 Mpc, over a0"""
    o = np.zeros(len(t["pos"]))
    for i, q in enumerate(TREE.query_ball_point(t["pos"], 60)):
        d = POS[q] - t["pos"][i]; r = np.linalg.norm(d, axis=1); j = r > .5
        o[i] = np.linalg.norm((1.2 * LK[q][j] / np.maximum(r[j], 1) ** 3) @ d[j]) if j.any() else 0
    return P.G * o * 1e-6 / a0


S = {}
for src, t in (("FASHI", K.discs()), ("ALFALFA", K.discs("alfalfa"))):
    m = K.Map(t, ft); use = (t["D"] > 20) & (t["D"] < 120); N, x = number(t["pos"], t["D"], use); y = L10(1 + x); S[src] = (t, m, use, N, x, y)
    def row(lab, *q): z = slope(m, *q); R[f"{src}|{lab}"] = z; say(f"[{ft}] {src:7s} {lab:52s} {z[0]:+.3f} +- {z[1]:.3f} ({z[0] / z[1]:+.1f})"); return z
    row("as counted, errors by cubes of 40 Mpc", y, use)
    for lo, hi in ((20, 60), (60, 90), (90, 120)): row(f"  {lo} to {hi} Mpc", y, use & (t["D"] >= lo) & (t["D"] < hi))
    for s in (-25, 25): row(f"  PLACEBO number at the same place on the sky, {s:+d} Mpc", L10(1 + number(t["n"] * (t["D"] + s)[:, None], np.clip(t["D"] + s, 1, 140), use & (t["D"] + s > 5) & (t["D"] + s < 132))[1]), use & (t["D"] + s > 10) & (t["D"] + s < 132))
    for r in (4, 16): row(f"  number within {r} Mpc", L10(1 + number(t["pos"], t["D"], use, r)[1]), use)
    row("  the most crowded tenth left out", y, use & (x < np.quantile(x[use], .9)))
    for lab, q in (("lighter half", t["mb"] < np.median(t["mb"][use])), ("heavier half", t["mb"] >= np.median(t["mb"][use])), ("gas-poor half", t["x"] < 0), ("gas-rich half", t["x"] >= 0)): row("  " + lab, y, use & q)
    g = colour(src, t); row("  colour and its square taken out too", y, use, ([g, g * g], []))
    r = m.u / m.a; qs = np.quantile(x[use], (0, .2, .4, .6, .8, .95, 1)); o = []
    for lo, hi in zip(qs[:-1], qs[1:]):
        j = use & (x >= lo) & (x <= hi); w = m.a[j] ** 2; o.append((float(np.median(N[j])), int(j.sum()), float(w @ r[j] / w.sum()), float(1.25 / np.sqrt(w.sum()))))
    s0 = sum(q[2] * q[1] for q in o) / sum(q[1] for q in o); say(f"[{ft}] {src:7s}   reading by number of big neighbours (against the mean): " + "; ".join(f"{q[0]:.0f}: {100 * (10 ** (q[2] - s0) - 1):+.0f} +- {230 * q[3]:.0f} per cent ({q[1]} discs)" for q in o))
    e = pull(t, P.A0[ft]); plain = P.law; f0 = A.fore(t, "law", P.A0[ft])
    for k_ in (1, 3):
        P.law = angle(e * k_); f1 = A.fore(t, "law", P.A0[ft]); P.law = plain; keep = m.u; m.u = (f1 - f0) / m.sd; z = slope(m, y, use); m.u = keep
        say(f"[{ft}] {src:7s}   the law's own outside pull{' three times as strong' if k_ > 1 else ''} (middle e {k_ * np.median(e[use]):.4f}, top tenth {k_ * np.quantile(e[use], .9):.4f}) would give a slope of {z[0]:+.4f}")
for mass in ("msM", "msT"):
    t = sdss(mass); m = K.Map(t, ft); use = (t["D"] > 20) & (t["D"] < 120); x = number(t["pos"], t["D"], use)[1]; z = slope(m, L10(1 + x), use); R[f"ALFALFA|{mass}"] = z; say(f"[{ft}] ALFALFA with SDSS star masses ({'McGaugh' if mass == 'msM' else 'Taylor'}), {int(use.sum())} discs {z[0]:+.3f} +- {z[1]:.3f} ({z[0] / z[1]:+.1f})")
p, q = R["FASHI|as counted, errors by cubes of 40 Mpc"], R["ALFALFA|as counted, errors by cubes of 40 Mpc"]; w = np.array([p[1] ** -2, q[1] ** -2]); say(f"[{ft}] both telescopes: {(w @ [p[0], q[0]]) / w.sum():+.3f} +- {w.sum() ** -.5:.3f}")
say.save(R, "kmp1_after_" + ft)
