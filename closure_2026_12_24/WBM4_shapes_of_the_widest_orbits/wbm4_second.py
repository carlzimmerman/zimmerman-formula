#!/usr/bin/env python3
"""WBM4, a second program for the orbit shapes, by the checker: own choice of fresh pairs, own vector motions, own Kepler orbits, own fit. None of the lane's code; only the catalogue columns it copied out (eb.npz) and the shared own pairs are read. After the word was read; no vote.
  python3 -B wbm4_second.py     -> wbm4_second.out (by redirect).  Information only; kappa = 1/2 FITTED; footings never pooled."""
import os
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); rng = np.random.default_rng(20261224)
BINS = [.3, 1, 2, 4.5, 11, 30]; AG = np.arange(-.6, 3.01, .1); EDGE = np.linspace(0, 90, 10); PUB = ([1.778, 5.623, 17.78], [1.30, 1.32, 1.17]); OURS = ([.6, 2.5, 8, 20], [1.40, 1.56, 1.02, .84])


def orbits(al, n, sig):
    """direction angle (0 to 90 degrees) between separation and motion at a fixed projected separation; sizes a^-1.6; noise in units of the circular speed there"""
    e = rng.random(n) ** (1 / (al + 1)) * .995; M = rng.random(n) * 2 * np.pi; E = M + e * np.sin(M)
    for _ in range(60): E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    q = np.sqrt(1 - e * e); r = np.stack([np.cos(E) - e, q * np.sin(E)]); v = np.stack([-np.sin(E), q * np.cos(E)]) / (1 - e * np.cos(E))
    w, ci = rng.random(n) * 2 * np.pi, rng.random(n) * 2 - 1; p = lambda x: np.stack([x[0] * np.cos(w) - x[1] * np.sin(w), (x[0] * np.sin(w) + x[1] * np.cos(w)) * ci])
    r, v = p(r), p(v); s = np.hypot(*r); v = v * np.sqrt(s) + rng.normal(size=(2, n)) * sig; return np.degrees(np.arccos(np.clip(abs((r * v).sum(0)) / s / np.hypot(*v), 0, 1))), s ** .6


def fit(psi, noise):
    c = np.histogram(psi, EDGE)[0]; L = []
    for al in AG:
        x, w = orbits(al, 400000, rng.choice(noise, 400000)); h = np.histogram(x, EDGE, weights=w)[0]; L.append((c * np.log(h / h.sum())).sum())
    P = np.polyfit(AG, L, 5); g = np.linspace(AG[0], AG[-1], 3601); y = np.polyval(P, g); k = np.argmax(y); inside = g[y > y[k] - .5]; h = np.histogram(orbits(g[k], 2000000, rng.choice(noise, 2000000))[0], EDGE)[0]; return g[k], (inside[-1] - inside[0]) / 2, y[k], lambda a: np.polyval(P, a)


def vector(z):
    """relative motion of star 2 along and across the pair's line, both stars' motions taken as vectors in space (no line-of-sight speed)"""
    U = []
    for n in "12":
        a, d = np.radians(z["ra" + n]), np.radians(z["dec" + n]); E = np.stack([-np.sin(a), np.cos(a), 0 * a], 1); N = np.stack([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)], 1)
        U.append((np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], 1), E * z["pmra" + n][:, None] + N * z["pmdec" + n][:, None]))
    m = U[0][0] + U[1][0]; m /= np.linalg.norm(m, axis=1)[:, None]; dr = U[1][0] - U[0][0]; dr -= m * (dr * m).sum(1)[:, None]; th = np.linalg.norm(dr, axis=1); dr /= th[:, None]
    dv = U[1][1] - U[0][1]; al = (dv * dr).sum(1); return al, (dv * np.cross(m, dr)).sum(1), th


S = np.load(os.path.join(R, "_external_data/wbm_shared/pairs.npz")); E = np.load(os.path.join(R, "_external_data/wbm4/eb.npz")); z = {k: E[k] for k in E.files}
used = np.unique(np.concatenate([S[f"{s}_main|source_id{n}"] for s in ("U", "R", "cU", "cR") for n in "12"])); d = 2000 / (z["parallax1"] + z["parallax2"]); s = z["sep_AU"] / 1e3
m = (z["ms"] > 0) & (d > 0) & (d < 500) & (s > .3) & (s < 30) & (z["R_chance_align"] < .01) & ~np.isin(z["source_id1"], used) & ~np.isin(z["source_id2"], used)
for n in "12": m &= (z["ruwe" + n] < 1.4) & (z["parallax" + n] > 20 * z["parallax_error" + n])
z = {k: v[m] for k, v in z.items()}; d, s = d[m], s[m]; al, ac, th = vector(z); M = sum(np.interp(z["phot_g_mean_mag" + n] - 5 * np.log10(d / 10), [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14], [1.9, 1.45, 1.2, 1.0, .86, .75, .66, .58, .48, .38, .28, .15]) for n in "12")
vc = 29.7847 * np.sqrt(M / (s * 1e3)); sg = 4.74047 * d / 1e3 * np.sqrt(sum(z[f"pm{c}_error{n}"] ** 2 for c in ("ra", "dec") for n in "12") / 2) / vc; ok = (sg < .15) & (4.74047 * d / 1e3 * np.hypot(al, ac) / vc < 2.2)
psi = np.degrees(np.arccos(np.clip(abs(al) / np.hypot(al, ac), 0, 1))); F = (s[ok], psi[ok], sg[ok], d[ok]); print("fresh pairs, own choice:", int(ok.sum()))
g = lambda k: np.concatenate([S[f"{q}_main|{k}"] for q in ("cU", "cR", "U", "R")]); q = g("q"); so = g("sep_kAU"); O = (so, np.degrees(np.arccos(np.sqrt((1 + q) / 2))), np.full(len(q), .06), g("d_pc"))
for al0 in (.6, 1., 1.5):
    x, w = orbits(al0, 200000, .1); k = rng.choice(200000, 12000, p=w / w.sum()); a, e, _, _ = fit(x[k], np.array([.1])); print(f"known answer: planted {al0}, 12,000 pairs, back {a:.2f} +- {e:.2f}")
tot = {}
for nm, (s_, p_, n_, _) in (("fresh", F), ("own", O)):
    for a, b in zip(BINS[:-1], BINS[1:]):
        k = (s_ >= a) & (s_ < b); al_, er, best, L = fit(p_[k], n_[k]); mid = np.exp(np.log(s_[k]).mean()); pub, our = np.interp(np.log(mid), np.log(PUB[0]), PUB[1]), np.interp(np.log(mid), np.log(OURS[0]), OURS[1]); tot[nm, a] = (al_, er, pub, our)
        print(f"{nm:5s} {a:4.1f} to {b:4.1f} thousand au ({k.sum():6d} pairs, middle {mid:5.1f}): alpha {al_:.2f} +- {er:.2f}   published there {pub:.2f} ({(al_ - pub) / er:+.1f} errors)   WBM2 {our:.2f} ({(al_ - our) / er:+.1f})")
for nm in ("fresh", "own", "both"):
    v = [tot[x, a] for x in (("fresh", "own") if nm == "both" else (nm,)) for a in (4.5, 11)]; w = np.array([1 / x[1] ** 2 for x in v]); print(f"beyond 4.5 thousand au, {nm}: minus published {sum(q * (x[0] - x[2]) for q, x in zip(w, v)) / w.sum():+.2f}, minus WBM2 {sum(q * (x[0] - x[3]) for q, x in zip(w, v)) / w.sum():+.2f}, +- {w.sum() ** -.5:.2f}")
