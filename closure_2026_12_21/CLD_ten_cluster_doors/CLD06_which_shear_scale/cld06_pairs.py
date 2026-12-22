#!/usr/bin/env python3
"""CLD06 step 2: the shared-cluster comparisons re-averaged. The published points are y = (S_X - S_KiDS) / S_X per radius and KiDS bin, with error bars e = (error of the difference) / S_X. The error bars of the three KiDS bins
keep one ratio at all radii, so e = n_b g(R) / S_X(R) and the measured S_X(R) can be read back from them. A ratio of sums with template weights is then free of the bias that dividing by a noisy S_X gives to a mean of ratios.
    python3 -I cld06_pairs.py -> pairs.json, pairs.out.   No theory of gravity enters: the template is a halo.   kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import json, math, os
import numpy as np
from colossus.cosmology import cosmology; from colossus.halo import profile_nfw
HERE = os.path.dirname(os.path.abspath(__file__)); F = json.load(open(os.path.join(HERE, "fig_part1.json"))); L = []; RES = {}; LN = math.log(10)
def P(s=""): print(s, flush=True); L.append(s)
cosmology.setCosmology("cld06", dict(flat=True, H0=70., Om0=.3, Ob0=.048, sigma8=.81, ns=.96)); T0 = lambda R: profile_nfw.NFWProfile(M=1.6e14, c=3.5, z=.25, mdef="500c").deltaSigma(np.asarray(R) * 1e3)
PHI = {"HSC": .08, "DES": .21}      # share of a point's variance that is the other survey's noise, common to the three KiDS bins (from source densities and lensing efficiencies at z 0.3)
def est(tag, gpow=.5, keep=slice(0, 6), bins=(0, 1, 2), eref=None, tpow=None):
    """(S_X - S_KiDS) / S_X as a ratio of template-weighted sums; error for independent points, then with X's own noise common to the bins"""
    A = np.array([F[tag]["points"][str(b)] for b in (3, 4, 5)])[list(bins)][:, keep]; R = A[0, :, 0]; y, e = A[..., 1], A[..., 2]; g = R ** -gpow; a = (g / e); a /= a.mean(1, keepdims=True); a = a.mean(0); n = (e * a / g).mean(1); T = T0(R) if tpow is None else R ** -tpow; T = T / T.mean() * a.mean(); w = T / g ** 2; wb = 1 / n ** 2; wb /= wb.sum()
    q = (w * a * y).sum(1) / (w * a).sum(); s = n * math.sqrt(((w * g) ** 2).sum()) / (w * a).sum(); m = float((wb * q).sum()); s0 = float(math.sqrt((wb ** 2 * s ** 2).sum())); ph = PHI[tag]; s1 = s0 * math.sqrt(1 + ph * (1 / (wb ** 2).sum() - 1)); return m, s0, s1, q, s, a / T
P("CLD06 step 2: HSC and DES against KiDS-1000 on shared eRASS1 clusters, re-averaged from the published points. kappa = 1/2, 5.41 and L* FITTED; adopts nothing")
for tag, n in (("HSC", 48), ("DES", 125)):
    A = np.array([F[tag]["points"][str(b)] for b in (3, 4, 5)]); y, e = A[..., 1], A[..., 2]; w = 1 / e ** 2; m, s0, s1, q, s, a = est(tag); lg = lambda v: -math.log10(1 - v); RES[tag] = dict(est=m, s0=s0, s=s1, lg=lg(m), slg=s1 / (1 - m) / LN, plain=float(y.mean()), iv=float((w * y).sum() / w.sum()), printed=F[tag]["printed"])
    P(f"\n{tag}, {n} shared clusters: ({tag} - KiDS) / {tag}"); P(f"  printed {F[tag]['printed'][0]:+.3f} +- {F[tag]['printed'][1]:.3f}; plain mean of the 18 points {y.mean():+.3f}; inverse-variance mean {(w * y).sum() / w.sum():+.3f} +- {w.sum() ** -.5:.3f}; median {np.median(y):+.3f}")
    P(f"  ratio of template-weighted sums {m:+.3f} +- {s0:.3f} (points independent), +- {s1:.3f} ({tag}'s own noise common to the bins)  ->  lg({tag} / KiDS) = {lg(m):+.4f} +- {s1 / (1 - m) / LN:.4f} dex")
    P("  by KiDS bin 3, 4, 5: " + ", ".join(f"{a_:+.3f} +- {b_:.3f}" for a_, b_ in zip(q, s)) + f"; {tag}'s own profile over a halo, by radius: " + " ".join(f"{x:.2f}" for x in a))
    alt = {"noise ~ 1/R": est(tag, 1.0), "template R^-0.8": est(tag, tpow=.8), "template R^-1.2": est(tag, tpow=1.2), "without the last radius": est(tag, keep=slice(0, 5)), "without the first radius": est(tag, keep=slice(1, 6)), "inside 1.5 Mpc/h": est(tag, keep=slice(0, 3)), "outside 1.5 Mpc/h": est(tag, keep=slice(3, 6))}
    P("  " + "; ".join(f"{k} {v[0]:+.3f} +- {v[2]:.3f}" for k, v in alt.items())); RES[tag]["alt"] = {k: [v[0], v[2]] for k, v in alt.items()}; RES[tag]["bins"] = [list(map(float, q)), list(map(float, s))]
# ---------------- mock: does each average return a planted difference?
rng = np.random.default_rng(20261221); P("\nmock test of the averages: noise from the published error bars, planted difference 0 and +0.20, 4000 draws")
for tag in ("HSC", "DES"):
    A = np.array([F[tag]["points"][str(b)] for b in (3, 4, 5)]); R = A[0, :, 0]; g = R ** -.5; e = A[..., 2]; a = g / e; a /= a.mean(1, keepdims=True); a = a.mean(0); n = (e * a / g).mean(1); T = T0(R); T *= (a * T / g ** 2).sum() / (T * T / g ** 2).sum()
    for d in (0., .2):
        o = []
        for _ in range(4000):
            nx = rng.normal(0, 1, 6) * g * math.sqrt(PHI[tag]) * n.mean(); nk = rng.normal(0, 1, (3, 6)) * g * np.sqrt(np.maximum(n[:, None] ** 2 - PHI[tag] * n.mean() ** 2, 0)); X = T + nx; K = T * (1 - d) + nk; Y = (X - K) / X; E = n[:, None] * g / np.abs(X); w = T / g ** 2; wb = 1 / n ** 2; wb /= wb.sum(); o.append(((wb * ((w * (X - K)).sum(1) / (w * X).sum())).sum(), Y.mean(), (Y / E ** 2).sum() / (1 / E ** 2).sum()))
        o = np.array(o); P(f"  {tag} planted {d:+.2f}: template-weighted ratio {np.median(o[:, 0]):+.3f} (scatter {o[:, 0].std():.3f}); plain mean {np.median(o[:, 1]):+.3f} (16-84 %: {np.percentile(o[:, 1], 16):+.2f} to {np.percentile(o[:, 1], 84):+.2f}); inverse-variance mean {np.median(o[:, 2]):+.3f} ({o[:, 2].std():.3f})"); RES[tag][f"mock{d}"] = [float(np.median(o[:, 0])), float(o[:, 0].std()), float(np.median(o[:, 1])), float(np.percentile(o[:, 1], 84) - np.percentile(o[:, 1], 16)) / 2, float(np.median(o[:, 2])), float(o[:, 2].std())]
json.dump(RES, open(os.path.join(HERE, "pairs.json"), "w"), indent=1); open(os.path.join(HERE, "pairs.out"), "w").write("\n".join(L) + "\n")
