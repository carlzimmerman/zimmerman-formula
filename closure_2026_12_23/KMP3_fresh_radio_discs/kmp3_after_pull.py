"""KMP3W, AFTER THE FACT: can the outside pull of MOND-like laws make the reading? The pull adds as arrows, the count does not.
Pull: every 2MRS galaxy of M_K < -21 within 60 Mpc of the disc, star mass 0.6 per K-band sun, arrows added, faint ones made up for by 1 / (share of light above the survey's limit). Outside pull in the law = sqrt(a0 g_N), an upper estimate.
python3 -B -W ignore kmp3_after_pull.py -> kmp3_after_pull.out"""
from kmp3_lib import *; from scipy.special import gammaincc, gamma; OUT.clear(); F = fresh()
t = pd.read_csv(os.path.join(TOP, "real_research/data/2mrs_catalog.csv")).dropna(); U = B.unit(t.RAJ2000.values, t.DEJ2000.values); ap = B.unit(np.array([167.94]), np.array([-6.93]))[0]; D = (t.cz.values + 369.8 * (U @ ap)) / 70.; M = t.Ktmag.values - 5 * np.log10(np.maximum(D, .1)) - 25; k = (D > 3) & (D < 190) & (M < -21); U, D, M, cz = U[k], D[k], M[k], t.cz.values[k]
# light missed below the limit K = 11.75, Schechter M* = -24.2, alpha = -1.02
Ls = 10 ** (-.4 * (11.75 - 5 * np.log10(D) - 25 + 24.2)); seen = np.clip(gammaincc(.98, Ls), .05, 1); mass = .6 * 10 ** (-.4 * (M - 3.27)) / seen; T = cKDTree(U * D[:, None]); X3 = U * D[:, None]
G = 4.30091e-6; A0 = {"canonical": None}; P = [prep(F[s], s) for s in SETS]
def pull(p):
    u = B.unit(p.d.ra, p.d.dec); x = u * p.D[:, None]; v = np.zeros((len(x), 3)); c = p.d.cz.values
    for i, l in enumerate(T.query_ball_point(x, 60.)):
        l = np.array(l, int); d_ = X3[l] - x[i]; r = np.linalg.norm(d_, axis=1); own = (abs(cz[l] - c[i]) < 300) & (np.einsum("ij,j->i", U[l], u[i]) > np.cos(np.radians(1 / 60.))); r = np.maximum(r, .5); w = np.where(own, 0, mass[l] / r ** 3); v[i] = (w[:, None] * d_).sum(0)
    return np.linalg.norm(v, axis=1) * G / 1e6   # (km/s)^2 / kpc
a0 = 1.2e-10 * 3.0857e19 / 1e6; gN = [pull(p) for p in P]; e = [np.sqrt(np.maximum(g, 1e-12) / a0) for g in gN]
say("outside pull over a0, lowest tenth / middle / top tenth: " + "  ".join(f"{s} " + " / ".join(f"{q:.4f}" for q in np.quantile(x[p.use], [.1, .5, .9])) for s, p, x in zip(SETS, P, e)))
say("goes together with y, by set: " + str([round(float(np.corrcoef(np.log10(x[p.use]), p.y[p.use])[0, 1]), 2) for p, x in zip(P, e)]))
# what the pull does to the speed of a flat-curve disc at its edge, x = g / a0, for the law g^2 / (a0 + g) = g_N with the outside pull added straight on, the largest it can do
def dV(x, ex, s): gn = x * x / (1 + x); gn_e = (s * ex) ** 2; tot = gn + gn_e ; nu = lambda q: .5 + np.sqrt(.25 + 1 / q); return .5 * np.log10(nu(tot) / nu(gn))
S_ = .21
for x in (.1, .2, .5):
    for s in (1., 3.):
        q = [np.polyfit(p.y[p.use], dV(x, z[p.use], s) / S_, 1)[0] for p, z in zip(P, e)]; say(f"disc edge at {x} a0, pull times {s:.0f}: slope of the reading made by the outside pull {np.mean(q):+.5f}; read -0.121")
need = [s for s in np.geomspace(1, 300, 200) if np.mean([np.polyfit(p.y[p.use], dV(.2, z[p.use], s) / S_, 1)[0] for p, z in zip(P, e)]) < -.121]; say("pull must be stronger than estimated by a factor (edge at 0.2 a0):", round(need[0], 1) if need else "over 300")
def put(k, r): say(f"{k:52s} " + "  ".join(f"{o['q']:+.3f} +- {o['err']:.3f}" for o in r[:-1]) + f"   TOGETHER {r[-1]['q']:+.4f} +- {r[-1]['err']:.4f} ({r[-1]['z']:+.1f})")
L10 = [np.log10(np.maximum(x, 1e-6)) for x in e]; ex = []
put("count alone", many(P)); put("arrow pull alone, per dex", many(P, ys=L10))
def add(s, col): d = F[s].copy(); d["zz"] = col; return d
F2 = {s: add(s, l) for s, l in zip(SETS, L10)}; F3 = {s: add(s, p.y) for s, p in zip(SETS, P)}
try:
    put("count, arrow pull held", many([prep(F2[s], s, extra=("zz",)) for s in SETS])); Q = [prep(F3[s], s, extra=("zz",)) for s in SETS]; put("arrow pull, count held, per dex", many(Q, ys=L10))
except Exception as er: say("holding failed:", repr(er))
open(HERE + "/kmp3_after_pull.out", "w").write("\n".join(OUT) + "\n")
