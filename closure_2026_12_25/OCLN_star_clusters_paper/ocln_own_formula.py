"""OCLN, after the readings (no word hangs on it): the 2026 report's own formula and scale, on its speeds and on ours, the same 264 small clusters.  python3 -B -W ignore ocln_own_formula.py -> ocln_own_formula.out
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys; H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "OCL1_do_star_clusters_follow_the_galaxy_law"))
import ocl1_lib as L; from ocl1_lib import *; from scipy.optimize import brentq
C, m = table(), members(); k, U = pick(m, C); o = []
for i in U: j = np.flatnonzero(k & (m["c"] == i)); vx, vl, ex, el, V = across(m["RA_ICRS"][j], m["DE_ICRS"][j], m["pmRA"][j], m["pmDE"][j], m["e_pmRA"][j], m["e_pmDE"][j], m["pmRApmDECor"][j], C["dist50"][i]); o.append((vx, ex))
u = (C["NJ"][U] <= 250) & np.array([(abs(q[0]) < WIN).sum() >= 20 for q in o]); I = np.flatnonzero(u); c = U[I]; M, R, D = (C[x][c] for x in ("MassJ", "r50Jpc", "dist50"))
P = [marg(like(*o[i])[0]) for i in I]; B = np.array([best(p) for p in P]); own = 10 ** B[:, 0]; cat = K * D / 1e3 * np.sqrt((C["s_pmRA"][c] ** 2 + C["s_pmDE"][c] ** 2) / 2)
gd = 1.2e-10; rar = lambda gn, a=gd: gn / (1 - np.exp(-np.sqrt(gn / a))); gb = GN * M / (2 * R ** 2) * UN; go = lambda s: 3 * s ** 2 / R * UN; say(f"{len(c)} small clusters; the report's formulas: g_obs = 3 s^2 / R50, g_bar = G M / (2 R50^2), g = g_bar / (1 - exp(-sqrt(g_bar / g+))), g+ = 1.2e-10 m/s^2")
say(f"middle g_bar {np.median(gb):.2e} m/s^2 = {np.median(gb) / gd:.3f} g+")
for n, s in (("the catalogue's spreads", cat), ("our widths", own)):
    x = np.log10(go(s) / rar(gb)); f = lambda a: np.median(np.log10(go(s) / rar(gb, 10 ** a))); a = brentq(f, -15, -8); g = np.random.default_rng(1); dr = [np.median(g.choice(x, len(x))) for _ in range(500)]
    say(f"{n:26s} g_obs over the relation, middle {np.median(x):+.3f} +- {np.std(dr):.3f} dex ({10 ** np.median(x):.2f} times), spread {1.4826 * np.median(abs(x - np.median(x))):.2f} dex | within 0.3 dex {np.mean(abs(x) < .3):.2f} | below it {np.mean(x < 0):.2f} | g+ that puts the middle on the relation {10 ** a:.1e} | middle speed {np.median(s):.3f} km/s")
say(f"middle speed the report's formula asks for {np.median(np.sqrt(rar(gb) / UN * R / 3)):.3f} km/s; its Newton (g_obs = g_bar) {np.median(np.sqrt(gb / UN * R / 3)):.3f}")
# strength A with our layout of the stars but the report's formula and scale
def spread_rar(M, R, a=gd):
    M, R = M[:, None], R[:, None]; gn = GN * M * L._m / (R * L._r) ** 2; g = rar(gn * UN, a) / UN; return np.sqrt((g * L._r * L._w).sum(1) * R[:, 0] / 3)
n_, w_ = np.log10(spread(M, R)), np.log10(spread_rar(M, R)); Q = Many(P); q = Q.fit(n_, [w_ - n_]); e = Q.draws(n_, [w_ - n_], q, 30)[0]; say(f"strength A with the report's formula and scale, our layout: {q[0]:+.3f} +- {e:.3f} (0 Newton, 1 the relation); middle speed asked for {np.median(10 ** w_):.3f} km/s")
open(os.path.join(H, "ocln_own_formula.out"), "w").write("\n".join(OUT) + "\n")
