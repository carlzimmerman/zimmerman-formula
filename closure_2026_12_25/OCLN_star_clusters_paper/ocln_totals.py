"""OCLN, after the last review (no word hangs on it): the report's plot with the report's OWN masses and radii. It used the catalogue's totals (its printed middle mass, 314.76 suns, is theirs); drafts 1 to 5 used mass and radius inside the Jacobi radius there. Also: its recheck done its way; where the outer stars are; what a radius drawn with Newton's gravity means on the relation; what heavier stars near the middle would do.
  python3 -B -W ignore ocln_totals.py -> ocln_totals.out, ocln_points_totals.npz (figure 1)
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys; H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "OCL1_do_star_clusters_follow_the_galaxy_law"))
import ocl1_lib as L; from ocl1_lib import *; from math import erf; from scipy.optimize import brentq
gd = 1.2e-10; rar = lambda gn, a=gd: gn / (1 - np.exp(-np.sqrt(gn / a))); C, m = table(), members(); med = np.median; rng = np.random.default_rng(7)
cat = K * C["dist50"] / 1e3 * np.sqrt((C["s_pmRA"] ** 2 + C["s_pmDE"] ** 2) / 2); MR = {"totals": (C["MassTot"], C["r50pc"]), "inside the Jacobi radius": (C["MassJ"], C["r50Jpc"])}
gb = lambda c, n: GN * MR[n][0][c] / (2 * MR[n][1][c] ** 2) * UN; go = lambda c, s, n: 3 * s ** 2 / MR[n][1][c] * UN; off = lambda c, s, n: np.log10(go(c, s, n) / rar(gb(c, n)))
def boot(x): return np.std([med(rng.choice(x, len(x))) for _ in range(400)])
def middle(v, e): q = med(np.abs(v)); f = lambda s: np.mean([erf(q / np.sqrt(2 * (s * s + 1.21 * x * x))) for x in e]) - .5; return .02 if f(.02) < 0 else brentq(f, .02, 9)
z = np.load(os.path.join(H, "ocln_points.npz")); c = np.array([np.flatnonzero((C["MassJ"] == a) & (C["r50Jpc"] == b) & (C["dist50"] == d)) for a, b, d in zip(z["M"], z["R"], z["D"])])[:, 0]; mid, own = (np.sqrt(z[k] / UN * z["R"] / 3) for k in ("mid", "own"))
rep = (C["Type"] == "o") & (C["dist50"] < 3000) & (abs(C["Z"]) < 150) & (C["N"] <= 250) & np.isfinite(C["MassTot"]) & np.isfinite(C["r50pc"]) & np.isfinite(cat); q = np.flatnonzero(rep); T = "totals"; J = "inside the Jacobi radius"
say(f"1. Which mass did the report use? {len(q)} clusters by our copy of its cuts: middle total mass {med(C['MassTot'][q]):.1f}, mean total radius {np.mean(C['r50pc'][q]):.2f}; inside the Jacobi radius {np.nanmedian(C['MassJ'][q]):.1f} and {np.nanmean(C['r50Jpc'][q]):.2f}; the report prints 314.76 suns and 3.83 pc")
x = lambda a: med(np.log10(go(q, cat[q], T) / rar(gb(q, T), 10 ** a))); say(f"   its whole small sample with the totals: middle {med(off(q, cat[q], T)):+.3f} +- {boot(off(q, cat[q], T)):.3f} dex, scatter {1.4826 * med(abs(off(q, cat[q], T) - med(off(q, cat[q], T)))):.2f}, g+ that puts the middle on the relation {10 ** brentq(x, -13, -8):.2e}")
r = rep[c]; rn = np.flatnonzero(rep & (C["dist50"] < 1000)); un = np.setdiff1d(rn, c); say(f"   near ones of its sample {len(rn)}; not read by us {len(un)}, middle total mass {med(C['MassTot'][un]):.0f}, {med(off(un, cat[un], T)):+.2f} dex; read by us {r.sum()}, {med(C['MassTot'][c[r]]):.0f}, {med(off(c[r], cat[c[r]], T)):+.2f} dex")
say(f"2. The {len(c)} clusters: speed (km/s) | dex from the relation, totals | the same, mass and radius inside the Jacobi radius")
say(f"   the relation asks for {med(np.sqrt(rar(gb(c, T)) / UN * MR[T][1][c] / 3)):.2f} with the totals, {med(np.sqrt(rar(gb(c, J)) / UN * MR[J][1][c] / 3)):.2f} inside; its Newton {med(np.sqrt(gb(c, T) / UN * MR[T][1][c] / 3)):.2f}, {med(np.sqrt(gb(c, J) / UN * MR[J][1][c] / 3)):.2f}")
row = lambda n, s, w=slice(None): say(f"   {n:84s} {med(s):.2f} | {med(off(c[w], s, T)):+.2f} +- {boot(off(c[w], s, T)):.2f} | {med(off(c[w], s, J)):+.2f}"); row("the catalogue's listed spread", cat[c]); say("      to three places %+.3f +- %.3f" % (med(off(c, cat[c], T)), boot(off(c, cat[c], T))))
inJ, inT = m["inrj"] == 1, m["inrt"] == 1; bas = (m["RUWE"] < 1.4) & (m["NSS"] == 0) & np.isfinite(m["pmRA"]); mag = (m["Gmag"] > 12) & (m["Gmag"] < 17); e_ = K * C["dist50"][m["c"]] / 1e3 * np.hypot(m["e_pmRA"], m["e_pmDE"]) / 2 ** .5
def steps(w, how):
    o = []
    for i in c:
        j = np.flatnonzero(w & (m["c"] == i)); f = K * C["dist50"][i] / 1e3
        if len(j) < 10: o.append((np.nan,) * 4); continue
        if how == 0: vv = [f * (m[a][j] - med(m[a][j])) for a in ("pmRA", "pmDE")]; ee = [f * m[a][j] for a in ("e_pmRA", "e_pmDE")]
        else: vx, vl, ex, el, V = across(m["RA_ICRS"][j], m["DE_ICRS"][j], m["pmRA"][j], m["pmDE"][j], m["e_pmRA"][j], m["e_pmDE"][j], m["pmRApmDECor"][j], C["dist50"][i]); vv, ee = [vx], [ex]
        a = np.mean([np.var(v) for v in vv]); b = np.mean([np.mean(e ** 2) for e in ee]); o.append((np.sqrt(a), np.sqrt(b), np.sqrt(max(a - 1.21 * b, 1e-4)), np.sqrt(np.mean([middle(v, e) ** 2 for v, e in zip(vv, ee)]))))
    return np.array(o).T
its = steps(bas & mag & inT, 0); say(f"   the report's recheck its way (12 < G < 17 in place of the membership cut, inside the catalogue's tidal radius): plain spread {med(its[0]):.2f}, quoted errors {med(its[1]):.2f}"); row("   errors taken off", its[2]); row("   the middle star in place of the spread", its[3])
j_ = steps(bas & mag & inT & inJ, 0); row("   only stars inside the Jacobi radius", j_[3]); p_ = steps(bas & mag & inT & inJ, 1); row("   perspective and depth taken out", p_[3]); row("our own choice of stars, the middle star", mid); row("   doubles and strays modelled and taken out", own)
o_ = bas & mag & inT & ~inJ; out = steps(o_, 0); w = np.isfinite(out[0]); row(f"the stars between the Jacobi radius and the tidal radius, middle star, {w.sum()} clusters", out[3][w], w)
def pers(who):
    """middle star inside and outside the Jacobi radius on the same clusters, the cluster's motion in space taken out; it is fitted to the inner stars or to all"""
    o = []
    for i in c[w]:
        a_, d_ = np.flatnonzero(bas & mag & inT & (m["c"] == i)), np.radians; f = K * C["dist50"][i] / 1e3; t = a_[inJ[a_]] if who == "inner" else a_
        if len(t) < 10: o.append((np.nan, np.nan)); continue
        V = across(m["RA_ICRS"][t], m["DE_ICRS"][t], m["pmRA"][t], m["pmDE"][t], m["e_pmRA"][t], m["e_pmDE"][t], m["pmRApmDECor"][t], C["dist50"][i])[4]; ra, de = d_(m["RA_ICRS"][a_]), d_(m["DE_ICRS"][a_]); p, q_ = np.stack([-np.sin(ra), np.cos(ra), 0 * ra], 1), np.stack([-np.sin(de) * np.cos(ra), -np.sin(de) * np.sin(ra), np.cos(de)], 1); v = [f * m["pmRA"][a_] - p @ V, f * m["pmDE"][a_] - q_ @ V]; e = [f * m[k][a_] for k in ("e_pmRA", "e_pmDE")]
        o.append([np.sqrt(np.mean([middle(x[g], y[g]) ** 2 for x, y in zip(v, e)])) for g in (inJ[a_], ~inJ[a_])])
    return np.array(o)
i_ = steps(bas & mag & inT & inJ, 0)[3][w]; say(f"   the same {w.sum()} clusters, middle star inside | outside: perspective left in {med(i_):.2f} | {med(out[3][w]):.2f}")
for who in ("inner", "all"): z_ = pers(who); z_ = z_[np.isfinite(z_[:, 0])]; d = np.log10(z_[:, 1] / z_[:, 0]); say(f"      the cluster's motion in space taken out, fitted to {who} stars, {len(z_)} clusters: {med(z_[:, 0]):.2f} | {med(z_[:, 1]):.2f}; outside over inside {10 ** med(d):.2f} times, {med(d) / boot(d):.1f} errors")
rJ, rt = C["rJpc"][c], C["rtpc"][c]; S = np.isin(m["c"], c); say(f"3. The two radii: tidal over Jacobi {med(rt / rJ):.2f} in the middle cluster; of the recheck's stars {(bas & mag & inT & S).sum()}, outside the Jacobi radius {(o_ & S).sum()}")
xJ = GN * C["MassJ"][c] / rJ ** 2 * UN
for f, a in A0.items(): G = .5 * (xJ + np.sqrt(xJ ** 2 + 4 * a * xJ)); say(f"   {f}: Newton's pull at the Jacobi radius {med(xJ / a):.4f} a0; on the relation the same tide lets go at {med((xJ / a) ** -.25):.1f} times that radius (weak pull, round, no outside effect)")
R_ = np.geomspace(1e-3, 300, 6000); rho = (1 + R_ ** 2) ** -2.5; ms = (R_ / np.sqrt(1 + R_ ** 2)) ** 3; M0, a0_ = med(C["MassJ"][c]), med(C["r50Jpc"][c])
def local(a, conc=1.):
    """speed (one part) of stars in a steady round cluster at each distance from the middle, same in all directions; conc: star layout's scale over the mass layout's"""
    gN = GN * M0 * ms / (a0_ * R_) ** 2; g = gN if a is None else .5 * (gN + np.sqrt(gN ** 2 + 4 * a / UN * gN)); return g
def jeans(a): g = local(a); f = rho * g * a0_; t = np.r_[0, np.cumsum(.5 * (f[1:] + f[:-1]) * np.diff(R_))]; return np.sqrt((t[-1] - t) / rho)
for f, a in A0.items(): s = jeans(a); say(f"   {f}: on the relation the speed in a cluster of {M0:.0f} suns and {a0_:.1f} pc is {np.interp(.1, R_, s):.2f} km/s near the middle, {np.interp(1, R_, s):.2f} at the radius that holds half, {np.interp(5, R_, s):.2f} at five times that: it does not rise outwards")
def whole(a, k): g = local(a); n = (1 + (R_ / k) ** 2) ** -2.5 * R_ ** 2; return np.sqrt(np.trapz(n * g * R_ * a0_, R_) / np.trapz(n, R_) / 3)
say("4. Heavier stars nearer the middle: measured stars laid out as the mass but half as wide")
for f, a in A0.items(): u, v, n = whole(a, 1), whole(a, .5), whole(None, 1); say(f"   {f}: the relation then asks for {v / u:.2f} of the speed; a cluster on the relation would read A = {np.log(v / n) / np.log(u / n):.2f}")
nT, lT = .5 * np.log10(gb(c, T) / UN * MR[T][1][c] / 3), .5 * np.log10(rar(gb(c, T)) / UN * MR[T][1][c] / 3); k, U = pick(m, C); P = []
for i in c: j = np.flatnonzero(k & (m["c"] == i)); vx, vl, ex, el, V = across(m["RA_ICRS"][j], m["DE_ICRS"][j], m["pmRA"][j], m["pmDE"][j], m["e_pmRA"][j], m["e_pmDE"][j], m["pmRApmDECor"][j], C["dist50"][i]); P.append(marg(like(vx, ex)[0]))
Q = Many(P); a_ = Q.fit(nT, [lT - nT]); e = Q.draws(nT, [lT - nT], a_, 30)[0]; say(f"4b. All of the report's formulas with its masses and radii, on our widths: A = {a_[0]:.2f} +- {e:.2f}; middle star {med((np.log10(mid) - nT) / (lT - nT)):.2f}; pull over Newton's, (speed / Newton)^2, middle: ours {med((own / 10 ** nT) ** 2):.1f}, the relation {med(10 ** (2 * (lT - nT))):.1f}; Newton lies {med(np.log10(gb(c, T) / rar(gb(c, T)))):+.2f} dex from the relation")
say("5. Dealing out the listed speeds, with the totals")
def one(a, b): x, y = np.log10(a), np.log10(b); d = y - np.log10(rar(a)); return med(d), 1.4826 * med(abs(d - med(d))), np.polyfit(x, y, 1)[0], np.corrcoef(x, y)[0, 1]
F = "middle %+.3f dex, scatter %.2f dex, slope %.2f, correlation %.2f"
for n, i in (("the 264", c), ("the report's small sample", q)): d = np.array([one(gb(i, T), go(i, rng.permutation(cat[i]), T)) for _ in range(500)]); say(f"   {n}: as they are", F % one(gb(i, T), go(i, cat[i], T)), "| dealt out", F % tuple(d.mean(0)))
lr = .5 * np.log10(rar(gb(c, T)) / UN * MR[T][1][c] / 3); sc = 1.4826 * med(abs(off(c, cat[c], T) - med(off(c, cat[c], T)))) / 2; e = np.array([one(gb(c, T), go(c, 10 ** (lr + sc * rng.normal(0, 1, len(c))), T))[3] for _ in range(500)]); say(f"   264 clusters truly on the relation with that scatter: correlation {e.mean():.2f} +- {e.std():.2f}")
f = lambda i, w=slice(None): np.polyfit(np.log10(C["MassTot"][i][w]), np.log10(cat[i][w]), 1)[0]
for n, i in (("the 264", c), ("the report's near ones", rn)): say(f"   listed speed against total mass, {n} ({len(i)}): slope {f(i):+.2f} +- {np.std([f(i, w) for w in rng.integers(0, len(i), (400, len(i)))]):.2f}")
X = np.stack([np.log10(C["MassTot"][q]), np.log10(C["r50pc"][q]), np.log10(C["dist50"][q]), np.ones(len(q))], 1); say("   whole small sample, log speed against log total mass, radius, distance: %+.2f %+.2f %+.2f" % tuple(np.linalg.lstsq(X, np.log10(cat[q]), rcond=None)[0][:3]))
say("6. Fast stars that would have to be missing for each one listed, if a bell curve of 0.68 km/s (the relation, section 5) is to look like one of 0.272")
r2 = (.272 / .68) ** 2; u = brentq(lambda t: 1 - t / np.expm1(t) - r2, 1e-6, 50); say(f"   lost softly, bell shape: {1 / r2 - 1:.1f}; cut off sharply on the sky: {1 / -np.expm1(-u) - 1:.1f}")
np.savez(os.path.join(H, "ocln_points_totals.npz"), gb=gb(c, T), cat=go(c, cat[c], T), mid=go(c, mid, T), own=go(c, own, T)); open(os.path.join(H, "ocln_totals.out"), "w").write("\n".join(OUT) + "\n")
