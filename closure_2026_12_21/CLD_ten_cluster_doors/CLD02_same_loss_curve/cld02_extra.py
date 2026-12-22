#!/usr/bin/env python3
"""CLD02 step 4 (PLAN.md): second routes, the selection bracket, and the joint test with the curve's own shared errors.
    python3 -I cld02_extra.py -> cld02_extra.out, cld02_extra.json       (after cld02_grade.py)       kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import importlib.util, json, math, os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sp = importlib.util.spec_from_file_location("g_ro", os.path.join(HERE, "cld02_grade.py")); g = importlib.util.module_from_spec(sp); sp.loader.exec_module(g)
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
J, NAME, HS, LN = g.J, g.NAME, g.HS, g.LN; OUT = []; RES = {}; F = json.load(open(os.path.join(HERE, "variants.json"))); P0 = "primary (hydrostatic, bias 0)"
def P(s=""): print(s, flush=True); OUT.append(s)
P("CLD02 extra: second routes, selection bracket, the curve's own errors in the joint test; kappa = 1/2, 5.41 and L* FITTED; adopts nothing\n")
# ---------------- second route 1: chi-square by fitting every shared offset with its error as a prior
def parts(m, h, sh, foot="canonical", extra=(), drop=()):
    if m == "formb": r, S, q, st = J.rows(foot, h); T = J.terms(q, st)
    else: r, S, T, u = J.rival(h, "own"); T = J.terms(np.zeros(17), T[10][1], resp=T[7][1], dep=u)
    if sh: r, S = J.put(r, S, sh[m], h)
    T = T + [(n, np.asarray(v), 0., 1.) for n, v in extra]; k = np.array([i for i, n in enumerate(NAME) if n not in drop]); return r, S, T, k
worst = 0
for m in ("formb", "lcdm"):
    for h in HS:
        r, S, T, k = parts(m, h, F[P0]); x = J.evaluate(r, S, T)[0]; V = np.array([v * z for _, v, _, z in T]).T; rt = r + sum(v * c for _, v, c, _ in T); y = np.linalg.solve(V.T @ np.linalg.solve(S, V) + np.eye(len(T)), V.T @ np.linalg.solve(S, rt)); d = rt - V @ y; x2 = float(d @ np.linalg.solve(S, d) + y @ y); t = J.joint([F[P0]], m, h=h)["chi2"]; worst = max(worst, abs(x2 - t), abs(x - t))
P(f"SECOND ROUTE 1 chi-square with every shared offset fitted: differs from the tool by {worst:.1e} at most: {'PASS' if worst < 1e-6 else 'FAIL'}")
# ---------------- second route 2: closed-form NFW lensing and a bracketing root finder, standard cosmology, eFEDS and HSC outer
from colossus.cosmology import cosmology; from colossus.halo import concentration, mass_defs; from colossus.lss import peaks
def nfw(x):
    x = np.asarray(x, float); a = np.where(x < 1, 2 / np.sqrt(np.abs(1 - x * x)) * np.arctanh(np.sqrt(np.abs((1 - x) / (1 + x)))), 2 / np.sqrt(np.abs(x * x - 1)) * np.arctan(np.sqrt(np.abs((x - 1) / (1 + x))))); return (1 - a) / (x * x - 1), (a + np.log(x / 2)) / x ** 2      # Sigma / (2 rs rhos), mean Sigma / (4 rs rhos)
def lens(M, z, R, h, cm):
    c = concentration.concentration(M * h, "500c", z, model=cm); r5 = (3 * M / (4 * math.pi * g.rho5(z, h))) ** (1 / 3); rs = r5 / c; ro = M / (4 * math.pi * rs ** 3 * (math.log(1 + c) - c / (1 + c))); a, b = nfw(np.asarray(R) / rs); sg = 2 * rs * ro * a / 1e12; return 4 * rs * ro * b / 1e12 - sg, sg, c
A = g.CV["h70"]
def fb70(M, z): return (10 ** (A["a"] + A["b"] * math.log10(M / 1e14)) + float(g.stars(M, z))) / M
def shp(x): f = lambda r: r * r * (1 / (1 + (r / .15) ** 2) if r <= 1 else r ** -2.7774425603108597 / (1 + (1 / .15) ** 2)); a = quad(f, 0, 1, limit=200)[0]; return (quad(f, 0, x, limit=200)[0] if x <= 1 else a + quad(f, 1, x)[0]) / a
def sol70(mg, ms, r5, z): return 10 ** brentq(lambda l: mg * shp((3 * 10 ** l / (4 * math.pi * g.rho5(z, .7))) ** (1 / 3) / r5) + ms - 10 ** l * fb70(10 ** l, z), 12, 16.5, xtol=1e-7)        # solved in the papers' frame, then x q
dmax = []; h = .672; q = .7 / h
d = g.C["lcdm", "efeds", h]; cosmology.setCosmology("r2", dict(flat=True, H0=100 * h, Om0=.3, Ob0=.048, sigma8=.81, ns=.96))
for i in range(2):
    M = q * sol70(d["mg"][i] / q ** 2.5, d["mg"][i] * d["f"][i] / q ** 2.5, d["R5"][i] / q, d["z"][i]); pr = np.mean(q * lens(M, d["z"][i], q * d["BE"], h, "diemer15")[0]); a = float(d["dat"][i] - math.log10(pr)); b = J.joint([F[P0]], "lcdm", h=h)["raw"][9 + i]; dmax.append(abs(a - b)); P(f"SECOND ROUTE 2 {NAME[9 + i]}: {a:+.4f} against {b:+.4f}")
d = g.C["lcdm", "hsc", h]; co = cosmology.getCurrent(); LIN = {}
def dslin(R, z):
    """linear matter Delta Sigma per unit bias, own quadrature along the line of sight (physical M_sun / pc^2)"""
    zk = round(z, 2)
    if zk not in LIN:
        Rc = np.logspace(-2, 1.7, 90); pi = np.r_[0, np.logspace(-3, math.log10(150), 300)]; xi = co.correlationFunction(np.sqrt(Rc[:, None] ** 2 + pi ** 2).ravel(), zk).reshape(len(Rc), -1); sg = 2 * co.rho_m(0) * 1e9 * np.trapz(xi, pi, axis=1); mean = np.r_[sg[0], [2 * np.trapz(np.r_[sg[0], sg[:i + 1]] * np.r_[0, Rc[:i + 1]], np.r_[0, Rc[:i + 1]]) / Rc[i] ** 2 for i in range(1, len(Rc))]]; LIN[zk] = Rc, (mean - sg) * h * (1 + zk) ** 2 / 1e12
    Rc, v = LIN[zk]; return np.interp(np.log(R * (1 + z) * h), np.log(Rc), v)
def bias(M, c, z):
    m2 = mass_defs.changeMassDefinition(M * h, c, z, "500c", "200m")[0]; nu = 1.686 / co.sigma(co.rho_m(0) and (3 * m2 / (4 * math.pi * co.rho_m(0) * 1e9)) ** (1 / 3), z); y = math.log10(200); e = math.exp(-(4 / y) ** 4); return 1 - (1 + .24 * y * e) * nu ** (.44 * y - .88) / (nu ** (.44 * y - .88) + 1.686 ** (.44 * y - .88)) + .183 * nu ** 1.5 + (.019 + .107 * y + .19 * e) * nu ** 2.4
T = np.full((len(d["z"]), d["T"].shape[2]), np.nan)
for i in range(len(d["z"])):
    R = d[f"R{d['bin'][i]}"]; z = float(d["z"][i]); M = q * sol70(d["mg"][i] / q ** 2.5, d["mg"][i] * d["f"][i] / q ** 2.5, d["R5"][i] / q, z); ds, sg, c = lens(M, z, q * R, h, "diemer19"); T0 = d["T"][i, 3, :len(R)]; M0 = 10 ** d["L"][i, 3]; ds0, sg0, c0 = lens(M0, z, q * R, h, "diemer19"); n1, n0 = ds + bias(M, c, z) * dslin(q * R, z), ds0 + bias(M0, c0, z) * dslin(q * R, z); Lz = np.median((1 - q * n0 / T0) / (q * sg0)); T[i, :len(R)] = q * n1 / (1 - Lz * q * sg)        # Lz read off the stored grid's own reduced shear at the stored mass
a = g.hsc(d, T)[0]; b = J.joint([F[P0]], "lcdm", h=h)["raw"][7]; dmax.append(abs(a - b)); P(f"SECOND ROUTE 2 HSC outer: {a:+.4f} against {b:+.4f}"); P(f"SECOND ROUTE 2 worst difference {max(dmax):.4f} dex (limit 0.01): {'PASS' if max(dmax) <= .01 else 'FAIL'}\n")
# ---------------- selection bracket
from colossus.lss import mass_function; cosmology.setCosmology("sel", dict(flat=True, H0=70., Om0=.3, Ob0=.048, sigma8=.81, ns=.96)); lm = np.linspace(13., 15.7, 400); dn = mass_function.massFunction(10 ** lm * .7, .25, mdef="500c", model="tinker08", q_out="dndlnM"); rng = np.random.default_rng(7); n = 4000000; lM = np.interp(rng.random(n), np.cumsum(dn) / dn.sum(), lm); s = A["s"]; mean = A["a"] + A["b"] * (lM - 14); e = rng.normal(0, s, n); lL = 2 * (mean + e) - lM + rng.normal(0, .10, n); P("SELECTION, change of log10(data / prediction) if clusters are picked by X-ray luminosity (gas scatter 0.061 dex at fixed mass, 0.10 dex more in luminosity), calibrators complete / picked the same way")
for tgt in (13.7, 14.0, 14.3, 14.6, 14.9):
    lo, hi = np.quantile(lL, .3), np.max(lL)
    for _ in range(40): c = .5 * (lo + hi); lo, hi = (c, hi) if np.median(lM[lL > c]) < tgt else (lo, c)
    k = lL > lo; x, y = lM[k], e[k]; amp = 1 / (A["b"] - 1.19 / 3); a1 = math.log10(np.mean(10 ** (.8 * (x + amp * y))) / np.mean(10 ** (.8 * x))); bn = np.digitize(x, np.arange(13, 15.7, .05)); mb = np.array([y[bn == j].mean() if (bn == j).sum() > 20 else 0. for j in range(60)]); a2 = math.log10(np.mean(10 ** (.8 * (x + amp * (y - mb[bn])))) / np.mean(10 ** (.8 * x))); RES[f"sel|{tgt}"] = [a1, a2, float(y.mean())]; P(f"  median lg M500 {tgt}: {a1:+.3f} / {a2:+.3f} dex   (picked clusters hold {y.mean():+.3f} dex more gas than the mean at their mass; n {int(k.sum())})")
sel = lambda l, j: float(np.interp(l, (13.7, 14., 14.3, 14.6, 14.9), [RES[f"sel|{t}"][j] for t in (13.7, 14., 14.3, 14.6, 14.9)]))
def medm(m, h=.672):
    """median solved lg M500 of every row; None for the rows not picked by X-ray light (SPT) or not lensing (X-COP)"""
    mm = g.levels(m, h, g.Curve())[1]; d, e = g.C[m, "kids", h], g.C[m, "pointed", h]; return [float(np.median(mm["kids"][w])) for w, _ in g.krows(d)] + [float(np.median(mm["hsc"]))] * 2 + [float(v) for v in mm["efeds"]] + [float(np.median(mm["pointed"][e["row"] == r])) for r in (11, 12, 13, 14)] + [None, None]
for m in ("formb", "lcdm"):
    for j, lab in enumerate(("calibrators complete", "calibrators picked alike")): f2 = {m: {k: ([0., 0.] if l is None else [sel(l, j), 0.]) for k, l in zip(NAME, medm(m))}}; o = [J.joint([F[P0], f2], m, h=h) for h in HS]; RES[f"selrun|{m}|{lab}"] = [[x["chi2"], x["p"]] for x in o]; P(f"  {m}, primary curve with that shift on the X-ray picked rows, {lab}: chi-square {o[0]['chi2']:.2f} / {o[1]['chi2']:.2f}, p {o[0]['p']:.3f} / {o[1]['p']:.3f}")
# ---------------- the curve's own shared errors
P("\nWITH THE CURVE'S OWN SHARED ERRORS (level 0.021 dex, slope 0.025 per dex, hydrostatic scale 10 % on every row but X-COP), my own copy of the joint test, printed only")
for m in ("formb", "lcdm"):
    for h in HS:
        s0 = g.shift(m, h, g.Curve()); ex = [("curve level", (g.shift(m, h, g.Curve(lev=.0209)) - g.shift(m, h, g.Curve(lev=-.0209))) / 2), ("curve slope", (g.shift(m, h, g.Curve(slo=.0252)) - g.shift(m, h, g.Curve(slo=-.0252))) / 2), ("hydrostatic scale", g.shift(m, h, g.Curve(bias=.1)) - s0)]
        for lab, dr in (("all 17", ()), ("without XXL", ("XXL",)), ("without eFEDS", ("eFEDS 2e14", "eFEDS 5e13"))):
            r, S, T, k = parts(m, h, F[P0], extra=ex, drop=dr); x, n_, p, rt, Cv = J.evaluate(r, S, T, k); V = np.array([v[k] * z for _, v, _, z in T]).T; Si = np.linalg.inv(S[np.ix_(k, k)]); y = np.linalg.solve(V.T @ Si @ V + np.eye(len(T)), V.T @ Si @ rt); RES[f"own|{m}|{h}|{lab}"] = [x, p]; P(f"  {m:5s} h {h} {lab:13s}: chi-square {x:.2f} for {n_}, p {p:.3f}: {J.word(p)}" + ("; pulls " + ", ".join(f"{t[0]} {v:+.1f}" for t, v in zip(T, y) if abs(v) >= .7) if not dr else ""))
# ---------------- added after the graded numbers were seen (DEPARTURES.md): fairness of the two chi-squares, rows that carry the change, trend without a sample
P("\nADDED AFTER THE NUMBERS WERE SEEN, printed only. Both models with the same eFEDS row errors: standard cosmology's stored ones are half of form B's")
for lab, sh in (("stored rows", None), ("primary curve", F[P0])):
    for h in HS:
        A, B = parts("formb", h, sh), parts("lcdm", h, sh); o = []
        for me, ot in ((A, B), (B, A)): r, S, T, k = me; S2 = np.array(S, float).copy(); S2[9:11, 9:11] = np.array(ot[1])[9:11, 9:11]; o += [J.evaluate(r, S, T, k)[:3:2], J.evaluate(r, S2, T, k)[:3:2]]
        RES[f"swap|{lab}|{h}"] = o; P(f"  {lab:14s} h {h}: form B {o[0][0]:.2f} (p {o[0][1]:.3f}), with the other's errors {o[1][0]:.2f} (p {o[1][1]:.3f}); standard cosmology {o[2][0]:.2f} (p {o[2][1]:.3f}), with the other's errors {o[3][0]:.2f} (p {o[3][1]:.3f})")
P("what each row adds to the chi-square (all 17 less the fit without that row), h 0.672, stored -> primary curve")
for m in ("formb", "lcdm"):
    a_, b_ = ([J.joint(f, m, h=.672)["chi2"] - J.joint(f + [{"drop": [n]}], m, h=.672)["chi2"] for n in NAME] for f in ([], [F[P0]])); RES[f"row|{m}"] = [a_, b_]; P(f"  {m}: " + "; ".join(f"{NAME[i]} {a_[i]:.1f} -> {b_[i]:.1f}" for i in sorted(range(17), key=lambda i: -abs(b_[i] - a_[i]))[:7]))
for m in ("formb", "lcdm"): P(f"  mass trend b, {m}, h 0.672, stored -> primary: " + "; ".join(f"{lab} {J.joint([{'drop': dr}], m, h=.672)['slope'][0]:+.2f} -> {J.joint([F[P0], {'drop': dr}], m, h=.672)['slope'][0]:+.2f} +- {J.joint([F[P0], {'drop': dr}], m, h=.672)['slope'][1]:.2f}" for lab, dr in (("all", []), ("without XXL", ["XXL"]), ("without eFEDS", ["eFEDS 2e14", "eFEDS 5e13"]))))
json.dump(RES, open(os.path.join(HERE, "cld02_extra.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "cld02_extra.out"), "w").write("\n".join(OUT) + "\n")
