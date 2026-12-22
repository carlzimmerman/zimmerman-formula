#!/usr/bin/env python3
"""NWT33: the counted lump of groups and clusters. NWT28's lump counts ranked by hot gas inside R500 (eRASS1), rules in CANDIDATES.md.
    nice -n 10 python3 -B nwt33_count.py  -> nwt33_count.json / .out      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, json, math
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
B28 = os.path.join(HERE, "..", "NWT28_halo_budget", "nwt28_budget.py"); s = open(B28).read(); N = {"__file__": os.path.abspath(B28), "__name__": "nwt28_lib"}; exec(compile(s[:s.index('P("NWT28 budget.')], B28, "exec"), N)
np, lumps = N["np"], N["lumps"]
from astropy.io import fits
from scipy.optimize import least_squares
from scipy.integrate import quad
OUT = []
def P(x=""): print(x, flush=True); OUT.append(str(x))
def num(v):
    try: return float(v.strip() or "nan") if isinstance(v, str) else float(v)
    except ValueError: return float("nan")
d = fits.open(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"))[1].data; C = {k: np.array([num(v) for v in d[k]]) for k in ("BEST_Z", "PCONT", "F500", "L500", "MGAS500")}
ZG = np.linspace(0, 1.0, 2001); DC = np.concatenate([[0], np.cumsum(0.5 * (1 / np.sqrt(.315 * (1 + ZG[1:]) ** 3 + .685) + 1 / np.sqrt(.315 * (1 + ZG[:-1]) ** 3 + .685)) * np.diff(ZG))]) * 299792.458 / 70; DL = DC * (1 + ZG); ZMIN, ZMAX = 0.02, 0.25
base = (C["BEST_Z"] >= ZMIN) & (C["BEST_Z"] <= ZMAX) & (C["PCONT"] <= 0.5) & (C["MGAS500"] > 0) & (C["L500"] > 0) & (C["F500"] > 0)
def sample(flim, area=13116.0):
    ok = base & (C["F500"] >= flim); z = C["BEST_Z"][ok]; F = C["F500"][ok]; lg = np.log10(C["MGAS500"][ok] * 1e11); D = np.interp(z, ZG, DL); zm = np.minimum(np.interp(D * np.sqrt(F / flim), DL, ZG), ZMAX)
    v = lambda x: 4 * math.pi / 3 * area / 41252.96 * np.interp(x, ZG, DC) ** 3; V = v(zm) - v(ZMIN); return lg, V, (v(z) - v(ZMIN)) / V
def binned(flim, area=13116.0, w=0.2):
    lg, V, q = sample(flim, area); e = np.arange(11.0, 14.81, w); o = []
    for a in e[:-1]:
        i = (lg >= a) & (lg < a + w); n = int(i.sum())
        if n >= 10: o.append((a + w / 2, n, float((1 / V[i]).sum() / w * (.6736 / .7) ** 3), float(np.sqrt((1 / V[i] ** 2).sum()) / (1 / V[i]).sum()), float(q[i].mean())))
    return np.array(o), float(q.mean()), len(lg)
def relation(T, sc=0.15, fsub=0.0, z=0.0, L=None):
    """lg Mgas = a + b x + c x^2, x = lg M200 - 14.5; returns grid of lg Mgas, mean lg M200 at fixed lg Mgas, parameters, worst miss"""
    l, n = (lumps(fsub=fsub, z=z) if L is None else L)[:2]; x = np.arange(12.5, 16.0, 0.01); nf = np.exp(np.interp(x, l, np.log(np.maximum(n, 1e-300)))); f = lambda p: p[0] + p[1] * (x - 14.5) + p[2] * (x - 14.5) ** 2
    m = lambda p, g: np.exp(-0.5 * ((g[:, None] - f(p)[None]) / sc) ** 2) @ nf * 0.01 / (sc * math.sqrt(2 * math.pi)); er = np.hypot(T[:, 3], 0.10); q = least_squares(lambda p: np.log(np.maximum(m(p, T[:, 0]), 1e-300) / T[:, 2]) / er, [13.6, 1.1, 0.0])
    g = np.arange(11.0, 15.01, 0.05); W = nf[None] * np.exp(-0.5 * ((g[:, None] - f(q.x)[None]) / sc) ** 2); return g, (W @ x) / W.sum(1), q.x, float(np.max(np.abs(m(q.x, T[:, 0]) / T[:, 2] - 1))), float(q.cost * 2)
def carry(g, y, lo): k = g < lo; j = (g >= lo - 1e-9) & (g <= lo + 0.5 + 1e-9); sl = np.polyfit(g[j], y[j], 1)[0]; y = y.copy(); y[k] = np.interp(lo, g, y) + sl * (g[k] - lo); return y, sl
if __name__ == "__main__":
    P("NWT33: the counted lump of groups and clusters. Information only; kappa = 1/2, 5.41 and L* FITTED"); FL = (30, 50, 100, 200, 300, 500); ch = None          # 1e-14 erg/s/cm2
    for f in FL:
        T, q, n = binned(f); P(f"  flux limit {f / 10:.0f}e-13: {n} systems, mean V/Vmax {q:.3f}")
        if ch is None and 0.45 <= q <= 0.55: ch = f
    P(f"  chosen: {ch / 10:.0f}e-13"); T, _, _ = binned(ch); us = (T[:, 4] >= .40) & (T[:, 4] <= .60)
    for t, u in zip(T, us): P(f"    lg Mgas500 {t[0]:.1f}: {int(t[1])} systems, {t[2]:.2e} per dex per Mpc3 +- {100 * t[3]:.0f} per cent, V/Vmax {t[4]:.2f} {'usable' if u else 'NOT usable'}")
    lo = T[us][0, 0] - 0.1; TU = T[us]; g, y, p, miss, c2 = relation(TU); y, sl = carry(g, y, lo); P(f"  usable down to lg Mgas500 {lo:.1f}; relation {p.round(3)}, worst miss {100 * miss:.0f} per cent, chi2 {c2:.1f} on {len(TU)} bins; below it: straight line, slope {sl:.2f}")
    SH = (12.0, 12.3, 12.6, 13.0, 13.4, 13.8, 14.1); at = lambda yy: [float(np.interp(v, g, yy)) for v in SH]; P("  lg Mgas500                                   " + " ".join(f"{v:7.1f}" for v in SH)); VAR = {"used": at(y)}
    def show(nm, yy): VAR[nm] = at(yy); P(f"  {nm:44s} " + " ".join(f"{v:7.2f}" for v in at(yy)))
    show("lg M200, used", y); cv = lambda T_, **kw: carry(*relation(T_, **kw)[:2], lo)[0]
    show("all bins with 10 systems, usable or not", relation(T)[1]); show("scatter 0.10", cv(TU, sc=.10)); show("scatter 0.25", cv(TU, sc=.25)); show("half the sub-lumps", cv(TU, fsub=.5)); show("lumps of z 0.3", cv(TU, z=.3)); T2 = TU.copy(); T2[:, 2] *= 13116 / 20626; show("area 20,626", cv(T2))
    nx = FL[min(FL.index(ch) + 1, len(FL) - 1)]; T3 = binned(nx)[0]; T3 = T3[T3[:, 0] > lo]; show("next flux limit", cv(T3)); T4 = TU[TU[:, 0] > 13.2]; show("heavy bins only (13.3 up), carried down", carry(*relation(T4)[:2], 13.2)[0]); fs = np.log10(6.41 * 1.13 * 1.35) + g; show("fair share: 6.41 x 1.13 Mgas500 x 1.35 (R200)", fs)
    P("  implied gas share of the used lump inside R500 (M500 = M200 / 1.4): " + " ".join(f"{10 ** (v - w) * 1.4:.3f}" for v, w in zip(SH, at(y)))); J = json.load(open(os.path.join(HERE, "..", "NWT28_halo_budget", "nwt28_budget.json")))
    json.dump(dict(lgMgas=g.tolist(), lgM200=y.tolist(), usable_from=lo, flim=ch, bins=T.tolist(), fit=p.tolist(), miss=miss, slope_below=sl, variants=VAR, show=SH, gal_lgMb=J["lgMb"], gal_lgM200=J["lgM200"]["a"]), open(os.path.join(HERE, "nwt33_count.json"), "w"), default=float); open(os.path.join(HERE, "nwt33_count.out"), "w").write("\n".join(OUT) + "\n")
