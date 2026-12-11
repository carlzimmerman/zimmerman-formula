#!/usr/bin/env python3
"""MMR1 main (FROZEN_CRITERIA.md, 222076ffe0, committed alone first): R = M_obs / M_B (form B's law on the baryons alone)
across SPARC, KiDS-ISO, SLACS, KiDS-G11a, G13a and X-COP, against five variables; the frozen curve test; brackets; MUTATE;
plots. Reads mmr1_kids.json and mmr1_clusters.json (this lane), SLX1's script text (exec'd up to its main grade), QX8's
SPARC loader text, the record's X-COP files and RGK1's layout table. No network.
    nice -n 15 python3 -I -B mmr1_main.py   -> mmr1_main.json / mmr1_main.out / mmr1_R_vs_X_<footing>.png
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import json, math, os, sys, time, resource, io, contextlib
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import lsq_linear
from scipy.stats import spearmanr
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
T0 = time.time(); OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
RES = dict(lane="MMR1", criteria="222076ffe0", checks={}, points={}, tests={}, words={}, brackets={}, mutate={}, dropped={},
           note="Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.")
def jd(o):
    if hasattr(o, "tolist"): return o.tolist()
    if isinstance(o, (np.floating, np.integer)): return float(o)
    if isinstance(o, np.bool_): return bool(o)
    return str(o)
def save():
    RES["peak_rss_GB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30; RES["wall_s"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, "mmr1_main.json"), "w"), indent=1, default=jd)
    open(os.path.join(HERE, "mmr1_main.out"), "w").write("\n".join(OUT) + "\n")
def chk(name, ok, **kw):
    RES["checks"][name] = dict(pass_=bool(ok), **kw); P(f"CHECK {name}: {'PASS' if ok else 'FAIL'} {json.dumps(kw, default=jd)}")

G = 6.67430e-11; MSUN = 1.98847e30; KPC = 3.0856775814913673e19; MPC = 1e3 * KPC; PC = KPC / 1e3; LN10 = math.log(10.0)
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FOOTS = ("canonical", "alt")
SETS = ("SPARC", "KiDS-ISO", "SLACS", "KiDS-G11a", "G13a", "X-COP")
VARS = ("Mb_tot", "Sigma_b", "yN", "V_b", "r_over_rta")
VLAB = {"Mb_tot": "log M_b,tot [Msun]", "Sigma_b": "log Sigma_b(<r) [Msun/pc^2]", "yN": "log g_N/a0 at r", "V_b": "log V_b(r) [km/s]", "r_over_rta": "log r / r_ta"}
def nu(y): return 0.5 + np.sqrt(0.25 + 1.0 / np.maximum(np.asarray(y, float), 1e-300))

# ---------------------------------------------------------------- r_ta from RGK1's layout table (variant c), xta an exact power law in M_b
LT = np.load(os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule", "rgk1_layout.npz"))
LFO, LVA, LMG, LZG = list(LT["foots"]), list(LT["variants"]), LT["LMG"], LT["ZG"]
XTA_FIT = {}
for f in FOOTS:
    for zi, z in enumerate(LZG):
        y = np.log10(LT["xta"][LFO.index(f), LVA.index("c"), :, zi]); b, a = np.polyfit(LMG, y, 1)
        XTA_FIT[(f, zi)] = (a, b, float(np.max(np.abs(a + b * LMG - y))))
mx = max(v[2] for v in XTA_FIT.values()); sl = [v[1] for v in XTA_FIT.values()]
chk("K_rta_powerlaw", mx < 1e-3, max_dev_dex=mx, slope_min=min(sl), slope_max=max(sl))
def r_ta_mpc(f, Mb_msun, z):
    zi = int(np.argmin(np.abs(LZG - z))); a, b, _ = XTA_FIT[(f, zi)]; lg = math.log10(Mb_msun)
    return 10 ** (a + b * lg) * math.sqrt(G * Mb_msun * MSUN / A0[f]) / MPC

def point(set_, name, R, sig, Mb_tot, Mb_r, r_m, f, z, N_obj=1, **extra):
    """variables from M_b,tot (Msun), M_b(<r) (Msun) and r (m)"""
    y = G * Mb_r * MSUN / r_m ** 2 / A0[f]
    d = dict(set=set_, name=name, R=float(R), sig=float(sig), N_obj=int(N_obj), z=float(z), r_kpc=r_m / KPC,
             Mb_tot=float(Mb_tot), Sigma_b=float(Mb_r / (math.pi * (r_m / PC) ** 2)), yN=float(y),
             V_b=float(math.sqrt(G * Mb_r * MSUN / r_m) / 1e3), r_over_rta=float(r_m / MPC / r_ta_mpc(f, Mb_tot, z)))
    d.update(extra); return d

# ---------------------------------------------------------------- SLACS: SLX1's own functions
SLX = os.path.join(REPO, "closure_2026_12_11", "SLX1_strong_lens_fdm", "slx1.py"); src = open(SLX).read()
S_ = {"__file__": SLX, "__name__": "slx1_lib"}; os.environ["MUTATE"] = "0"
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:src.index("# ---------------------------------------------------------------- main grade")], SLX, "exec"), S_)
chk("K0_SLX1_internal", all(S_["K"].values()), **{k: bool(v) for k, v in S_["K"].items()})
SL = S_["S"]; boost, lensM, Fk, yE, M3D = S_["boost"], S_["lensM"], S_["Fk"], S_["yE"], S_["M3D"]
def slacs(f, imf, band="V"):
    fk, ek = Fk(imf); rel = np.array([d[ek] / d[fk] for d in SL]); relmed = float(np.nanmedian(rel)); pts = []
    for d in SL:
        Ms = lensM(d, imf); Re = d["Re_" + band]; Rm = d["RE"] * KPC
        B = boost(Ms, Re, A0[f], Rm, "B"); F = d[fk]; r = d[ek] / F if np.isfinite(d[ek]) and d[ek] > 0 else relmed
        M3 = Ms / MSUN * float(M3D(np.array([d["RE"] / Re]))[0])
        pts.append(point("SLACS", d["name"], 1.0 / (F * B), r / LN10, Ms / MSUN, M3, Rm, f, d["zl"], FB=F * B))
    return pts
SLX_REF = {("canonical", "Chabrier"): 0.537, ("alt", "Chabrier"): 0.559, ("canonical", "Salpeter"): 0.857, ("alt", "Salpeter"): 0.884}

# ---------------------------------------------------------------- SPARC: QX8's loader text
QX8 = os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field", "qx8.py"); qs = open(QX8).read()
QN = {"np": np, "os": os, "math": math, "DATA": os.path.join(REPO, "real_research", "data"), "KPC_S": 3.0857e19, "UPS": np.round(np.arange(0.30, 1.2001, 0.01), 2)}
exec(compile(qs[qs.index("def load_sparc():"):qs.index("def fit_one(q, lgp):")], QX8, "exec"), QN)
GALS = QN["load_sparc"](); IU = int(np.where(QN["UPS"] == 0.50)[0][0])
def sparc(f):
    pts, drop = [], []
    for g in GALS:
        m = g["meta"]
        if not (m["Q"] <= 2 and m["Inc"] >= 30): continue
        ok = np.where(g["OK"][:, IU])[0]
        if len(ok) == 0: drop.append(g["name"]); continue
        j = ok[np.argmax(g["R"][ok])]; r = g["Rm"][j]; gb = g["GB"][j, IU]; go = g["GO"][j]
        Mb_tot = (0.5 * m["L36"] + 1.33 * m["MHI"]) * 1e9
        if not (Mb_tot > 0): drop.append(g["name"]); continue
        R = go / (gb * nu(gb / A0[f])); sig = 2 * max(g["eV"][j], 1.0) / max(g["Vobs"][j], 1.0) / LN10
        pts.append(point("SPARC", g["name"], R, sig, Mb_tot, gb * r ** 2 / G / MSUN, r, f, 0.0))
    return pts, drop

# ---------------------------------------------------------------- X-COP: the record's files
XD = os.path.join(REPO, "real_research", "data", "xcop"); XJ = json.load(open(os.path.join(XD, "xcop_r500_ettori2019.json")))
def xcop(f, fstar=0.034, measured_stars=False):
    pts, kx = [], []
    for n, v in sorted(XJ.items()):
        ph, pg, ps = (os.path.join(XD, n, f"{n}_{s}.fits") for s in ("hydro_mass", "fgas_profile", "mstar"))
        if not (os.path.exists(ph) and os.path.exists(pg)): continue
        r5 = v["R500"] * 1e3                                                   # kpc
        h = fits.open(ph)[1].data; Mobs = float(np.interp(r5, h["RADIUS"], h["M_FORW"])); eM = float(np.interp(r5, h["RADIUS"], h["EM_FORW"]))
        with fits.open(pg) as hh: g = hh[1].data; rg = hh[1].header["R500"]
        Mg = float(np.interp(r5, g["RADIUS"] * rg, g["MGAS"]))
        if measured_stars and os.path.exists(ps):
            with fits.open(ps) as hs: s = hs[1].data; rs = hs[1].header["R500"]
            Mb = Mg + float(np.interp(r5 / rs, s["RADIUS"], s["MSTAR"])); st = "measured"
        else: Mb = Mg * (1 + fstar); st = f"f* {fstar}"
        rm = r5 * KPC; MB = Mb * nu(G * Mb * MSUN / rm ** 2 / A0[f])
        kx.append(Mobs / (v["M500"] * 1e14))
        pts.append(point("X-COP", n, Mobs / MB, eM / Mobs / LN10, Mb, Mb, rm, f, v["z"], stars=st))
    return pts, kx

# ---------------------------------------------------------------- KiDS and G13a: this lane's chain outputs
KJ = json.load(open(os.path.join(HERE, "mmr1_kids.json"))); CJ = json.load(open(os.path.join(HERE, "mmr1_clusters.json")))
for k, v in KJ["checks"].items(): chk(f"from_kids|{k}", v["pass_"], **{a: b for a, b in v.items() if a != "pass_"})
for k, v in CJ["checks"].items(): chk(f"from_clusters|{k}", v["ok"], **{a: b for a, b in v.items() if a != "ok"})
def kids(f):
    pts, drop = [], []
    for q in KJ["points"][f]:
        if not (q["R"] > 0): drop.append(f"{q['window']} bin {q['bin']}"); continue
        Mb = 10 ** q["lgMb"]; rm = q["r_Mpc"] * MPC
        pts.append(point(q["set"], f"{q['window']}|bin{q['bin']}", q["R"], q["sigma_A"] / q["R"] / LN10, Mb, Mb, rm, f, q["z"], N_obj=q["N_obj"], R_newton=q["R_newton"]))
    return pts, drop
EDG = np.logspace(np.log10(0.15), np.log10(3.0), 9); RC = np.sqrt(EDG[1:] * EDG[:-1]); OUTB = [6, 7]
RLOG = np.array(CJ["rlog_mpc"])
LOGC = {}
for s in CJ["log"]: LOGC[(s["i"], s["hk"], s["foot"])] = s                      # last call per cluster (the graded one)
def g13a(f, fs="0.034", hk="h0672", keys=("G-OUT-M1", "G-OUT-M2", "G-OUT-M3")):
    cell = CJ["chain"][f"LAW|{fs}"]["cells"][f][hk]; newt = CJ["chain"]["NEWTON|0.034"]["cells"][f][hk]; pts = []
    for t, key in enumerate(keys):
        c = cell[key]; R = c["meas"] / c["pred"]; sig = c["s"] / c["meas"] / LN10
        rows = [s for (i, h, ft), s in LOGC.items() if h == hk and ft == f and s["T3M"] == t]
        W, V = [], {k: [] for k in VARS}
        for s in rows:
            C = np.array(s["C"]); w = float(C[OUTB].sum())
            if not (w > 0): continue
            r = math.exp(float((C[OUTB] * np.log(RC[OUTB])).sum() / C[OUTB].sum()))
            Mbr = float(np.exp(np.interp(math.log(r), np.log(RLOG), np.log(np.maximum(s["Mb_rlog"], 1e-30)))))
            Mb5 = float(np.exp(np.interp(math.log(s["R500_mpc"]), np.log(RLOG), np.log(np.maximum(s["Mb_rlog"], 1e-30)))))
            q = point("G13a", "", 1.0, 0.0, Mb5, Mbr, r * MPC, f, s["z"]); W.append(w)
            for k in VARS: V[k].append(math.log(q[k]))
        W = np.array(W); agg = {k: float(math.exp((W * np.array(V[k])).sum() / W.sum())) for k in VARS}
        pts.append(dict(set="G13a", name=key, R=R, sig=sig, N_obj=len(W), z=float(np.median([s["z"] for s in rows])), r_kpc=None, **agg,
                        R_newton=newt[key]["meas"] / newt[key]["pred"]))
    return pts

# ---------------------------------------------------------------- the curve test
NK = 5
def basis(x, t):
    D = t[1] - t[0]; H = np.empty((len(x), NK))
    H[:, 0] = 1.0
    H[:, 1] = np.minimum(x - t[0], D)
    for k in range(2, NK - 1): H[:, k] = np.clip(x - t[k - 1], 0.0, D)
    H[:, NK - 1] = np.maximum(x - t[NK - 2], 0.0)
    return H
def wfit(x, y, v, t, sgn):
    H = basis(x, t); w = 1 / np.sqrt(v); lb = np.full(NK, -np.inf); ub = np.full(NK, np.inf)
    if sgn > 0: lb[1:] = 0.0
    else: ub[1:] = 0.0
    r = lsq_linear(H * w[:, None], y * w, bounds=(lb, ub), method="bvls")
    return r.x
def fit(x, y, s, n, t=None):
    t = np.linspace(x.min(), x.max(), NK - 1) if t is None else t
    best = None
    for sgn in (+1, -1):
        for si in np.arange(0.0, 0.8001, 0.0025):
            v = s ** 2 + si ** 2 / n; p = wfit(x, y, v, t, sgn); m = basis(x, t) @ p
            L = float(np.sum((y - m) ** 2 / v + np.log(v)))
            if best is None or L < best["L"]: best = dict(L=L, sint=float(si), sgn=sgn, p=p, t=t)
    return best
def pred(F, x): return basis(np.asarray(x, float), F["t"]) @ F["p"]
def zpull(y, m, v): w = 1 / v; return float(np.sum(w * (y - m)) / math.sqrt(np.sum(w)))
def curve_test(pts, var):
    x = np.log10(np.array([p[var] for p in pts])); y = np.log10(np.array([p["R"] for p in pts]))
    s = np.array([p["sig"] for p in pts]); n = np.array([p["N_obj"] for p in pts], float); lab = np.array([p["set"] for p in pts])
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(s); x, y, s, n, lab = x[ok], y[ok], s[ok], n[ok], lab[ok]
    F = fit(x, y, s, n); v = s ** 2 + F["sint"] ** 2 / n; m = pred(F, x)
    out = dict(var=var, n=int(len(x)), sigma_int=F["sint"], sign=F["sgn"], knots=F["t"].tolist(), params=F["p"].tolist(),
               chi2dof_noint=float(np.sum((y - m) ** 2 / s ** 2) / max(len(x) - NK, 1)), sets={})
    rho, pv = spearmanr(x, y); out.update(spearman_rho=float(rho), spearman_p=float(pv))
    fails_b, fails_c = [], []
    for st in SETS:
        k = lab == st
        if not k.any(): continue
        zs = zpull(y[k], m[k], v[k]); r_s = spearmanr(x[k], y[k])[0] if k.sum() > 2 else float("nan")
        F2 = fit(x[~k], y[~k], s[~k], n[~k]); v2 = s[k] ** 2 + F2["sint"] ** 2 / n[k]; zl = zpull(y[k], pred(F2, x[k]), v2)
        inside = float(np.mean((x[k] >= x[~k].min()) & (x[k] <= x[~k].max()))); ev = inside >= 0.5
        out["sets"][st] = dict(n=int(k.sum()), z_pull=zs, z_loo=zl, loo_inside_frac=inside, loo_evaluable=ev, sint_others=F2["sint"],
                               mean_logR=float(np.mean(y[k])), x_range=[float(x[k].min()), float(x[k].max())], spearman_in_set=float(r_s))
        if abs(zs) > 3: fails_b.append(st)
        if ev and abs(zl) > 3: fails_c.append(st)
    a = F["sint"] <= 0.20; d = abs(rho) >= 0.3 and pv < 1e-3
    out.update(a_sint=bool(a), b_fail=fails_b, c_fail=fails_c, d_spearman=bool(d), one_curve=bool(a and not fails_b and not fails_c and d))
    return out
def word(tests, nsets):
    if nsets < 5: return "NOT EVALUABLE", None
    passing = sorted([t for t in tests.values() if t["one_curve"]], key=lambda t: t["sigma_int"])
    if passing: return f"ONE CURVE ({passing[0]['var']})", passing[0]["var"]
    return "NO SINGLE CURVE", None

# ---------------------------------------------------------------- assemble and grade
K0ok = all(v["pass_"] for k, v in RES["checks"].items() if k.startswith(("from_", "K0_SLX1")))
CELLS = {}
for f in FOOTS:
    for imf in ("Chabrier", "Salpeter"):
        sl = slacs(f, imf); med = float(np.median([p["FB"] for p in sl]))
        chk(f"K0_SLACS|{f}|{imf}", abs(med - SLX_REF[(f, imf)]) <= 0.002, median_FB=med, ref=SLX_REF[(f, imf)])
        CELLS[(f, imf)] = sl
K0ok = K0ok and all(RES["checks"][f"K0_SLACS|{f}|{i}"]["pass_"] for f in FOOTS for i in ("Chabrier", "Salpeter"))
def assemble(f, imf="Chabrier", fs="0.034", xstars=False):
    sp, d1 = sparc(f); kd, d2 = kids(f); xc, kx = xcop(f, float(fs), xstars)
    pts = sp + [p for p in kd if p["set"] == "KiDS-ISO"] + CELLS[(f, imf)] + [p for p in kd if p["set"] == "KiDS-G11a"] + g13a(f, fs) + xc
    return pts, dict(sparc_dropped=d1, kids_dropped=d2, xcop_M_over_M500=kx)
def grade(f, **kw):
    pts, info = assemble(f, **kw); ns = len({p["set"] for p in pts})
    tests = {v: curve_test(pts, v) for v in VARS}; w, best = word(tests, ns if K0ok else 0)
    return pts, info, tests, w, best
def show(f, tests):
    for v, t in tests.items():
        P(f"   {v:11s} sigma_int {t['sigma_int']:.3f} sign {t['sign']:+d} Spearman {t['spearman_rho']:+.3f} (p {t['spearman_p']:.1e}) chi2/dof(no int) {t['chi2dof_noint']:.1f}"
          f" | b fail {t['b_fail']} | c fail {t['c_fail']} -> {'ONE CURVE' if t['one_curve'] else 'no'}")
        P("       " + "; ".join(f"{s} z {d['z_pull']:+.1f} loo {d['z_loo']:+.1f}{'' if d['loo_evaluable'] else '(x)'}" for s, d in t["sets"].items()))

P("MMR1 main. R = M_obs / M_B (form B's law on baryons alone). Adopts nothing; changes no gate word.")
P(f"K0 summary: {'ALL PASS' if K0ok else 'A K0 FAILS'}")
PRIM = {}
for f in FOOTS:
    pts, info, tests, w, best = grade(f)
    PRIM[f] = (pts, tests, best)
    RES["points"][f] = pts; RES["tests"][f] = tests; RES["words"][f] = w; RES["dropped"][f] = {k: v for k, v in info.items() if k != "xcop_M_over_M500"}
    if f == "canonical":
        kx = np.array(info["xcop_M_over_M500"]); RES["checks"]["K_XCOP_M500"] = dict(pass_=True, median=float(np.median(kx)), min=float(kx.min()), max=float(kx.max()))
        P(f"K-XCOP M_FORW(<R500) / M500(Ettori 2019): median {np.median(kx):.3f} [{kx.min():.3f}, {kx.max():.3f}]")
    P(f"\n== {f} (primary: SLACS Chabrier, f* 0.034, h0672): {len(pts)} points")
    for st in SETS:
        q = [p for p in pts if p["set"] == st]
        if q:
            lr = np.log10([p["R"] for p in q])
            P(f"   {st:10s} n {len(q):3d} R median {10 ** np.median(lr):.3f} [16-84: {10 ** np.percentile(lr, 16):.3f}, {10 ** np.percentile(lr, 84):.3f}]"
              f"  yN median {np.median([p['yN'] for p in q]):.3g}  Mb_tot median {np.median([p['Mb_tot'] for p in q]):.3g}  r/r_ta median {np.median([p['r_over_rta'] for p in q]):.3g}")
    sp = [p for p in pts if p["set"] == "SPARC"]; RES["checks"][f"K_SPARC|{f}"] = dict(pass_=True, median_R=float(np.median([p["R"] for p in sp])))
    show(f, tests); P(f"   WORD [{f}]: {w}")
    save()

# ---------------------------------------------------------------- brackets
P("\n== brackets (word per footing)")
for f in FOOTS:
    for lab, kw in (("B1 SLACS Salpeter", dict(imf="Salpeter")), ("B2 f* 0.0615 (G13a, X-COP)", dict(fs="0.0615")), ("B3 X-COP measured stars", dict(xstars=True))):
        pts, info, tests, w, best = grade(f, **kw)
        RES["brackets"][f"{f}|{lab}"] = dict(word=w, tests={v: {k: t[k] for k in ("sigma_int", "b_fail", "c_fail", "spearman_rho", "one_curve")} for v, t in tests.items()},
                                             set_R_median={st: float(np.median([p["R"] for p in pts if p["set"] == st])) for st in SETS if any(p["set"] == st for p in pts)})
        P(f"   [{f}] {lab}: {w}; " + "; ".join(f"{v} s {t['sigma_int']:.3f} b{t['b_fail']} c{t['c_fail']}" for v, t in tests.items()))
    frag = any(RES["brackets"][f"{f}|{lab}"]["word"] != RES["words"][f] for lab in ("B1 SLACS Salpeter", "B2 f* 0.0615 (G13a, X-COP)", "B3 X-COP measured stars"))
    RES["words"][f + "_final"] = RES["words"][f] + (", FRAGILE" if frag else "")
    P(f"   FINAL WORD [{f}]: {RES['words'][f + '_final']}")
save()

# ---------------------------------------------------------------- beside (no word): G13a INNER / MID keys, h0686, SLACS I band
P("\n== beside (no word)")
for f in FOOTS:
    cell = CJ["chain"]["LAW|0.034"]["cells"][f]
    for hk in ("h0672", "h0686"):
        P(f"   [{f}|{hk}] G13a law-only R = meas/pred: " + "; ".join(f"{k} {v['meas'] / v['pred']:.3f} (+-{v['s'] / v['pred']:.3f})" for k, v in cell[hk].items()))
    sI = slacs(f, "Chabrier", "I"); P(f"   [{f}] SLACS I band Chabrier R median {np.median([p['R'] for p in sI]):.3f}")
    RES["brackets"][f"{f}|beside_G13a_all_keys"] = {hk: {k: dict(R=v["meas"] / v["pred"], sR=v["s"] / v["pred"]) for k, v in cell[hk].items()} for hk in ("h0672", "h0686")}
save()

# ---------------------------------------------------------------- MUTATE: permute (y, sigma, N_obj) across all pooled points
P("\n== MUTATE: 200 permutations of (R, sigma, N_obj) across the pooled points, primary cell")
rng = np.random.default_rng(20261211)
for f in FOOTS:
    pts, tests, best = PRIM[f]
    var = best or min(tests, key=lambda v: tests[v]["sigma_int"])
    still = 0; NP = 200
    for _ in range(NP):
        perm = rng.permutation(len(pts)); sh = []
        for p, j in zip(pts, perm):
            q = dict(p); q["R"], q["sig"], q["N_obj"] = pts[j]["R"], pts[j]["sig"], pts[j]["N_obj"]; sh.append(q)
        still += curve_test(sh, var)["one_curve"]
    frac = still / NP; RES["mutate"][f] = dict(variable=var, n_perm=NP, still_one_curve=frac, bites=bool(frac <= 0.05), primary_word=RES["words"][f])
    P(f"   [{f}] variable {var}: still ONE CURVE in {frac:.3f} of permutations -> {'BITES' if frac <= 0.05 else 'DOES NOT BITE'}")
    save()

# ---------------------------------------------------------------- K-plant (post hoc, DEPARTURES D1): can the test say ONE CURVE?
# Each variable's own primary monotone fit is planted as the truth at the real x, with the real per-point errors and an
# intrinsic scatter 0.10 dex / sqrt(N_obj); 50 draws per variable and footing. Information only; does not change the word.
P("\n== K-plant (D1, post hoc): planted one-variable curve, real x and errors, sigma_int 0.10 dex")
rngp = np.random.default_rng(20261212); RES["plant"] = {}
for f in FOOTS:
    pts, tests, best = PRIM[f]
    for v in VARS:
        t = tests[v]; Fp = dict(t=np.array(t["knots"]), p=np.array(t["params"])); hits = 0; ND = 50
        for _ in range(ND):
            sh = []
            for p in pts:
                q = dict(p); sd = math.sqrt(p["sig"] ** 2 + 0.10 ** 2 / p["N_obj"])
                q["R"] = 10 ** (float(pred(Fp, [math.log10(p[v])])[0]) + rngp.normal(0, sd)); sh.append(q)
            hits += curve_test(sh, v)["one_curve"]
        RES["plant"][f"{f}|{v}"] = hits / ND; P(f"   [{f}] {v}: planted curve read ONE CURVE in {hits / ND:.2f} of {ND} draws")
    save()

# ---------------------------------------------------------------- plots
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
COL = {"SPARC": "#9aa0a6", "KiDS-ISO": "#1f77b4", "SLACS": "#d62728", "KiDS-G11a": "#17becf", "G13a": "#9467bd", "X-COP": "#ff7f0e"}
for f in FOOTS:
    pts, tests, best = PRIM[f]
    fig, ax = plt.subplots(1, 5, figsize=(24, 5.2), sharey=True)
    for a, v in zip(ax, VARS):
        for st in SETS:
            q = [p for p in pts if p["set"] == st]
            if not q: continue
            x = np.log10([p[v] for p in q]); y = np.log10([p["R"] for p in q]); e = [p["sig"] for p in q]
            big = st in ("KiDS-ISO", "KiDS-G11a", "G13a")
            a.errorbar(x, y, yerr=e, fmt="s" if big else "o", ms=7 if big else 3, color=COL[st], alpha=0.9 if big else 0.55, lw=0.8, label=st)
        t = tests[v]; xx = np.linspace(min(t["knots"]) - 0.2, max(t["knots"]) + 0.2, 200)
        Fp = dict(t=np.array(t["knots"]), p=np.array(t["params"])); a.plot(xx, pred(Fp, xx), "k-", lw=1.5)
        a.axhline(0, color="k", ls=":", lw=0.8); a.set_xlabel(VLAB[v])
        a.set_title(f"{v}: s_int {t['sigma_int']:.2f}, rho {t['spearman_rho']:+.2f}\nfails {sorted(set(t['b_fail'] + t['c_fail'])) or 'none'}", fontsize=9)
    ax[0].set_ylabel("log R = log M_obs / M_B(baryons, law only)"); ax[0].legend(fontsize=8, loc="upper left")
    fig.suptitle(f"MMR1 {f} footing (a0 {A0[f]:.4e}); SLACS Chabrier, f* 0.034, h0672. Word: {RES['words'][f + '_final']}", fontsize=11)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, f"mmr1_R_vs_X_{f}.png"), dpi=110); plt.close(fig)
P(f"\nplots: mmr1_R_vs_X_canonical.png, mmr1_R_vs_X_alt.png")
P(f"done ({time.time() - T0:.0f} s, peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30:.2f} GB). Information only; adopts nothing.")
save()
