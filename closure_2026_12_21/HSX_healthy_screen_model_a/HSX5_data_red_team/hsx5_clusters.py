#!/usr/bin/env python3
"""HSX5 Q3(a): Pal 3, Crater and Pyxis against model A's 30 pc switch.  python3 hsx5_clusters.py [MUTATE]
Code copied from SHO31 (own filter, pull, Plummer, the extended-body test) and PAL1 (Milky Way field, tracer Jeans, CFG334
binary generator, Monte Carlo likelihood), PAL1 exec'd read-only from its source slices exactly as SHO31 does.
Statistic 1 = the record's (SHO31) log chi2; statistic 2 = PAL1's binary Monte Carlo p, Fisher-combined.
MUTATE: the switch is removed (model A becomes the bare law); the cluster word must change -> exit 1."""
import os, sys, json, math, io, contextlib, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); sys.path.insert(0, HERE)
rel = lambda p: os.path.join(REPO, p)
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.stats import chi2 as CHI2, norm
import hsx5_own as own
from hsx5_own import A0, AU, PC, G, MSUN, nu1, newt_of_total
np.seterr(all="ignore")
MUT = "MUTATE" in sys.argv; TAG = "_MUTATE" if MUT else ""; OUT = []; FAILS = []; T0 = time.time()
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: FAILS.append(n)
FT = (("can", "canonical", 6.978, (0.049, 0.12, 0.280)), ("alt", "alt", 7.234, (0.038, 0.12, 0.216)))
P(f"HSX5 clusters{TAG}. Information only; footings never pooled; kappa = 1/2, 5.41, L* FITTED")

# ------------------------------------------------------------------ SHO31's extended-body code (copied verbatim, length_pc parameterised)
GG, GW = np.polynomial.legendre.leggauss(96); GM_, GWM = np.polynomial.legendre.leggauss(64)
def filt(r, m, xi):
    if xi <= 0: return m
    S = CubicSpline(np.log(r), m); out = np.empty_like(m); b0 = 0.02 * xi
    def one(b):
        lo, hi = max(0.0, b - 9 * xi), b + 9 * xi; e = np.linspace(lo, hi, 4); tot = 0
        for q in range(3):
            a = e[q] + (GG + 1) / 2 * (e[q + 1] - e[q]); w = GW * (e[q + 1] - e[q]) / 2; em = np.exp(-((a - b) / xi) ** 2 / 2); ep = np.exp(-((a + b) / xi) ** 2 / 2); c = 1 / (np.sqrt(2 * np.pi) * xi)
            dW = c * (ep - em) + (xi / np.sqrt(2 * np.pi)) * ((em - ep) / a ** 2 + ((a - b) * em - (a + b) * ep) / (a * xi ** 2)); ma = np.where(a < r[0], m[0] * (a / r[0]) ** 3, S(np.log(np.clip(a, r[0], r[-1])))); tot += np.sum(w * ma * (-dW))
        return tot
    small = None
    for i, b in enumerate(r):
        if b < b0:
            if small is None: small = one(b0)
            out[i] = small * (b / b0) ** 3
        else: out[i] = one(b)
    return out
def pull(r, m, xi, ye):
    mk = filt(r, m, xi); g = mk / r ** 2; Y = np.sqrt(g[:, None] ** 2 + ye * ye + 2 * g[:, None] * ye * GM_); n = nu1(Y); ne = nu1(ye) if ye > 0 else 0
    F = r ** 2 * 0.5 * ((n * (g[:, None] + ye * GM_) - ne * ye * GM_) @ GWM); return (m + filt(r, F, xi)) / r ** 2
def length_pc(X, l_near, lhi, xc):
    lo = l_near * 1e3 * AU / PC; h = lo if MUT else lhi; return math.sqrt(lo * lo + (h * h - lo * lo) * math.exp(-(X / xc) ** 2))

# ------------------------------------------------------------------ PAL1 slices, exec'd read-only (as SHO31)
PS = open(rel("closure_2026_12_07/PAL1_outer_halo_globulars/pal1.py")).read(); argv = sys.argv; sys.argv = [argv[0]]
ns = {"__file__": rel("closure_2026_12_07/PAL1_outer_halo_globulars/pal1.py"), "__name__": "slice"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(PS[:PS.index("# ------------------------------------------------------------------ K2 Newton limit")], ns); ns["UPSG"] = np.geomspace(0.1, 8.0, 15)
    exec(PS[PS.index("# ------------------------------------------------------------------ binaries and likelihoods"):PS.index("# ------------------------------------------------------------------ words")], ns)
sys.argv = argv
check("pal1_slices", len(ns["CHK"]) >= 3 and all(v["ok"] for v in ns["CHK"].values()), "PAL1's own checks inside the slices pass: " + ", ".join(ns["CHK"]))
RR = np.geomspace(1e-3, 3e3, 260); jeans_t = ns["jeans_t"]; g_of = ns["g_of"]; kpc = ns["kpc"]
def plum(am_pc, Mtot, a0): return G * Mtot * MSUN / (a0 * (am_pc * PC) ** 2) * RR ** 3 / (1 + RR ** 2) ** 1.5

# own anisotropic projected Jeans (constant beta), tracer Plummer of scale bt in units of the mass scale
def jeans_beta(rf, gr, Rlist, bt=1.0, beta=0.0):
    r = np.geomspace(rf[0], rf[-1], 6000); g = np.interp(np.log(r), np.log(rf), gr)
    rho = (3 / (4 * np.pi * bt ** 3)) * (1 + (r / bt) ** 2) ** -2.5
    f = r ** (2 * beta) * rho * g; seg = 0.5 * (f[1:] + f[:-1]) * np.diff(r)
    Q = np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]]); rs2 = Q / r ** (2 * beta)       # rho sigma_r^2
    out = []; t = np.concatenate([[0.0], np.geomspace(1e-5, r[-1], 4000)])
    for R in Rlist:
        rr = np.sqrt(R * R + t * t); v = np.interp(rr, r, rs2, right=0.0) * (1 - beta * R * R / rr ** 2)
        Sig = (1 / (np.pi * bt ** 2)) * (1 + (R / bt) ** 2) ** -2; out.append(2 * np.trapz(v, t) / Sig)
    return np.array(out)
tst = jeans_beta(RR, plum(20, 1e4, A0["can"]) / RR ** 2, [0.5, 1.0, 2.0], 1.0, 0.0); ref = jeans_t(RR, plum(20, 1e4, A0["can"]) / RR ** 2, [0.5, 1.0, 2.0], 1.0)[0]
check("jeans_beta0", float(np.max(abs(tst / ref - 1))) < 2e-3, f"own anisotropic Jeans at beta 0 equals PAL1's jeans_t to {np.max(abs(tst/ref-1)):.1e}")

# ------------------------------------------------------------------ inputs: Baumgardt's tables on disk (traced in SOURCES.md)
par = {r[0]: r for r in (q.rstrip("\n").split("\t") for q in open(rel("real_research/data/globular_clusters/baumgardt_gc_parameters.tsv"), encoding="utf-8")) if len(r) > 12 and not r[0].startswith("#")}
prof = [q.rstrip("\n").split("\t") for q in open(rel("real_research/data/globular_clusters/baumgardt_gc_veldisp_profiles.tsv"), encoding="utf-8")]
def num(s): return float(s.split("+-")[0])
def err(s): return float(s.split("+-")[1].split()[0])
CL = {}
for n in ("Pal 3", "Crater", "Pyxis", "Pal 4", "Pal 14"):
    p = par[n]; mt = p[7]; Mm = float(mt.split("+-")[0]) * 10 ** float(mt.split("10")[-1].strip() or 0)
    bins = [(float(q[1]), int(q[2]), float(q[3]), (float(q[4]) + float(q[5])) / 2, float(q[4]), float(q[5])) for q in prof if q[0] == n and q[6] == "RV"]
    CL[n] = dict(D=num(p[3]), eD=err(p[3]), RG=num(p[4]), LV=Mm / num(p[9]), MLdyn=num(p[9]), eMLdyn=err(p[9]), rh=float(p[11]), rt=float(p[13]), bins=bins)
    c = CL[n]; P(f"  {n:7s} D {c['D']:.2f} +- {c['eD']:.2f} kpc, R_GC {c['RG']:.2f}, L_V {c['LV']:.3e}, r_h {c['rh']:.2f} pc, r_t {c['rt']:.1f} pc, catalogue M/L {c['MLdyn']} +- {c['eMLdyn']}; bins "
      + "; ".join(f"{b[0]:.0f}\" N {b[1]} sigma {b[2]:.2f} +{b[4]:.2f}/-{b[5]:.2f}" for b in c["bins"]))
TEST = ("Pal 3", "Crater", "Pyxis")

# ------------------------------------------------------------------ predictions on the Ups grid
UPSG = ns["UPSG"]; CACHE = {}
def predict(n, k, f, l, lhi, xc, ups_list, ek="E_mid", dsc=1.0, s=1.0, beta=0.0, col="A"):
    """sigma (km/s) at each bin of cluster n, for each Ups; col A (model A), law, N (Newton)"""
    key = (n, k, l, lhi, xc, tuple(np.round(ups_list, 6)), ek, dsc, s, beta, col, MUT)
    if key in CACHE: return CACHE[key]
    c = CL[n]; a0 = A0[k]; D = c["D"] * dsc; rh = c["rh"] * dsc; LV = c["LV"] * dsc ** 2; RG = c["RG"] * dsc
    X = newt_of_total(float(g_of(f, ek, RG * kpc)) / a0); am = s * rh; un = math.sqrt(a0 * am * PC) / 1e3
    lp = length_pc(X, l, lhi, xc) if col == "A" else 0.0
    out = []
    for u in ups_list:
        m = plum(am, u * LV, a0); gg = m / RR ** 2 if col == "N" else pull(RR, m, lp / am, X)
        Rb = [b[0] / 206265 * D * 1e3 / am for b in c["bins"]]
        s2 = jeans_t(RR, gg, Rb, 1 / s)[0] if beta == 0 else jeans_beta(RR, gg, Rb, 1 / s, beta)
        out.append(np.sqrt(s2) * un)
    out = np.array(out); CACHE[key] = (out, X, lp); return CACHE[key]

def stat1(rows):
    """record's statistic: rows of (measured, err, predicted); w^2 = (err/sigma/ln10)^2 + 0.075^2"""
    A = np.array(rows); w2 = (A[:, 1] / A[:, 0] / math.log(10)) ** 2 + 0.075 ** 2; c = float(np.sum(np.log10(A[:, 0] / A[:, 2]) ** 2 / w2))
    return c, float(CHI2.sf(c, len(A)))

# ------------------------------------------------------------------ PAL1's binary Monte Carlo likelihood, with the period model as a parameter
M1b, RSUN, DAY = 0.8, 6.957e8, 86400.0
def binary_vlos(nn, rng, lp_mu, lp_sd):
    out = np.empty(nn); filled = 0
    while filled < nn:
        mm = min(4 * (nn - filled) + 100, 200000)
        Pd = 10 ** rng.normal(lp_mu, lp_sd, mm); q = rng.uniform(0.1, 1.0, mm); ecc = np.sqrt(rng.uniform(0, 1, mm))
        Mt = M1b * (1 + q) * MSUN; a = (G * Mt * (Pd * DAY) ** 2 / (4 * math.pi ** 2)) ** (1 / 3)
        ok = (a * (1 - ecc) >= 3 * 10 * RSUN) & (a < 0.1 * PC); Pd, q, ecc, a = Pd[ok], q[ok], ecc[ok], a[ok]; kk = len(Pd)
        inc = np.arccos(rng.uniform(-1, 1, kk)); om = rng.uniform(0, 2 * math.pi, kk); Mn = rng.uniform(0, 2 * math.pi, kk)
        E = ns["kepler_E"](Mn, ecc); nuu = 2 * np.arctan2(np.sqrt(1 + ecc) * np.sin(E / 2), np.sqrt(1 - ecc) * np.cos(E / 2))
        K = (2 * math.pi * a / (Pd * DAY)) * (q / (1 + q)) * np.sin(inc) / np.sqrt(1 - ecc ** 2)
        vv = K * (np.cos(nuu + om) + ecc * np.cos(om)) / 1e3; t = min(kk, nn - filled); out[filled:filled + t] = vv[:t]; filled += t
    return out
BP = {"DM91": (4.8, 2.3), "R10": (5.03, 2.28)}
class Draws:
    def __init__(s, N, nd, seed, bp):
        rng = np.random.default_rng(seed); s.Z = rng.standard_normal((nd, N)); s.U = rng.uniform(0, 1, (nd, N)); s.Eps = rng.standard_normal((nd, N))
        s.B = binary_vlos(nd * N, rng, *BP[bp]).reshape(nd, N)
    def sim(s, sint, e, f):
        sint = np.asarray(sint, float); sint = sint[:, None] if sint.ndim == 1 else sint
        vv = sint * s.Z + np.where(s.U < f, s.B, 0.0)
        if e > 0: vv = vv + e * s.Eps; return ns["ml_sigma"](vv, np.full(vv.shape, e))
        return vv.std(axis=1, ddof=1)
DRS = {}; ECAL = {}
def drawset(N, nd, seed, bp):
    k = (N, nd, seed, bp)
    if k not in DRS: DRS[k] = Draws(N, nd, seed, bp)
    return DRS[k]
def ecal(so, eso, N):
    """per-star error that reproduces the published relative error of sigma (PAL1's calibration)"""
    from scipy.optimize import brentq
    k = (so, eso, N)
    if k not in ECAL:
        d = drawset(N, 8000, 4040 + N, "DM91"); sp = lambda e: float(np.std(np.log(d.sim(np.full(8000, so), e, 0.0))))
        ECAL[k] = 0.0 if sp(0.0) >= eso / so else brentq(lambda e: sp(e) - eso / so, 0.0, 5 * so, xtol=1e-4)
    return ECAL[k]
def pval2(sig_of_ups, so, eso, N, ups_c, ups_w, fb, bp, nd=20000, seed=7):
    """two-sided p of the measured sigma under the model, Ups prior lognormal(ups_c, ups_w dex), binaries f_b"""
    ec = ecal(so, eso, N); rng = np.random.default_rng(seed + N); ups = 10 ** (math.log10(ups_c) + ups_w * rng.standard_normal(nd))
    sint = np.exp(np.interp(np.log(ups), np.log(UPSG), np.log(sig_of_ups))); sh = drawset(N, nd, seed + 5 + N, bp).sim(sint, ec, fb)
    q = float((sh <= so).mean()); return max(2 * min(q, 1 - q), 1.0 / nd)
def fisher(ps): x = -2 * sum(math.log(p) for p in ps); return float(CHI2.sf(x, 2 * len(ps)))
def deflate(so, eso, N, fb, bp):
    """intrinsic sigma whose median simulated sigma-hat (with binaries) equals the published sigma"""
    from scipy.optimize import brentq
    ec = ecal(so, eso, N); d = drawset(N, 4000, 99 + N, bp)
    f = lambda s: float(np.median(d.sim(np.full(4000, s), ec, fb))) - so
    return brentq(f, 0.01, 2 * so, xtol=1e-4) if f(0.01) < 0 else 0.01

# ------------------------------------------------------------------ readings
def reading(k, f, l, lhi, xc, ups=1.6, ek="E_mid", dsc=1.0, s=1.0, beta=0.0, fb=0.3, bp="DM91", defl=False, objs=TEST, col="A"):
    rows = []; ps = []; per = {}
    for n in objs:
        pr, X, lp = predict(n, k, f, l, lhi, xc, UPSG, ek, dsc, s, beta, col)
        at = np.exp([np.interp(math.log(ups), np.log(UPSG), np.log(pr[:, j])) for j in range(pr.shape[1])])
        for j, b in enumerate(CL[n]["bins"]):
            so = deflate(b[2], b[3], b[1], fb, bp) if defl else b[2]
            rows.append((so, b[3], at[j])); p2 = pval2(pr[:, j], b[2], b[3], b[1], ups, 0.15, fb, bp); ps.append(p2)
            per[f"{n} {b[0]:.0f}\""] = dict(X=X, l_pc=lp, meas=so, err=b[3], pred=float(at[j]), p2=p2)
    c, p1 = stat1(rows); return dict(chi2=c, p1=p1, p2=fisher(ps), per=per)
RES = {}
def word(pc, pcorners):
    if pc < 0.0027 and all(p < 0.0027 for p in pcorners): return "EXCLUDES"
    if pc < 0.05: return "TENSION" if any(p >= 0.05 for p in pcorners) else "EXCLUDES-AT-0.05 (not a frozen word: p < 0.05 everywhere but >= 0.0027 somewhere)"
    return "NOT EXCLUDED"

for k, f, l, XCR in FT:
    P(f"\n== [{f}] Pal 3, Crater, Pyxis: model A (l_hi 30 pc, X_c 0.12) against the law and Newton, central reading (Ups 1.6, E_mid, catalogue distance, isotropic, s 1, f_b 0.3 DM91)")
    for col, nm in (("A", "model A"), ("law", "law, no switch"), ("N", "Newton")):
        r = reading(k, f, l, 30.0, 0.12, col=col); RES[f"{f}|central|{nm}"] = r
        P(f"  {nm:15s}: stat 1 chi2 {r['chi2']:6.2f} (4 dof) p {r['p1']:.4f} | stat 2 (binaries) Fisher p {r['p2']:.4f} | "
          + "; ".join(f"{q} X {v['X']:.4f} l {v['l_pc']:.1f} pc pred {v['pred']:.2f} vs {v['meas']:.2f} p2 {v['p2']:.3f}" for q, v in r["per"].items()))
    # each object alone, model A
    for n in TEST:
        r = reading(k, f, l, 30.0, 0.12, objs=(n,)); RES[f"{f}|alone|{n}"] = r
        P(f"    {n} alone, model A: stat 1 chi2 {r['chi2']:.2f} ({len(CL[n]['bins'])} dof) p {r['p1']:.4f}; stat 2 p {r['p2']:.4f}")
    P(f"  -- justified corners, model A, one factor at a time (stat 1 p / stat 2 p)")
    CORN = {"Ups 2.2": dict(ups=2.2), "Ups 1.0": dict(ups=1.0), "E_lo": dict(ek="E_lo"), "E_hi": dict(ek="E_hi"), "distance +1 sigma": dict(dsc="+"), "distance -1 sigma": dict(dsc="-"),
            "f_b 0.5": dict(fb=0.5), "periods R10": dict(bp="R10"), "binaries deflate sigma (f_b 0.3)": dict(defl=True), "binaries deflate sigma (f_b 0.5, R10)": dict(defl=True, fb=0.5, bp="R10"),
            "segregation s 1.3": dict(s=1.3)}
    cr = {}
    for nm, kw in CORN.items():
        kw = dict(kw)
        if "dsc" in kw:   # one common relative distance step per cluster: use each cluster's own 1 sigma
            sg = 1 if kw.pop("dsc") == "+" else -1; rs = []
            # distance enters per cluster; apply each cluster's own fractional error
            rows = []; ps = []
            for n in TEST:
                rr = reading(k, f, l, 30.0, 0.12, dsc=1 + sg * CL[n]["eD"] / CL[n]["D"], objs=(n,)); rs.append(rr)
                rows += [(v["meas"], v["err"], v["pred"]) for v in rr["per"].values()]; ps += [v["p2"] for v in rr["per"].values()]
            c1, p1 = stat1(rows); r = dict(chi2=c1, p1=p1, p2=fisher(ps), per={q: v for rr in rs for q, v in rr["per"].items()})
        else: r = reading(k, f, l, 30.0, 0.12, **kw)
        cr[nm] = r; RES[f"{f}|corner|{nm}"] = r
        P(f"    {nm:40s}: chi2 {r['chi2']:6.2f} p1 {r['p1']:.4f} | p2 {r['p2']:.4f}")
    # catalogue dynamical M/L (Newtonian fit: circular, printed only)
    rows = []
    for n in TEST:
        rr = reading(k, f, l, 30.0, 0.12, ups=CL[n]["MLdyn"], objs=(n,)); rows += [(v["meas"], v["err"], v["pred"]) for v in rr["per"].values()]
    c1, p1 = stat1(rows); P(f"    {'catalogue dynamical M/L (circular, printed)':40s}: chi2 {c1:6.2f} p1 {p1:.4f}")
    # anisotropy (information)
    r = reading(k, f, l, 30.0, 0.12, beta=0.3); RES[f"{f}|info|beta 0.3"] = r; P(f"    {'radial anisotropy beta 0.3 (information)':40s}: chi2 {r['chi2']:6.2f} p1 {r['p1']:.4f} | p2 {r['p2']:.4f}")
    # all justified factors at the model-A-friendliest level at once
    friend = {}
    for fac, opts in (("ups", (1.6, 2.2, 1.0)), ("ek", ("E_mid", "E_lo", "E_hi")), ("s", (1.0, 1.3))):
        best = None
        for o in opts:
            r = reading(k, f, l, 30.0, 0.12, **{fac: o})
            if best is None or r["p1"] > best[1]: best = (o, r["p1"])
        friend[fac] = best[0]
    rr = reading(k, f, l, 30.0, 0.12, defl=True, fb=0.5, bp="R10", **friend); RES[f"{f}|corner|all friendliest"] = rr
    P(f"    {'ALL at the friendliest justified level':40s} ({friend}, binaries deflated f_b 0.5 R10): chi2 {rr['chi2']:6.2f} p1 {rr['p1']:.4f} | p2 {rr['p2']:.4f}")
    cen = RES[f"{f}|central|model A"]
    allc = [v["p1"] for v in cr.values()] + [rr["p1"]]; allc2 = [v["p2"] for v in cr.values()] + [rr["p2"]]
    w1 = word(cen["p1"], allc); w2 = word(cen["p2"], allc2)
    RES[f"{f}|word"] = dict(stat1=w1, stat2=w2, p_central=(cen["p1"], cen["p2"]), p_min_corner=(min(allc), min(allc2)), p_max_corner=(max(allc), max(allc2)))
    P(f"  WORD [{f}] (stat 1, the record's): {w1}; central p {cen['p1']:.4f}, corners {min(allc):.4f} to {max(allc):.4f}")
    P(f"  WORD [{f}] (stat 2, binary likelihood): {w2}; central p {cen['p2']:.4f}, corners {min(allc2):.4f} to {max(allc2):.4f}")
    # Pal 3 alone graded the same way (information)
    p3 = [reading(k, f, l, 30.0, 0.12, objs=("Pal 3",), **kw)["p1"] for kw in (dict(), dict(ups=2.2), dict(ek="E_hi"), dict(defl=True), dict(defl=True, fb=0.5, bp="R10"), dict(s=1.3))]
    RES[f"{f}|Pal 3 alone ps"] = p3; P(f"    Pal 3 alone, stat 1 p: central {p3[0]:.4f}; Ups 2.2 {p3[1]:.4f}, E_hi {p3[2]:.4f}, deflated {p3[3]:.4f}, deflated f_b 0.5 R10 {p3[4]:.4f}, s 1.3 {p3[5]:.4f} -> {word(p3[0], p3[1:])}")

    P(f"\n  -- [{f}] over the Pal 4-passing switch: l_hi 30-60 pc, X_c {XCR[0]}-{XCR[2]} (central reading; stat 1 p / stat 2 p)")
    scan = {}
    for lhi in (30.0, 40.0, 50.0, 60.0):
        row = []
        for xc in XCR:
            r = reading(k, f, l, lhi, xc); scan[f"{lhi}|{xc}"] = (r["chi2"], r["p1"], r["p2"]); row.append(f"X_c {xc}: chi2 {r['chi2']:5.2f} p1 {r['p1']:.4f} p2 {r['p2']:.4f}")
        P(f"    l_hi {lhi:.0f} pc | " + " | ".join(row))
    RES[f"{f}|scan"] = scan
    # worst point of the scan with its own corners (friendliest)
    wk = min(scan, key=lambda q: scan[q][1]); lhi, xc = (float(x) for x in wk.split("|"))
    rw = reading(k, f, l, lhi, xc, defl=True, fb=0.5, bp="R10", **friend)
    sw = word(scan[wk][1], [rw["p1"]]); RES[f"{f}|scan word"] = dict(worst=wk, p_central=scan[wk][1], p_friendliest=rw["p1"], word=sw)
    P(f"    least-p switch {wk}: central p1 {scan[wk][1]:.4f}, friendliest corner p1 {rw['p1']:.4f} -> {sw} (stat 1); stat 2 central {scan[wk][2]:.4f}, friendliest {rw['p2']:.4f}")

    P(f"\n  -- [{f}] can model A's key separate Pal 4 from Pal 3 / Crater / Pyxis? key X (Newtonian Milky Way field / a0), size, internal g_N(r_h)/a0 at Ups 1.6")
    sep = {}
    for ek in ("E_lo", "E_mid", "E_hi"):
        row = {}
        for n in ("Crater", "Pal 4", "Pal 3", "Pal 14", "Pyxis"):
            c = CL[n]; X = newt_of_total(float(g_of(f, ek, c["RG"] * kpc)) / A0[k]); gi = G * 1.6 * c["LV"] * MSUN * 2 ** -1.5 / (c["rh"] * PC) ** 2 / A0[k]
            row[n] = (X, c["rh"], gi, length_pc(X, l, 30.0, 0.12))
        sep[ek] = row; P(f"    {ek}: " + "; ".join(f"{n} X {v[0]:.4f} r_h {v[1]:.1f} pc g_N {v[2]:.4f} l {v[3]:.2f} pc" for n, v in sorted(row.items(), key=lambda t: t[1][0])))
    RES[f"{f}|separation"] = sep
    order = all(sep[e]["Crater"][0] < sep[e]["Pal 4"][0] < sep[e]["Pal 3"][0] for e in sep)
    RES[f"{f}|order Crater<Pal4<Pal3"] = order
    lr = {e: sep[e]["Pal 3"][3] / sep[e]["Pal 4"][3] for e in sep}
    P(f"    X ordering Crater < Pal 4 < Pal 3 in every field reading: {order}; model A's length at Pal 3 / at Pal 4 = " + ", ".join(f"{e} {v:.4f}" for e, v in lr.items()))
    if not MUT: check(f"order_{f}", order, "Pal 4's key lies between Crater's and Pal 3's (no key monotone in X separates them)")

# MUTATE comparison: the switch removed must change the word
if MUT:
    base = json.load(open(os.path.join(HERE, "hsx5_clusters.json")))
    for k, f, l, XCR in FT:
        a = base[f"{f}|word"]; b = RES[f"{f}|word"]
        changed = (abs(a["p_central"][0] - b["p_central"][0]) > 0.02)
        P(f"  MUTATE [{f}]: central p1 {a['p_central'][0]:.4f} -> {b['p_central'][0]:.4f}; word {a['stat1']} -> {b['stat1']}")
        check(f"mutate_unchanged_{f}", not changed, "removing the switch leaves the cluster p unchanged (must FAIL: the test bites)")
json.dump(RES, open(os.path.join(HERE, f"hsx5_clusters{TAG}.json"), "w"), indent=1, default=float)
P(f"\n{len(FAILS)} FAIL {FAILS}; {time.time()-T0:.0f} s"); open(os.path.join(HERE, f"hsx5_clusters{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if FAILS else 0)
