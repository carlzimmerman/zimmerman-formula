#!/usr/bin/env python3
"""OMW1: one form B field for the Milky Way at every distance (rules: FROZEN_CRITERIA.md).
  python3 -B omw1.py known   the known answers K1, K2 (K3, K4 need the Sagittarius table and run with it)
  python3 -B omw1.py sag     the Sagittarius row: lowest chi^2 of SGT1's stream for a table of curves (needs SGT1's TF streams)
  python3 -B omw1.py fit     K3, K4, the fits, the variants, what would mend it, the mistakes on purpose
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
import sys, json, math, time; sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import minimize, brentq
from scipy.interpolate import CubicSpline
from scipy.stats import chi2 as CHI2
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); LANES = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_12", "RAW1_halo_stars_direct")); import raw1_model as MOD
np.seterr(all="ignore"); G = 4.30091727e-6; UNIT = MOD.KPC / 1e6   # kpc (km/s)^2 / Msun; m/s^2 -> (km/s)^2/kpc
A0 = {k: v * UNIT for k, v in MOD.A0.items()}; ES = 5.7 / 54.3
FIELD = json.load(open(os.path.join(LANES, "FHS1_far_halo_star_speeds", "fhs1_field.json"))); SEAL = json.load(open(os.path.join(REPO, "closure_2026_12_04", "MWK1_kernel_census_and_milky_way_regrade", "mwk1_tables_simple.json")))["sealed"]
RG = np.unique(np.concatenate([np.geomspace(5.0, 260.0, 160), [20.0, 30.0, 32.4, 50.0, 80.0, 90.0, 221.6]])); _p = [MOD.M_parts(r) if r <= 200 else MOD.M_parts(200.0) for r in RG]; MS, MG = (np.array([q[i] for q in _p]) / MOD.MSUN for i in (0, 1))
lnR = np.log(RG)

def nu(y): return 0.5 * (1 + np.sqrt(1 + 4 / y))
def rule6(ft): q = np.array(FIELD["r_kpc"]); w = np.ones(len(RG)); k = RG >= 10; w[k] = np.exp(np.interp(lnR[k], np.log(q), np.log(np.array(FIELD["g"]["B_" + ft]) / np.array(FIELD["g"]["law_" + ft])))); return w
R6 = {ft: rule6(ft) for ft in A0}
def bar_sph(s, hot=0.0): return G * (s * MS + MG + hot * 1e11 * (RG / 250.0) ** 1.5) / RG
def law_sph(ft, s=1.0, a=1.0, e=0.0, rend=None, hot=0.0, r6=True):
    """V^2 on RG: form B for round matter. a: a0 in units of the footing's; e: outside pull in a0; rend: end of the cold cloud"""
    B = bar_sph(s, hot); gN = B / RG; a0 = A0[ft] * a
    if e > 0: q = e * e / (1 + e) * a0; g = gN * nu((gN + q) / a0) + q * (nu((gN + q) / a0) - nu(q / a0))
    else: g = gN * nu(gN / a0)
    V2 = g * RG * (R6[ft] if r6 else 1.0)
    if rend is not None and rend < RG[-1]: m0 = np.interp(math.log(rend), lnR, V2 * RG - B * RG); V2 = np.where(RG > rend, (B * RG + m0) / RG, V2)
    return V2
def nfw_sph(s, lM, lc):
    H0 = 0.06777; M, c = 10 ** lM, 10 ** lc; rc = 3 * H0 ** 2 / (8 * math.pi * G); r2 = (3 * M / (800 * math.pi * rc)) ** (1 / 3); f = lambda x: np.log1p(x) - x / (1 + x); return bar_sph(s) + G * M * f(RG * c / r2) / f(c) / RG

# ---- the discs' own pull in the plane, taken out of the sealed RM-v tables; stars and gas apart
_R = np.array(SEAL["grids"]["P2_R"]); _S = {k: SEAL["baryon_variants"][k]["s"] for k in ("B1_s-", "B1_s-/2", "B1_s1", "B1_s+/2", "B1_s+")}
def sealed(ft, rd, b): return np.array(SEAL["predictions"][ft][rd][b]["P2"]["Vc"])
def disc_minus_round(ft, b):   # V^2(plane, RM-v) - V^2(round, form B, no Rule 6 inside 27 kpc) = V^2(discs in the plane) - V^2(the same matter, round)
    return sealed(ft, "RMv", b) ** 2 - np.interp(np.log(_R), lnR, law_sph(ft, _S[b], r6=False)) + np.interp(np.log(_R), lnR, bar_sph(_S[b]))
_pb = {ft: {b: disc_minus_round(ft, b) for b in _S} for ft in A0}   # ordinary matter's V^2 in the plane
_star = np.mean([(_pb[f]["B1_s+"] - _pb[f]["B1_s-"]) / (_S["B1_s+"] - _S["B1_s-"]) for f in A0], 0); _gas = np.mean([_pb[f]["B1_s1"] for f in A0], 0) - _star
def bar_plane(R, s): return np.interp(np.log(R), np.log(_R), s * _star + _gas)
def plane(V2, R, s, hot=0.0): return np.interp(np.log(R), lnR, V2) - np.interp(np.log(R), lnR, bar_sph(s)) + bar_plane(R, s)
_pd = {ft: np.array([sealed(ft, "PD", "B1_s1") ** 2 / sealed(ft, "RMv", "B1_s1") ** 2]).ravel() for ft in A0}

# ---- the rows
RING = json.load(open(os.path.join(REPO, "closure_2026_12_21", "MGR1_milky_way_gate_rescore", "mgr1.json")))["rings"]; LM = lambda M, r: 0.5 * math.log(G * M / r); L10 = math.log(10.0)
D1 = dict(R=np.array(RING["R"]), V=np.array(RING["V"]), iC=np.linalg.inv(np.array(RING["C"])), C=np.array(RING["C"]), C0=np.array(RING["C"]));
def set_eps(e): D1["C"] = D1["C0"] + np.eye(17) * e * e; D1["iC"] = np.linalg.inv(D1["C"])   # A1: streaming, km/s, each ring by itself
 DISC = dict(D2=(20.0, 217.9, math.hypot(2.8, 3.0), math.hypot(2.8, 3.0)), D3=(20.0, 214.9, math.hypot(3.6, 3.0), math.hypot(3.4, 3.0)))   # R, V, error below, error above
HALO = dict(H1=(32.4, LM(2.85e11, 32.4), 0.5 * 0.10 / 2.85, 0.5 * 0.10 / 2.85), H3=(50.0, math.log(169.5), 3.0 / 169.5, 3.0 / 169.5), H4=(50.0, LM(4.59e11, 50.0), 0.5 * 0.37 / 4.59, 0.5 * 0.48 / 4.59), H6=(90.0, math.log(151.0), 14 / 151, 14 / 151), H7=(221.6, LM(12.4e11, 221.6), 0.5 * 1.6 / 12.4, 0.5 * 1.6 / 12.4))
_r2 = np.array([30.0, 50.0, 80.0]); _s2 = 0.5 * L10 * np.array([0.0261, 0.0390, 0.0565]); H2 = dict(r=_r2, y=np.array([LM(10 ** a, r) for a, r in zip((11.4095, 11.6537, 11.8032), _r2)]), C=np.outer(_s2, _s2) * np.array([[1, 0.05, 0.19], [0.05, 1, 0.47], [0.19, 0.47, 1]]))
NAMES = dict(D1="17 disc rings, 8 to 17 kpc", D2="Cepheids, 20 kpc", D3="bar resonances, 20 kpc", H1="Orphan stream, 32 kpc", H2="DESI halo stars, 30/50/80", H3="halo stars DR4, 50 kpc", H4="NGC 5466 stream, 50 kpc", H5="Sagittarius stream, 15 to 100", H6="FHS2 star speeds, 90 kpc", H7="48 satellites, 222 kpc")
NDAT = dict(D1=17, D2=1, D3=1, H1=1, H2=3, H3=1, H4=1, H5=3, H6=1, H7=1); ALL = tuple(NAMES)
SAG = None
def sag_load():
    """chi^2 of SGT1's stream as a smooth function of ln V at 20, 45, 100 kpc: Gaussian-process table made by 'sag'"""
    global SAG
    q = json.load(open(os.path.join(HERE, "omw1_sag.json"))); U = np.array(q["U"]); c, l, w = q["gp"]; al = np.array(q["alpha"]); mu = q["mean"]; lo, hi = np.array(q["lo"]), np.array(q["hi"])
    def f(u):
        x = np.clip(u, lo, hi); d = ((x - U) / np.array(l)) ** 2; k = c * np.exp(-0.5 * d.sum(1)); return max(0.0, math.exp(float(k @ al + mu)) - 1.0) + 1e4 * float(((u - x) ** 2).sum())
    SAG = f
RT = np.geomspace(15.0, 100.0, 24)
_LR = np.linspace(math.log(2.0), math.log(100.0), 60); _Z = 0.5 * (_LR[:, None] - 0.5 * np.log(np.exp(2 * _LR)[:, None] + RT[None] ** 2)); _Zm = _Z.mean(1); _Zc = _Z - _Zm[:, None]; _ZZ = (_Zc ** 2).sum(1); _Z3 = 0.5 * (_LR[:, None] - 0.5 * np.log(np.exp(2 * _LR)[:, None] + np.array([20.0, 45.0, 100.0])[None] ** 2))
def nearest_tf(V2):
    """TF curve nearest in ln V between 15 and 100 kpc -> its ln V at 20, 45, 100 kpc. For a fixed rs the rest is a straight-line fit: ln V = ln v0 + al (ln rs - ln(rs^2 + r^2) / 2)"""
    y = 0.5 * np.interp(np.log(RT), lnR, np.log(V2)); al = np.clip((_Zc @ y) / _ZZ, 0.0, 1.0); a = y.mean() - al * _Zm; k = int(np.argmin(((a[:, None] + al[:, None] * _Z - y) ** 2).sum(1))); return a[k] + al[k] * _Z3[k]

def rows(V2, s, use=ALL, tau=0.0, A=0.0, b=0.0, over={}, pd=None, parts=False, zone=None):
    """chi^2 of a round field V2 (on RG) and star mass s. A, b: ln V is raised by A + b ln(r / 30 kpc)"""
    P = {}; sh = lambda r: A + b * np.log(np.asarray(r) / 30.0); lnv = lambda r: 0.5 * np.interp(np.log(r), lnR, np.log(V2)) + sh(r)
    vp = lambda R: np.sqrt(plane(V2, R, s) * (np.interp(np.log(R), np.log(_R), pd) if pd is not None else 1.0)) * np.exp(sh(R))
    if "D1" in use: d = over.get("D1", D1)["V"] - vp(D1["R"]); P["D1"] = float(d @ D1["iC"] @ d)
    for k, (R, V, lo, hi) in DISC.items():
        if k in use: V = over.get(k, V); d = vp(R) - V; P[k] = float((d / (hi if d > 0 else lo)) ** 2)
    for k, (r, y, lo, hi) in HALO.items():
        if k in use: y, lo, hi = over[k] if k in over else (y, lo, hi); d = lnv(r) - y; P[k] = float(d * d / ((hi if d > 0 else lo) ** 2 + tau ** 2))
    if "H2" in use: d = over.get("H2", H2["y"]) - lnv(H2["r"]); P["H2"] = float(d @ np.linalg.solve(H2["C"] + tau ** 2, d))
    if "H5" in use: r = np.array([20.0, 45.0, 100.0]); P["H5"] = SAG(nearest_tf(V2 * np.exp(2 * sh(RG)))) if "H5" not in over else over["H5"](nearest_tf(V2 * np.exp(2 * sh(RG))))
    c = sum(P.values()); return (c, P) if parts else c
def star(s): return ((s - 1) / ES) ** 2
def mini(f, x0s, step=None):
    best = None
    for x0 in x0s:
        x0 = np.atleast_1d(np.array(x0, float)); q = minimize(f, x0, method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-4, maxiter=4000, initial_simplex=np.vstack([x0, x0 + np.diag(step if step is not None else np.full(len(x0), 0.05))]))); q = minimize(f, q.x, method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-5, maxiter=4000))
        if best is None or q.fun < best.fun: best = q
    return best
def errs(f, x):
    """covariance from the curvature of chi^2 at the best point"""
    n = len(x); h = np.full(n, 0.01); H = np.zeros((n, n)); f0 = f(x)
    for i in range(n):
        for j in range(i, n):
            a, b = np.zeros(n), np.zeros(n); a[i] = h[i]; b[j] = h[j]; H[i, j] = H[j, i] = (f(x + a + b) - f(x + a - b) - f(x - a + b) + f(x - a - b)) / (4 * h[i] * h[j])
    return np.linalg.inv(0.5 * H)

KN = np.log([10.0, 20.0, 35.0, 60.0, 100.0, 220.0])
def free_V2(p): return np.exp(2 * CubicSpline(KN, p, bc_type="natural")(np.clip(lnR, KN[0] - 0.5, KN[-1] + 0.2)))
def fit_free(tau, use=ALL, over={}):
    x0 = 0.5 * np.log(np.interp(KN, lnR, law_sph("alt"))); f = lambda p: rows(free_V2(p), 1.0, use, tau, over=over); return mini(f, [x0], np.full(6, 0.04))
HROWS = ("H1", "H2", "H3", "H4", "H5", "H6", "H7")
def find_errors():
    """A1: eps (rings, km/s) and tau (halo methods, share of the speed) from the free curve alone"""
    def part(e, t): set_eps(e); q = fit_free(t); c, P = rows(free_V2(q.x), 1.0, ALL, t, parts=True); return P["D1"] - 15.0, sum(P[k] for k in HROWS) - 7.0
    e, t = 0.0, 0.05; first = part(0.0, 0.0)
    for _ in range(4):
        g = lambda x: part(x, t)[0]; e = 0.0 if g(0.0) <= 0 else float(brentq(g, 0.0, 25.0, xtol=0.02)); h = lambda x: part(e, x)[1]; t = 0.0 if h(0.0) <= 0 else float(brentq(h, 0.0, 0.5, xtol=3e-4))
    set_eps(e); return e, t, first[0] + 15.0, first[1] + 7.0
def fit_B(ft, tau, use=ALL, over={}, pd=False, free=(), shape=False, a_mult=1.0):
    """best star mass (and the knobs named in free); with shape also A and b"""
    KNOB = dict(e=(0.02, 0.01), lrend=(math.log(90.0), 0.3), a=(1.0, 0.1), hot=(0.3, 0.2)); names = ["s"] + [k for k in free if k != "sfree"] + (["A", "b"] if shape else []); x0 = [1.0] + [KNOB[k][0] for k in free if k != "sfree"] + ([0.0, 0.0] if shape else []); st = [0.05] + [KNOB[k][1] for k in free if k != "sfree"] + ([0.02, 0.02] if shape else [])
    PD = _pd[ft] if pd else None
    def f(x, parts=False):
        q = dict(zip(names, x))
        if q["s"] < 0.3 or q["s"] > 3 or q.get("e", 0) < 0 or q.get("e", 0) > 0.5 or q.get("a", 1) < 0.1 or q.get("a", 1) > 10 or not 0 <= q.get("hot", 0) <= 20 or not math.log(15.0) <= q.get("lrend", 4) <= math.log(400.0): return 1e6
        V2 = law_sph(ft, q["s"], a_mult * q.get("a", 1.0), q.get("e", 0.0), math.exp(q["lrend"]) if "lrend" in q else None, q.get("hot", 0.0)); p = 0.0 if "sfree" in free else star(q["s"])
        o = rows(V2, q["s"], use, tau, q.get("A", 0.0), q.get("b", 0.0), over, PD, parts); return (o[0] + p, dict(o[1], star=p)) if parts else o + p
    x0s = [x0] + ([[1.0] + [math.log(50.0) if k == "lrend" else 0.005 if k == "e" else 0.8 if k == "a" else 1.0 for k in free if k != "sfree"] + ([0.0, 0.0] if shape else [])] if [k for k in free if k != "sfree"] else [])
    q = mini(f, x0s, np.array(st)); return dict(zip(names, q.x.tolist())), float(q.fun), f, q.x
def fit_nfw(tau, use=ALL, over={}, pd=False):
    def f(x, parts=False):
        if not (0.3 < x[0] < 3 and 10.5 < x[1] < 13.5 and 0 < x[2] < 2): return 1e6
        o = rows(nfw_sph(x[0], x[1], x[2]), x[0], use, tau, 0, 0, over, None, parts); return (o[0] + star(x[0]), dict(o[1], star=star(x[0]))) if parts else o + star(x[0])
    q = mini(f, [[1.0, 11.9, 1.1], [1.0, 12.1, 0.9]], np.array([0.05, 0.1, 0.1])); return dict(s=q.x[0], lM=q.x[1], lc=q.x[2]), float(q.fun), f, q.x
def word3(z): return "HOLDS" if abs(z) <= 2 else "LEANS" if abs(z) <= 3 else "BREAKS"
def grade(ft, tau, use=ALL, over={}, pd=False, rival=None):
    x, c, f, v = fit_B(ft, tau, use, over, pd); N = sum(NDAT[k] for k in use); p = float(CHI2.sf(c, N)); y, cs, fs, w = fit_B(ft, tau, use, over, pd, shape=True); C = errs(fs, w); ia, ib = 1, 2; eA, eb = math.sqrt(C[ia, ia]), math.sqrt(C[ib, ib]); zA, zb = y["A"] / eA, y["b"] / eb
    o = dict(star=x["s"], chi2=c, n=N, p=p, overall="FITS" if p >= 0.05 else "STRAINED" if p >= 0.0027 else "DOES NOT FIT", A=y["A"], eA=eA, zA=zA, level=word3(zA), b=y["b"], eb=eb, zb=zb, shape=word3(zb), star_shape=y["s"], chi2_shape=cs, parts=f(v, True)[1])
    if rival is not None: d = c - (rival + 4.0); o["against_rival"] = d; o["rival"] = "LEVEL WITH IT" if abs(d) <= 6 else "WORSE" if d > 0 else "BETTER"
    o["word"] = "BREAKS" if "BREAKS" in (o["level"], o["shape"]) or o["overall"] == "DOES NOT FIT" else "ONE FIELD FITS" if (o["level"], o["shape"], o["overall"]) == ("HOLDS", "HOLDS", "FITS") else "STRAINED"; return o
class Out:
    def __init__(s): s.L = []
    def __call__(s, t=""): print(t, flush=True); s.L.append(str(t))
def save(R, say, name): json.dump(R, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=float); open(os.path.join(HERE, name + ".out"), "w").write("\n".join(say.L) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")

def cmd_known():
    say, R = Out(), {}; say("OMW1 known answers K1 and K2"); w = (_R >= 8) & (_R <= 27); worst = 0.0
    for ft in A0:
        for b, s in _S.items():
            V = np.sqrt(plane(law_sph(ft, s, r6=False), _R, s)); d = (V - sealed(ft, "RMv", b))[w]; worst = max(worst, float(np.abs(d).max())); say(f"  K1 {ft:9s} star mass x {s:.3f}: plane curve minus sealed RM-v, 8 to 27 kpc: worst {np.abs(d).max():.3f} km/s")
    say(f"     the discs' own V^2 in the plane, worked out from each footing: agree within {np.abs(np.sqrt(_pb['canonical']['B1_s1']) - np.sqrt(_pb['alt']['B1_s1']))[w].max():.3f} km/s; at 8, 12, 20, 27 kpc {np.sqrt(bar_plane(np.array([8.0, 12, 20, 27]), 1.0)).round(1)} (stars {np.sqrt(np.interp([8, 12, 20, 27], _R, _star)).round(1)})")
    k2 = 0.0
    for ft in A0: r = np.array([30.0, 50.0, 80.0, 90.0, 221.6]); q = np.exp(np.interp(np.log(r), np.log(FIELD["r_kpc"]), np.log(FIELD["g"]["B_" + ft]))) * UNIT * r; m = np.interp(np.log(r), lnR, law_sph(ft)); d = np.sqrt(m / q) - 1; k2 = max(k2, float(np.abs(d).max())); say(f"  K2 {ft:9s} V at 30, 50, 80, 90, 221.6 kpc {np.sqrt(m).round(1)}, against FHS1's field {np.array2string(100 * d, precision=2)} per cent")
    R["K1"], R["K2"] = dict(worst=worst, ok=worst <= 0.5), dict(worst=k2, ok=k2 <= 0.003); say(f"  K1 {'PASS' if R['K1']['ok'] else 'FAIL'}, K2 {'PASS' if R['K2']['ok'] else 'FAIL'}"); say("the rows as speeds (km/s):")
    for k, (r, y, a, b) in HALO.items(): say(f"    {k} {NAMES[k]:28s} r {r:6.1f}: {math.exp(y):.1f} -{100 * a:.1f}% +{100 * b:.1f}%; form B canonical / alt {[round(float(np.sqrt(np.interp(math.log(r), lnR, law_sph(f)))), 1) for f in A0]}")
    for r, y, e in zip(H2["r"], H2["y"], np.sqrt(np.diag(H2["C"]))): say(f"    H2 {NAMES['H2']:28s} r {r:6.1f}: {math.exp(y):.1f} +- {100 * e:.1f}%; {[round(float(np.sqrt(np.interp(math.log(r), lnR, law_sph(f)))), 1) for f in A0]}")
    for k, (r, v, a, b) in DISC.items(): say(f"    {k} {NAMES[k]:28s} R {r:6.1f}: {v} -{a:.1f} +{b:.1f}; {[round(float(np.sqrt(plane(law_sph(f), r, 1.0))), 1) for f in A0]}")
    say("    D1 rings R " + " ".join(f"{r:.1f}" for r in D1["R"])); say("       measured " + " ".join(f"{v:.0f}" for v in D1["V"]))
    for f in A0: say(f"       {f:9s} " + " ".join(f"{v:.0f}" for v in np.sqrt(plane(law_sph(f), D1["R"], 1.0))))
    save(R, say, "omw1_known")

if __name__ == "__main__":
    c = sys.argv[1] if len(sys.argv) > 1 else "help"
    if c == "known": cmd_known()
    elif c == "sag": import omw1_sag; omw1_sag.main()
    elif c == "fit": import omw1_fit; omw1_fit.main()
    else: print(__doc__)
