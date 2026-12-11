#!/usr/bin/env python3
"""EGR1 numbers N2-N4, known answers KA1-KA5, gates G-MEAN / G-GLOBAL and MUTATE (FROZEN_CRITERIA.md sections 3-4).
A gradient term -(1/2) c (d_x theta_e)^2 in the clock's expansion as a regulator of FLK1's elliptic band.
    OMP_NUM_THREADS=1 nice -n 15 python3 egr1.py            -> egr1.out / egr1.json  (exit 0 iff every known answer passes)
    OMP_NUM_THREADS=1 nice -n 15 python3 egr1.py --mutate   -> egr1_num_MUTATE.out / .json (exit 0 iff (a), (b), (c) behave as frozen)
numpy / scipy only. Units: kpc, Gyr, densities such that K = 1 (as FLK1's flk1.py). Copied (not imported) from
FLK1's flk1.py: constants, H(z), Layout (+ dg, dNbar), make_key (key families), background(), the DETCOEF reader;
from TKS1's tks1.py: the quadratic key's m_2 (read from tks1.json N2) and the mean's density (beside (i)).
The determinant with the regulator is read from egr1_sympy.out (lines DETCOEF), one derivation for N1 and N3 (ii).
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
"""
import os, sys, json, math, time, re
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
TKS = os.path.join(REPO, "closure_2026_12_10", "TKS1_theta_keyed_stiffness")
MUT = "--mutate" in sys.argv; TAG = "egr1_num_MUTATE" if MUT else "egr1"; OUT = []; T0 = time.time()
HDR = "Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."
def P(s=""): print(s, flush=True); OUT.append(str(s))
def save(res):
    json.dump(res, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")

# ------------------------------------------------------------------ constants (copied from flk1.py / tks1.py)
G = 6.67430e-11; MSUN = 1.98847e30; KPC = 3.0856775814913673e19; MPC = 1e3 * KPC; GYR = 3.15576e16
K = 4 * math.pi * G; KMS = 1e3
FOOT = {"canonical": dict(a0=9.3603e-11, mu_f=1.00), "alt": dict(a0=1.1312e-10, mu_f=0.765)}
h = 0.65; H0 = 100 * h * KMS / MPC; OM = (0.0215 + 0.11958) / h**2; OL = 1 - OM
def Hz(z): return H0 * math.sqrt(OM * (1 + z) ** 3 + OL)
MU_FOREST = 17.02 / MPC; Z_FOREST = 2.0; THZ = 3 * Hz(Z_FOREST); MF = MU_FOREST**2
MASSES = [(1e9, 1.0), (6e10, 3.0), (2e11, 5.0)]; QTOT = 59.5; RADII = [10.0, 30.0]
OMC = 0.11958 / h**2; RHO_CRIT0 = 3 * H0**2 / (8 * math.pi * G)

def law_g(gN, a0): return 0.5 * (gN + np.sqrt(gN * gN + 4 * gN * a0))
class Layout:                                                       # copied from flk1.py
    def __init__(s, M, a, a0, mu_f, point=False):
        s.M, s.a, s.a0, s.mu_f, s.point = M * MSUN, a * KPC, a0, mu_f / MPC, point
    def Mb(s, r): return s.M if s.point else s.M * r**2 / (r + s.a) ** 2
    def dMb(s, r): return 0.0 if s.point else 2 * s.M * r * s.a / (r + s.a) ** 3
    def gN(s, r): return G * s.Mb(r) / r**2
    def g(s, r): return law_g(s.gN(r), s.a0)
    def q(s, r): g = s.g(r); return r**2 / G * s.a0 * g / (s.a0 + g)
    def dg(s, r):
        g = s.g(r); a0 = s.a0; dgN = G * s.dMb(r) / r**2 - 2 * G * s.Mb(r) / r**3
        return dgN * (a0 + g) ** 2 / (g * (g + 2 * a0))
    def dq(s, r):
        g = s.g(r); a0 = s.a0; dg = s.dg(r); hh = a0 * g / (a0 + g); dh = a0**2 / (a0 + g) ** 2
        return (2 * r * hh + r**2 * dh * dg) / G
    def Nbar(s, r): return s.dq(r) / (4 * math.pi * r**2)
    def dNbar(s, r):
        e = 1e-3 * r
        return (-s.Nbar(r + 2 * e) + 8 * s.Nbar(r + e) - 8 * s.Nbar(r - e) + s.Nbar(r - 2 * e)) / (12 * e)
    def u(s, r): return G * s.q(r) / (s.a0 * r**2)
    def dacc_dq(s, r): u = s.u(r); return G / r**2 * u * (2 - u) / (1 - u) ** 2
    def W2(s, r): return s.dacc_dq(r) * s.dq(r)
    def D(s, r): u = s.u(r); return K * u * (2 - u) / (1 - u) ** 2
    def dD(s, r):                                                   # 5-point central difference, step 1e-3 r (added)
        e = 1e-3 * r
        return (-s.D(r + 2 * e) + 8 * s.D(r + e) - 8 * s.D(r - e) + s.D(r - 2 * e)) / (12 * e)
    def edge(s, qtot):
        f = lambda lr: s.q(math.exp(lr)) - qtot * s.M
        return math.exp(brentq(f, math.log(1e-3 * KPC), math.log(1e5 * KPC), xtol=1e-14, rtol=1e-14))
    def Sbar(s, r, re):
        I, _ = quad(lambda lr: s.g(math.exp(lr)) * math.exp(lr), math.log(r), math.log(re), epsabs=0, epsrel=1e-12, limit=200)
        return -(I + s.g(re) / (s.mu_f + 1 / re))

def m0_of(foot): return (FOOT[foot]["mu_f"] / MPC) ** 2
def make_key(name, foot, sign=1.0):                                 # copied from flk1.py
    m0 = m0_of(foot); Dm = MF - m0
    if name == "const": return dict(name=name, m=lambda th: (m0, 0.0, 0.0, 0.0, 0.0), band=None, m0=m0)
    if name.startswith("Q"):
        p = int(name[1:]); c = sign * Dm / THZ**p
        def m(th):
            d = [c * math.prod(range(p - n + 1, p + 1)) * th ** (p - n) if p - n >= 0 else 0.0 for n in range(5)]
            d[0] += m0; return tuple(d)
        return dict(name=name, m=m, c=c, p=p, m0=m0, band=(0.0, math.inf))
    if name in ("PL1", "PL3"):
        tp = (1.0 if name == "PL1" else 3.0) * H0; c = Dm / (THZ - tp) ** 3
        def m(th):
            if th <= tp: return (m0, 0.0, 0.0, 0.0, 0.0)
            d = th - tp; return (m0 + c * d**3, 3 * c * d**2, 6 * c * d, 6 * c, 0.0)
        return dict(name=name, m=m, c=c, tp=tp, m0=m0, band=(tp, math.inf))
    if name == "SS":
        a, b = 3 * H0, 6 * H0; w = b - a
        def m(th):
            if th <= a: return (m0, 0.0, 0.0, 0.0, 0.0)
            if th >= b: return (MF, 0.0, 0.0, 0.0, 0.0)
            t = (th - a) / w
            return (m0 + Dm * (6 * t**5 - 15 * t**4 + 10 * t**3), Dm * (30 * t**4 - 60 * t**3 + 30 * t**2) / w,
                    Dm * (120 * t**3 - 180 * t**2 + 60 * t) / w**2, Dm * (360 * t**2 - 360 * t + 60) / w**3, Dm * (720 * t - 360) / w**4)
        return dict(name=name, m=m, m0=m0, band=(a, a + 0.5 * w))
    raise ValueError(name)
FAMS = ["Q4", "Q6", "Q8", "PL1", "PL3", "SS"]

# ------------------------------------------------------------------ N1 determinant with the regulator (egr1_sympy.out)
SYMOUT = os.path.join(HERE, "egr1_sympy.out")
symtxt = open(SYMOUT).read() if os.path.exists(SYMOUT) else ""
DET = {}
for line in symtxt.splitlines():
    mm = re.match(r"^DETCOEF (\d+): (.*)$", line)
    if mm: DET[int(mm.group(1))] = compile(mm.group(2), "detcoef", "eval")
DETSYM = sorted(set(n for c in DET.values() for n in c.co_names) - {"I"})

VEL2 = (KPC / GYR) ** 2; ACC = KPC / GYR**2; RHOU = 1 / (K * GYR**2)
ZERO_DER = ["thb_x", "thb_tx", "thb_txx", "thb_xxx", "thb_xxxx", "thb_xxxxx", "thb_xxxxxx", "rhob_t", "rhob_x", "rhob_xx",
            "Pb_x", "Pb_xx", "Pb_xxx", "c_1", "c_2", "c_3", "c_4"]
def mcode(key, th):
    m, m1, m2, m3, m4 = key["m"](th)
    return (m * KPC**2, m1 * KPC**2 / GYR, m2 * KPC**2 / GYR**2, m3 * KPC**2 / GYR**3, m4 * KPC**2 / GYR**4)
def zone(L, r, re, key, thc):
    """Zone values at radius r (m) of the held layout, clock's expansion set to thc (s^-1); code units (flk1.py's background())."""
    mc = mcode(key, thc)
    Sb = L.Sbar(r, re) / VEL2; Nb = L.Nbar(r) / RHOU; D = L.D(r) / K
    return dict(m=mc[0], m2=mc[2], Sb=Sb, Nb=Nb, D=D, W2=1.0 + D, l2=mc[2] * Sb**2 / 2)

def detroots(vals, lam_kpc):
    k = 2 * math.pi / lam_kpc; ns = dict(vals); ns["k"] = k; ns["I"] = 1j
    missing = [q for q in DETSYM if q not in ns]
    if missing: raise KeyError(f"determinant symbol without a value: {missing}")
    deg = max(DET); c = np.array([complex(eval(DET[j], {"__builtins__": {}}, ns)) if j in DET else 0j for j in range(deg, -1, -1)])
    while abs(c[0]) == 0: c = c[1:]
    sg = np.roots(c)
    for _ in range(3):
        f = np.polyval(c, sg); df = np.polyval(np.polyder(c), sg); ok = np.abs(df) > 0; sg[ok] = sg[ok] - f[ok] / df[ok]
    res = float(np.max(np.abs(np.polyval(c, sg))) / np.max(np.abs(c) * np.max(np.abs(sg)) ** np.arange(len(c) - 1, -1, -1)))
    return sg, res

# ------------------------------------------------------------------ the rate function G of E1 (code units, K = 1)
KGRID = np.logspace(-4, 4, 200001)                                   # per kpc
def Gfun(k, m, W2, Nb, l2, c):
    return -(Nb - l2 * k**2 + c * k**4) * (k**2 * (W2 - 1.0) / W2 - m) / (m + k**2 / W2)
def maxrate(m, W2, Nb, l2, c):
    g = Gfun(KGRID, m, W2, Nb, l2, c); i = int(np.argmax(g))
    return (math.sqrt(g[i]) if g[i] > 0 else 0.0), float(2 * math.pi / KGRID[i]), g

RES = dict(lane="EGR1 numbers", mutate=MUT, header=HDR, units="kpc, Gyr, K = 1 (rates per Gyr)", det_symbols=DETSYM,
           det_degree_sigma=(max(DET) if DET else None))
P(f"EGR1 numbers{' MUTATE' if MUT else ''}. {HDR}")
P(f"Background: h {h}, Om {OM:.6f}, flat, radiation-free; theta_z = 3 H(z 2) = {THZ / H0:.6f} H0. Units kpc, Gyr, K = 1. Footings never pooled.")
if not DET: P("egr1_sympy.out has no DETCOEF lines: run egr1_sympy.py first"); sys.exit(2)
P(f"N1 determinant (regulator included) read from egr1_sympy.out: degree {max(DET)} in sigma; symbols {DETSYM}")

# ------------------------------------------------------------------ reference rows (N2) per footing
REF = {}
for foot, fp in FOOT.items():
    L = Layout(6e10, 3.0, fp["a0"], fp["mu_f"]); re_ = L.edge(QTOT); z = zone(L, 10 * KPC, re_, make_key("Q4", foot), 1.0 * H0)
    REF[foot] = dict(z, lam_ref=z["l2"] / (z["m"] * z["W2"]), l2_ref=z["l2"], dD=L.dD(10 * KPC) / K * KPC, a0c=fp["a0"] / ACC)
    P(f"  reference row [{foot}] (Q4, 6e10, r 10 kpc, expansion 1 H0): D/K {z['D']:.4f}, Nbar {z['Nb']:.4e} Gyr^-2, sqrt(K Nbar) {math.sqrt(z['Nb']):.3f}, "
      f"Omega = sqrt(D Nbar) {math.sqrt(z['D'] * z['Nb']):.3f} per Gyr, l2_ref {z['l2']:.4e} kpc^2 Gyr^-2, lam_ref {REF[foot]['lam_ref']:.4e} kpc^4, m {z['m']:.4e} kpc^-2")
RES["ref"] = REF

# ------------------------------------------------------------------ N3 (i) global problem on the held layout
def n3i_profiles(foot, n, cache={}):
    key = (foot, n)
    if key in cache: return cache[key]
    fp = FOOT[foot]; L = Layout(6e10, 3.0, fp["a0"], fp["mu_f"]); re_ = L.edge(QTOT)
    tj = json.load(open(os.path.join(TKS, "tks1.json"))); m2c = tj["N2"][foot]["m2_SI"] * KPC**2 / GYR**2; m0c = m0_of(foot) * KPC**2
    rk = np.linspace(2.0, 60.0, n); ri = rk[1:-1]; rh = 0.5 * (rk[:-1] + rk[1:]); hs = rk[1] - rk[0]
    Nb = np.array([L.Nbar(x * KPC) for x in ri]) / RHOU; D = np.array([L.D(x * KPC) for x in ri]) / K
    l2h = np.array([m2c * (L.Sbar(x * KPC, re_) / VEL2) ** 2 / 2 for x in rh])
    l2_10 = m2c * (L.Sbar(10 * KPC, re_) / VEL2) ** 2 / 2; D10 = L.D(10 * KPC) / K
    lam_q = l2_10 / (m0c * (1.0 + D10))
    cache[key] = dict(ri=ri, rh=rh, h=hs, Nb=Nb, D=D, l2h=l2h, lam_q=lam_q, m2c=m2c, m0c=m0c, l2_10=l2_10)
    return cache[key]
def n3i_run(foot, n, f):
    pr = n3i_profiles(foot, n); N = n - 2; hs = pr["h"]
    G1 = np.zeros((N + 1, N)); idx = np.arange(N)
    G1[idx, idx] = 1.0 / hs; G1[idx + 1, idx] = -1.0 / hs
    G2 = np.zeros((N, N)); G2[idx, idx] = -2.0 / hs**2; G2[idx[:-1], idx[:-1] + 1] = 1.0 / hs**2; G2[idx[1:], idx[1:] - 1] = 1.0 / hs**2
    c = f * pr["lam_q"] * pr["D"]
    Hm = np.diag(pr["Nb"]) - np.dot(G1.T, np.dot(np.diag(pr["l2h"]), G1)) + np.dot(G2.T, np.dot(np.diag(c), G2))
    Dh = np.diag(np.sqrt(pr["D"])); S = np.dot(Dh, np.dot(Hm, Dh)); S = 0.5 * (S + S.T)
    ev = np.linalg.eigvalsh(S)
    rate = math.sqrt(-ev[0]) if ev[0] < 0 else 0.0
    out = dict(n=n, h_kpc=hs, rate_per_Gyr=rate, min_eig=float(ev[0]), max_eig=float(ev[-1]), n_negative=int(np.sum(ev < 0)),
               min_over_max=float(ev[0] / ev[-1]))
    if f > 0: out["bound_per_Gyr"] = math.sqrt(float(np.max(pr["l2h"] ** 2 / (4 * f * pr["lam_q"]))))
    elif f < 0: out["bound_per_Gyr"] = None
    return out
NS = [100, 200, 400]; FS = [1e-4, 0.01, 1.0, 100.0]

# ------------------------------------------------------------------ N3 (ii) the mean
def mean_vals(foot, z, c0, timeders=False):
    key = make_key("Q4", foot); th = 3 * Hz(z); mc = mcode(key, th)
    rho = OMC * RHO_CRIT0 * (1 + z) ** 3 / RHOU; Sb = -rho / mc[0]
    vals = {s: 0.0 for s in ZERO_DER}
    vals.update(K=1.0, W_2=1.0, c_0=c0, m_0=mc[0], m_1=mc[1], m_2=mc[2], m_3=mc[3], m_4=mc[4], thb_xx=th * GYR, rhob_0=rho)
    if timeders:                                                    # choice B (beside): the mean's own time derivatives
        Hd = -1.5 * H0**2 * OM * (1 + z) ** 3
        vals.update(rhob_t=-th * GYR * rho, thb_txx=3 * Hd * GYR**2)
    return vals, dict(m=mc[0], rho=rho, Sb=Sb, l2=mc[2] * Sb**2 / 2, theta=th * GYR)
LAMS3 = [1.0, 0.5, 0.25]
def mean_table(c_of_foot, timeders=False):
    tab = {}
    for foot in FOOT:
        c0 = c_of_foot(foot)
        for z in (0.0, 2.0):
            vals, info = mean_vals(foot, z, c0, timeders)
            rows = []
            for lam in LAMS3:
                sg, res = detroots(vals, lam); i = int(np.argmax(sg.real)); k = 2 * math.pi / lam
                form = math.sqrt(info["m"] * c0 * k**4 / (info["m"] + k**2)) if c0 > 0 else 0.0
                rows.append(dict(lam_kpc=lam, max_re=float(sg[i].real), im=float(sg[i].imag), formula=form, residual=res,
                                 roots=[[float(q.real), float(q.imag)] for q in sg]))
            tab[f"{foot}|z{z:g}"] = dict(rows=rows, m=info["m"], rho=info["rho"], l2_mean=info["l2"], theta_per_Gyr=info["theta"], c=c0)
    return tab

# ================================================================== MUTATE
if MUT:
    P("MUTATE (a) N3 (i) with the law-keyed sign reversed, f = 1; (b) the mean with c = 0 and c reversed; (c) the reference row with D lowered by hand")
    MA = {}
    for foot in FOOT:
        rr = {n: n3i_run(foot, n, -1.0) for n in NS}; r0 = n3i_run(foot, 400, 0.0)["rate_per_Gyr"]
        q1, q2 = rr[200]["rate_per_Gyr"] / rr[100]["rate_per_Gyr"], rr[400]["rate_per_Gyr"] / rr[200]["rate_per_Gyr"]
        ok = bool(rr[400]["rate_per_Gyr"] > r0 and q1 > 2.4 and q2 > 2.4)
        MA[foot] = dict(rates={str(n): rr[n]["rate_per_Gyr"] for n in NS}, c0_rate_400=r0, ratios=[q1, q2], pass_=ok)
        P(f"  M-a [{foot}] c = -lam_q D: rates n 100/200/400 " + " / ".join(f"{rr[n]['rate_per_Gyr']:.4e}" for n in NS)
          + f" per Gyr (c = 0 at n 400: {r0:.4e}); ratios {q1:.3f}, {q2:.3f} (> 2.4) -> {'PASS' if ok else 'FAIL'}")
    MB = {}
    pos = mean_table(lambda f_: REF[f_]["l2_ref"] * 1.0)
    okb = True
    for nm, cf in (("c = 0", lambda f_: 0.0), ("c reversed", lambda f_: -REF[f_]["l2_ref"] * 1.0)):
        tb = mean_table(cf)
        for kk, v in tb.items():
            for a, b in zip(v["rows"], pos[kk]["rows"]):
                good = bool(a["max_re"] < 0.01 * b["max_re"]); okb &= good
                MB[f"{nm}|{kk}|{a['lam_kpc']:g}"] = dict(mut=a["max_re"], pos=b["max_re"], pass_=good)
                P(f"  M-b {nm} [{kk}] {a['lam_kpc']:g} kpc: largest Re sigma {a['max_re']:.4e} vs c > 0 {b['max_re']:.4e} per Gyr -> {'PASS' if good else 'FAIL'}")
    MC = {}; okc = True
    for foot in FOOT:
        z = REF[foot]; lam = z["lam_ref"]; Drow = z["D"]
        rq = [maxrate(z["m"], 1 + Drow, z["Nb"], z["l2"], lam * Drow**2 / Drow)[0]]
        rl = [maxrate(z["m"], 1 + Drow, z["Nb"], z["l2"], lam * Drow)[0]]
        for Dv in (1e-2, 1e-3, 1e-4):
            rq.append(maxrate(z["m"], 1 + Dv, z["Nb"], z["l2"], lam * Dv**2 / Drow)[0]); rl.append(maxrate(z["m"], 1 + Dv, z["Nb"], z["l2"], lam * Dv)[0])
        rises = all(b > a for a, b in zip(rq[:-1], rq[1:])); stays = all(abs(x / rl[0] - 1) <= 0.01 for x in rl[1:])
        ok = bool(rises and stays); okc &= ok
        MC[foot] = dict(D_steps=[Drow, 1e-2, 1e-3, 1e-4], quadratic=rq, linear=rl, rises=rises, stays=stays, pass_=ok)
        P(f"  M-c [{foot}] D = row {Drow:.4f} / 1e-2 / 1e-3 / 1e-4 K: c = lam_ref D^2/D_row: " + " / ".join(f"{x:.4f}" for x in rq)
          + f" (rises: {rises}); c = lam_ref D: " + " / ".join(f"{x:.4f}" for x in rl) + f" per Gyr (within 1 %: {stays}) -> {'PASS' if ok else 'FAIL'}")
    oka = all(v["pass_"] for v in MA.values())
    allok = bool(oka and okb and okc)
    P(f"M-a: {'PASS' if oka else 'FAIL'}; M-b: {'PASS' if okb else 'FAIL'}; M-c: {'PASS' if okc else 'FAIL'}")
    P(f"MUTATE: {'PASS' if allok else 'FAIL'}"); print(f"[wall {time.time() - T0:.1f} s]")
    RES.update(Ma=MA, Mb=dict(rows=MB, pass_=okb), Mc=MC, MUTATE_pass=allok)
    save(RES); sys.exit(0 if allok else 1)

# ================================================================== known answers KA1-KA3 (from egr1_sympy.out)
KA = {}
def symline(prefix): return any(l.strip().startswith(prefix) and l.strip().endswith("PASS") for l in symtxt.splitlines())
allN1 = "ALL N1 CHECKS: PASS" in symtxt
for nm, parts in (("KA1", ["KA1a", "KA1b", "KA1c"]), ("KA2", ["KA2"]), ("KA3", ["KA3a", "KA3b"])):
    d = {p_: symline(p_) for p_ in parts}
    KA[nm] = dict(parts=d, all_N1=allN1, pass_=bool(all(d.values()) and allN1))
    P(f"{nm} (egr1_sympy.out): {d}, all N1 checks {'PASS' if allN1 else 'FAIL'} -> {'PASS' if KA[nm]['pass_'] else 'FAIL'}")

# ================================================================== N2
P("N2 exact dispersion G(k) (E1's rate function), 200001 log-spaced k from 1e-4 to 1e4 per kpc; key Q4; rows r 10 / 30 kpc, expansion 0.01 / 0.1 / 1 H0")
P("   regulators: law-keyed c = f lam_ref D (f = 0.01, 1, 100); constant c = l2_ref ell^2 (ell = 1, 100 kpc); c = 0 beside. Largest sqrt(max(G, 0)) per Gyr @ wavelength kpc")
REGS = [("c0", None), ("f0.01", 0.01), ("f1", 1.0), ("f100", 100.0), ("ell1", 1.0), ("ell100", 100.0)]
N2 = []; ka5 = []
for foot, fp in FOOT.items():
    key = make_key("Q4", foot); ref = REF[foot]
    for (M, a) in MASSES:
        L = Layout(M, a, fp["a0"], fp["mu_f"]); re_ = L.edge(QTOT)
        for r in RADII:
            if r * KPC > re_:
                N2.append(dict(foot=foot, M=M, r_kpc=r, outside=True, edge_kpc=re_ / KPC)); continue
            for th in (0.01, 0.1, 1.0):
                z = zone(L, r * KPC, re_, key, th * H0); row = dict(foot=foot, M=M, r_kpc=r, theta_H0=th, gated=(M == 6e10), D=z["D"], Nb=z["Nb"],
                                                                     l2=z["l2"], m=z["m"], sqrtKNb=math.sqrt(z["Nb"]), reg={})
                for nm, pv in REGS:
                    if nm == "c0": c = 0.0
                    elif nm.startswith("f"): c = pv * ref["lam_ref"] * z["D"]
                    else: c = ref["l2_ref"] * pv**2
                    rate, wl, g = maxrate(z["m"], z["W2"], z["Nb"], z["l2"], c)
                    row["reg"][nm] = dict(rate=rate, wavelength_kpc=wl)
                    if nm.startswith("f"):
                        lam = pv * ref["lam_ref"]; bnd = max(z["l2"] ** 2 / (4 * lam), z["Nb"] + lam * z["m"] ** 2 * z["W2"] ** 2)
                        mx = float(np.max(g)); ok = bool(np.all(g <= bnd * (1 + 1e-12)))
                        ka5.append(dict(foot=foot, M=M, r=r, th=th, f=pv, maxG=mx, bound=bnd, ratio=mx / bnd, pass_=ok))
                N2.append(row)
                P(f"  [{foot}] {M:g} r {r:g} th {th:g} H0{'' if M == 6e10 else ' (info)'}: D/K {z['D']:.3f}, sqrt(K Nbar) {math.sqrt(z['Nb']):.3f}; "
                  + "; ".join(f"{nm} {row['reg'][nm]['rate']:.4g} @ {row['reg'][nm]['wavelength_kpc']:.3g}" for nm, _ in REGS))
okk5 = all(x["pass_"] for x in ka5)
KA["KA5"] = dict(n_checks=len(ka5), largest_maxG_over_bound=max(x["ratio"] for x in ka5), pass_=bool(okk5 and len(ka5) > 0))
P(f"KA5 G <= max(l_2^2/(4 lam), K Nbar + lam m^2 W''^2) at every grid point (tolerance 1e-12 relative), {len(ka5)} row x f checks: "
  f"largest max(G)/bound {KA['KA5']['largest_maxG_over_bound']:.6f} -> {'PASS' if KA['KA5']['pass_'] else 'FAIL'}")
RES["N2"] = N2; RES["KA5_rows"] = ka5

# ================================================================== N3 (i)
P("N3 (i) held layout 6e10 Msun, TKS1's quadratic key at rest, 2 <= r <= 60 kpc, Dirichlet, planar, S = D^1/2 H D^1/2 (symmetrised), eigvalsh")
N3i = {}
for foot in FOOT:
    N3i[foot] = {}
    pr = n3i_profiles(foot, 400)
    P(f"  [{foot}] lam_q = l_2/(m W'') at r 10 kpc = {pr['lam_q']:.4e} kpc^4 (l_2 {pr['l2_10']:.4e}, m_0 {pr['m0c']:.4e}, m_2 {pr['m2c']:.4e} code)")
    for f in [0.0] + FS:
        runs = {n: n3i_run(foot, n, f) for n in NS}
        N3i[foot][f"{f:g}"] = {str(n): v for n, v in runs.items()}
        P(f"    f {f:g}: " + "; ".join(f"n {n}: rate {v['rate_per_Gyr']:.5g}, eig min {v['min_eig']:.4e} max {v['max_eig']:.4e} (neg {v['n_negative']})"
                                    + (f", bound {v['bound_per_Gyr']:.5g}" if f > 0 else "") for n, v in runs.items()))
RES["N3i"] = N3i
tj = json.load(open(os.path.join(TKS, "tks1.json")))
ka4 = {}
for foot in FOOT:
    mine = N3i[foot]["0"]["400"]["rate_per_Gyr"]; ref = tj["N5"][foot]["runs"]["400"]["rate_per_Gyr"]
    ka4[foot] = dict(mine=mine, tks1=ref, rel=abs(mine / ref - 1), pass_=bool(abs(mine / ref - 1) <= 0.01))
KA["KA4"] = dict(rows=ka4, pass_=all(v["pass_"] for v in ka4.values()))
P("KA4 c = 0, n 400 against tks1.json N5 n 400 (1 %): " + "; ".join(f"[{f}] {v['mine']:.6g} vs {v['tks1']:.6g} (rel {v['rel']:.2e})" for f, v in ka4.items())
  + f" -> {'PASS' if KA['KA4']['pass_'] else 'FAIL'}")
GG = {}
eps = np.finfo(float).eps
for foot in FOOT:
    r0 = [N3i[foot]["0"][str(n)]["rate_per_Gyr"] for n in NS]; q = [r0[1] / r0[0], r0[2] / r0[1]]
    ctl = bool(all(1.6 <= x <= 2.4 for x in q))
    a = N3i[foot]["0.0001"]; agree = abs(a["400"]["rate_per_Gyr"] / a["200"]["rate_per_Gyr"] - 1) if a["200"]["rate_per_Gyr"] > 0 else float("nan")
    weak = bool(a["200"]["rate_per_Gyr"] > 0 and agree <= 0.01 and all(a[str(n)]["rate_per_Gyr"] <= a[str(n)]["bound_per_Gyr"] for n in (200, 400)))
    strong = {}
    for f in ("0.01", "1", "100"):
        strong[f] = bool(all(N3i[foot][f][str(n)]["min_eig"] > 100 * eps * N3i[foot][f][str(n)]["max_eig"] for n in NS))
    ok = bool(ctl and weak and all(strong.values()))
    GG[foot] = dict(control_ratios=q, control=ctl, weak_rel_200_400=agree, weak=weak, strong=strong, pass_=ok)
    P(f"  G-GLOBAL [{foot}]: control ratios {q[0]:.4f}, {q[1]:.4f} ({'PASS' if ctl else 'FAIL'}); f 1e-4: n 200/400 rel {agree:.2e}, under bound "
      f"({'PASS' if weak else 'FAIL'}); f 0.01/1/100 no negative eigenvalue, min > 100 eps max: {strong} -> {'PASS' if ok else 'FAIL'}")
RES["G_GLOBAL"] = GG

# ================================================================== N3 (ii) the mean
P("N3 (ii) the mean (P = 0, W'' = K, Omega_c h^2 0.11958, Q4, S = -K rho/m, expansion thb_xx = 3 H(z), v = 0): constant c = l2_ref (1 kpc)^2")
P("   choice A (gated): every background-derivative symbol 0 (" + ", ".join(ZERO_DER) + "); choice B (beside): A plus rhob_t = -3H rho, thb_txx = 3 dH/dt")
MA_ = mean_table(lambda f_: REF[f_]["l2_ref"]); MBt = mean_table(lambda f_: REF[f_]["l2_ref"], timeders=True)
GM = {}
for foot in FOOT:
    okf = True
    for z in ("z0", "z2"):
        v = MA_[f"{foot}|{z}"]; rr = [x["max_re"] for x in v["rows"]]; ff = [x["formula"] for x in v["rows"]]
        q = [rr[1] / rr[0], rr[2] / rr[1]] if min(rr) > 0 else [float("nan")] * 2
        within = [abs(a / b - 1) for a, b in zip(rr, ff)]
        ok = bool(min(rr) > 0 and all(1.6 <= x <= 2.4 for x in q) and all(w <= 0.05 for w in within)); okf &= ok
        vb = MBt[f"{foot}|{z}"]
        P(f"  [{foot}] {z}: m {v['m']:.4e} kpc^-2, rho {v['rho']:.4e} Gyr^-2, l_2 on the mean {v['l2_mean']:.4e}; largest Re sigma at 1 / 0.5 / 0.25 kpc: "
          + " / ".join(f"{x:.4f}" for x in rr) + "  (formula " + " / ".join(f"{x:.4f}" for x in ff) + f"); ratios {q[0]:.4f}, {q[1]:.4f}; "
          f"rel to formula {max(within):.2e}; max residual {max(x['residual'] for x in v['rows']):.1e} -> {'PASS' if ok else 'FAIL'}")
        P(f"      choice B: " + " / ".join(f"{x['max_re']:.4f}" for x in vb["rows"]) + "; roots at 1 kpc: "
          + ", ".join(f"{a:.4f}{b:+.4f}i" for a, b in v["rows"][0]["roots"]))
    GM[foot] = bool(okf)
    P(f"  G-MEAN [{foot}]: {'PASS' if okf else 'FAIL'}")
RES["N3ii_A"] = MA_; RES["N3ii_B"] = MBt; RES["G_MEAN"] = GM

# ================================================================== N4 information
P("N4 information (no gate, no line)")
N4 = {}
P("  (1) constant c = l2_ref ell^2: the zone's cap sqrt(D l_2)/(2 ell) (reference row) beside the mean's rate at 1 kpc (full determinant, choice A), and their product")
N4["const"] = {}
for foot in FOOT:
    ref = REF[foot]; rows = []
    for ell in (0.1, 1.0, 10.0, 100.0):
        cap = math.sqrt(ref["D"] * ref["l2"]) / (2 * ell); c0 = ref["l2_ref"] * ell**2; mr = {}
        for z in (0.0, 2.0):
            vals, info = mean_vals(foot, z, c0); sg, _ = detroots(vals, 1.0); mr[f"z{z:g}"] = float(sg.real.max())
        rows.append(dict(ell_kpc=ell, cap=cap, mean_z0=mr["z0"], mean_z2=mr["z2"], product_z0=cap * mr["z0"], product_z2=cap * mr["z2"]))
        P(f"    [{foot}] ell {ell:g} kpc: cap {cap:.4g} per Gyr; mean at 1 kpc z 0 {mr['z0']:.4g}, z 2 {mr['z2']:.4g} per Gyr; product {cap * mr['z0']:.4g} / {cap * mr['z2']:.4g} Gyr^-2")
    N4["const"][foot] = rows
P("  (2) law-keyed: per N2 row the window lam_lo = l_2^2/(4 K Nbar) < lam < lam_hi = K Nbar/(m^2 W''^2) (first term of E7's bound below K Nbar and the")
P("      added term lam m^2 W''^2 below K Nbar; the second term itself, K Nbar + lam m^2 W''^2, always exceeds K Nbar), in units of lam_ref")
N4["window"] = []
for row in N2:
    if row.get("outside"): continue
    W2 = 1 + row["D"]; lo = row["l2"] ** 2 / (4 * row["Nb"]); hi = row["Nb"] / (row["m"] ** 2 * W2**2); lr = REF[row["foot"]]["lam_ref"]
    N4["window"].append(dict(foot=row["foot"], M=row["M"], r=row["r_kpc"], th=row["theta_H0"], lo=lo / lr, hi=hi / lr, open=bool(lo < hi), hi_over_lo=hi / lo))
    P(f"    [{row['foot']}] {row['M']:g} r {row['r_kpc']:g} th {row['theta_H0']:g}: lam/lam_ref in ({lo / lr:.4e}, {hi / lr:.4e}); hi/lo {hi / lo:.4e} ({'open' if lo < hi else 'EMPTY'})")
P("  (3) ILLUSTRATIVE: per key family and mass, end state's zone values (at rest, r 10 / 30 kpc), expansion set by hand across (0, theta_z]:")
P("      sqrt(max l_2 x max(m W'')/2) (the smallest rate one constant lam can guarantee, from E7's two terms) beside sqrt(K Nbar); per Gyr")
N4["guarantee"] = {}
thg = np.linspace(0.0, THZ, 200001)
for foot, fp in FOOT.items():
    for nm in FAMS:
        key = make_key(nm, foot); mm = np.array([key["m"](t_) for t_ in thg])
        mpp_max = float(mm[:, 2].max()) * KPC**2 / GYR**2; m_max = float(mm[:, 0].max()) * KPC**2
        for (M, a) in MASSES:
            L = Layout(M, a, fp["a0"], fp["mu_f"]); re_ = L.edge(QTOT)
            for r in RADII:
                if r * KPC > re_: continue
                Sb = L.Sbar(r * KPC, re_) / VEL2; Nb = L.Nbar(r * KPC) / RHOU; W2 = 1 + L.D(r * KPC) / K
                l2max = mpp_max * Sb**2 / 2; gr = math.sqrt(l2max * m_max * W2 / 2)
                N4["guarantee"][f"{foot}|{nm}|{M:g}|{r:g}"] = dict(rate=gr, sqrtKNb=math.sqrt(Nb), ratio=gr / math.sqrt(Nb))
        P(f"    [{foot}] {nm}: " + "; ".join(f"{k_.split('|')[2]} r {k_.split('|')[3]}: {v['rate']:.4g} vs {v['sqrtKNb']:.4g}"
                                         for k_, v in N4["guarantee"].items() if k_.startswith(f"{foot}|{nm}|")))
P("  (4) reference row: regulator length sqrt(c/l_2) and the zone's oscillation frequency sqrt(-G) at 1 kpc beside Omega = sqrt(D Nbar)")
N4["length_freq"] = {}
for foot in FOOT:
    ref = REF[foot]; k1 = 2 * math.pi; Om = math.sqrt(ref["D"] * ref["Nb"]); rr = {}
    for nm, pv in REGS[1:]:
        c = pv * ref["lam_ref"] * ref["D"] if nm.startswith("f") else ref["l2_ref"] * pv**2
        g1 = float(Gfun(np.array([k1]), ref["m"], ref["W2"], ref["Nb"], ref["l2"], c)[0])
        rr[nm] = dict(length_kpc=math.sqrt(c / ref["l2"]), freq_1kpc=(math.sqrt(-g1) if g1 < 0 else None), growth_1kpc=(math.sqrt(g1) if g1 > 0 else None))
    N4["length_freq"][foot] = dict(Omega=Om, rows=rr)
    P(f"    [{foot}] Omega {Om:.4g} per Gyr; " + "; ".join(f"{nm}: length {v['length_kpc']:.4g} kpc, " + (f"frequency {v['freq_1kpc']:.4g}" if v['freq_1kpc'] else f"GROWTH {v['growth_1kpc']:.4g}")
                                                      for nm, v in rr.items()))
P("  (5) the P equation of the law-keyed form at P = 0 (egr1_sympy.out): S_x - W'(P) - (lam/2) W'''(P) theta_xxx^2 = 0, W'''(0+-) = +-2 K^2/a0:")
for foot in FOOT:
    ref = REF[foot]; P(f"    [{foot}] c'(0+-) = +-2 K^2 lam_ref/a0 = +-{2 * ref['lam_ref'] / ref['a0c']:.4e} (code units, a0 = {ref['a0c']:.4e} kpc Gyr^-2): set-valued where theta_xxx != 0")
P("  (6) real part a frozen root acquires from the gradient of c (N1, static layout at rest: Re tau = +-(3/2) sqrt(D c) c_x/c, exactly the lead's")
P("      estimate), reference row, c = lam_ref D (f = 1), c_x = lam_ref dD/dr; Re sigma = Re tau k at 1 kpc:")
N4["transport"] = {}
for foot in FOOT:
    ref = REF[foot]; c = ref["lam_ref"] * ref["D"]; cx = ref["lam_ref"] * ref["dD"]; k1 = 2 * math.pi
    ns = dict(Pb_x=1.0, c_1=cx, K=1.0, W_2=ref["W2"], w=math.sqrt(ref["D"] * c))
    line = [l for l in symtxt.splitlines() if l.startswith("RETAU_STATIC:")][0].split(":", 1)[1]
    retau = abs(eval(line, {"__builtins__": {}}, ns)); est = 1.5 * math.sqrt(ref["D"] * c) * abs(cx) / c
    shows_none = all(N3i[foot][f]["400"]["n_negative"] == 0 for f in ("0.01", "1", "100"))
    N4["transport"][foot] = dict(dD_dr=ref["dD"], Re_tau=retau, lead_estimate=est, Re_sigma_1kpc=retau * k1, label=("amplitude transport, not growth" if shows_none else "(N3 (i) shows growth)"))
    P(f"    [{foot}] dD/dr {ref['dD']:.4e} per kpc; |Re tau| {retau:.4e} kpc/Gyr (lead's form {est:.4e}); +-{retau * k1:.4g} per Gyr at 1 kpc"
      f" (the zone's frequency there {N4['length_freq'][foot]['rows']['f1']['freq_1kpc']:.4g}) -- {N4['transport'][foot]['label']}")
P("  (7) FLAG beside (from N1, not frozen): with c = lam (W'' - K) and a background expansion gradient theta_xxx the principal symbol is")
P("      omega^2 = -lam D^2 + lam^2 theta_xxx^2 K^4 [1 + 3 (1-u)^2]/(a0^2 (1-u)^6); growth ~ k^2 above theta_xxx_crit; reference row:")
N4["thxxx_crit"] = {}
for foot in FOOT:
    ref = REF[foot]; one_u = 1 / math.sqrt(1 + ref["D"]); rr = {}
    for nm, pv in REGS[1:4]:
        lam = pv * ref["lam_ref"]; crit = ref["D"] * ref["a0c"] * one_u**3 / math.sqrt(lam * (1 + 3 * one_u**2))
        rr[nm] = dict(crit_per_Gyr_kpc=crit, crit_H0_per_kpc=crit / (H0 * GYR))
    edge = {nm: 2 * pv * ref["lam_ref"] / ref["a0c"] for nm, pv in REGS[1:4]}
    N4["thxxx_crit"][foot] = dict(u=1 - one_u, rows=rr, edge_rate_coeff=edge)
    P(f"    [{foot}] u {1 - one_u:.4f}: theta_xxx_crit " + "; ".join(f"{nm}: {v['crit_H0_per_kpc']:.4e} H0/kpc" for nm, v in rr.items())
      + "; at the law's edge omega = 2 lam K^2 |theta_xxx|/a0: " + "; ".join(f"{nm}: {v:.4e} kpc^2 x |theta_xxx| (Gyr^-1 kpc^-1)" for nm, v in edge.items()))
RES["N4"] = N4

# ================================================================== gates and words
KA_ALL = all(v["pass_"] for v in KA.values()); RES["KA"] = KA; RES["KA_all_pass"] = KA_ALL
P("Gates and words (section 4; numbers side only, each word also needs a Lean theorem the lead checks)")
P(f"Known answers: " + ", ".join(f"{k_} {'PASS' if v['pass_'] else 'FAIL'}" for k_, v in KA.items()))
const_ok = KA_ALL and KA["KA3"]["pass_"] and all(GM.values())
law_ok = KA_ALL and KA["KA5"]["pass_"] and all(v["pass_"] for v in GG.values())
P(f"WORD: [constant] {'CONSTANT REGULATOR: MEAN ELLIPTIC -- numbers side (KA3, G-MEAN both footings); needs Lean E4' if const_ok else ('NOT EVALUABLE (a known answer failed)' if not KA_ALL else '(no word: G-MEAN or KA3 fails)')}")
P(f"WORD: [law-keyed] {'LAW-KEYED REGULATOR: BAND REMOVED (linear, static layout) -- numbers side (KA5, G-GLOBAL both footings); needs Lean E7' if law_ok else ('NOT EVALUABLE (a known answer failed)' if not KA_ALL else '(no word: G-GLOBAL or KA5 fails)')}")
if not KA_ALL: lane = "NOT EVALUABLE"
elif const_ok and law_ok: lane = ("REGULATOR FOUND IN ONE FORM ONLY (coefficient proportional to W'' - K; POSTULATE with one new constant; linear level)"
                                  " -- numbers side only; needs Lean E4, E7 (and E1-E3, E5, E6, E9, E10 for REGULATOR THEOREMS PROVED)")
elif (not all(GM.values())) and not law_ok: lane = "(numbers: G-MEAN finds no growth and the law-keyed form fails; see section 4)"
else: lane = "(no lane word from the numbers)"
P(f"WORD: [lane, numbers alone support] {lane}")
RES["words"] = dict(constant=const_ok, law_keyed=law_ok, G_MEAN=GM, G_GLOBAL={f: v["pass_"] for f, v in GG.items()}, lane_numbers_support=lane)
print(f"[wall {time.time() - T0:.1f} s]")
save(RES); sys.exit(0 if KA_ALL else 1)
