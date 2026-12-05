#!/usr/bin/env python3
"""X14B: pasted fold completions graded by X14's frozen tests plus F (slicing), K (vorticity), N (new scale).
Criteria: FROZEN_CRITERIA.md (committed alone). Machinery copied (not imported) from
rebuild_2026_10_22/X14_caustic_completion/x14_caustic_completion.py, which runs and writes its own outputs on import:
  disp      <- lines 107-132 (X3's disp_switched, as X14 copied it)
  to_Mth    <- lines 135-138;  chi <- 141-143;  large_k / exponent_table <- 497-515;  aqual_point <- 431-435
  NUM loop  <- 438-461;  C1 window <- 573-603;  C5 block <- 703-713
Run:  PYTHONHASHSEED=0 OMP_NUM_THREADS=1 nice -n 17 python3 x14b_grade.py      (exit 0 iff KA1-KA5, T1, M1, M2 hold)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
Cold dark energy is a gravitating field component, never a particle.
"""
import json
import math
import os
import resource
import sys
import time

import numpy as np
import sympy as sp
from sympy.calculus.euler import euler_equations

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "x14b_grade.out")
JS = os.path.join(HERE, "x14b_results.json")
X14_JSON = os.path.join(HERE, "..", "..", "rebuild_2026_10_22", "X14_caustic_completion",
                        "x14_caustic_completion_results.json")
T0 = time.time()
_lines = []
CHECKS = []
RES = {"checks": CHECKS}


def log(s=""):
    print(s, flush=True)
    _lines.append(s)


def check(cid, ok, value, line, required=True):
    ok = bool(ok)
    CHECKS.append({"id": cid, "pass": ok, "value": str(value), "line": line, "required": required})
    log(f"  [{'PASS' if ok else 'FAIL'}] {cid}: {value}   (line: {line})")
    return ok


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (bool, np.bool_)):
        return bool(o)
    if isinstance(o, (np.floating, float)):
        return float(o)
    if isinstance(o, (np.integer, int)):
        return int(o)
    if isinstance(o, sp.Basic):
        return str(o)
    return o


def rel(a, b):
    return abs(a - b) / abs(b)


# ------------------------------------------------------------------ constants (copied from X14 lines 72-86)
G = 6.67430e-11
C_SI = 299792458.0
GM_SUN = 1.32712440018e20
KPC = 3.0856775814913673e19
MPC = 1e3 * KPC
PC = KPC / 1e3
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}            # FITTED (kappa = 1/2)
LSTAR_PC = {"canonical": 21.682, "alt": 22.849}                 # X14's floor values (KA only)
H0_SI = 67.2e3 / MPC
M_MW = 6e10
W_KMS = [68.75, 74.8]
R_FOLD_KPC = [11.0, 33.0, 73.0, 91.0, 156.0]
MUK_S4 = 0.1 / MPC
MUK_GAL = 0.03 / MPC
MUK_CAP = 10.0 / MPC
MUK_P9 = 1e9 / MPC                                              # ADOPTED (P9)
KAPPA = 0.5
L_RUN_PC = 25.0                                                 # L* as run (RTS1)
L_FLOOR_PC = {"canonical": 21.7, "alt": 22.9}                   # RTS1 floors
FOREST_K = 17.0 / MPC                                           # FLH1 R13 forest line (physical, z 2)
FOREST_CS = 13e3                                                # m/s
RHO_WEB = (FOREST_K * FOREST_CS) ** 2 / (4 * math.pi * G)      # implied z 2 mean cold density
KSI = 4 * math.pi * G / C_SI ** 2                               # K in m/kg (lengths)

# ================================================================== PART A: X14 machinery (copied)
log("X14B: pasted fold completions on X14's frozen tests + F, K, N")
log("=" * 110)
log("PART A: X14 machinery and known answers KA1-KA5")
k, om = sp.symbols("k omega", positive=True)
r0 = sp.Symbol("rho0", real=True)
th = sp.Symbol("theta", real=True)
ML, MT = sp.symbols("M_L M_T", positive=True)
K, gL, muK = sp.symbols("K gamma_L mu_K", positive=True)
Bc = sp.Symbol("B", positive=True)
nu = sp.Symbol("nu", positive=True)
W2 = sp.Symbol("W2")
Mth = sp.Symbol("M_theta", positive=True)


def disp(theta_val, cont_extra=0, pois_factor=1, bern_extra=0, muK2=None, roots=False):
    """X14 lines 107-132, verbatim logic (X3's disp_switched extended by one class term)."""
    dphi, dsig, dXi, drho = sp.symbols("dphi dsigma dXi drho")
    dP = sp.symbols("dP0:3")
    kh = sp.Matrix([0, 0, 1])
    Ph = sp.Matrix([sp.sin(th), 0, sp.cos(th)])
    Hm = K * (MT * sp.eye(3) + (ML - MT) * Ph * Ph.T)
    dPv = sp.Matrix(dP)
    mu2 = muK ** 2 if muK2 is None else muK2
    Peq = sp.I * k * kh * dXi - theta_val * gL * k ** 2 * kh * (kh.dot(dPv)) - Hm * dPv
    eqs_ = [-k ** 2 * pois_factor * dphi - K * drho, drho - (sp.I * k * kh.dot(dPv) - mu2 * dXi / K),
            -sp.I * om * drho + (r0 + cont_extra) * k ** 2 * dsig, dXi - (dphi + sp.I * om * dsig + bern_extra * drho)] \
        + list(Peq)
    Msys = sp.linear_eq_to_matrix(eqs_, [dphi, dsig, dXi, drho] + list(dP))[0]
    det = sp.factor(sp.simplify(Msys.det()))
    poly_deg = sp.degree(sp.expand(sp.numer(sp.together(det))), om)
    sol_ = sp.solve(sp.Eq(det.subs(om, sp.sqrt(W2)), 0), W2)
    w2 = sp.simplify(sol_[0]) if len(sol_) == 1 else None
    if roots:
        return w2, poly_deg, len(sol_)
    return w2


def to_Mth(expr):
    return sp.simplify(sp.simplify(expr.subs(ML, 1 / ((1 / Mth - sp.sin(th) ** 2 / MT) / sp.cos(th) ** 2))))


def chi(theta_val, mu2=None):
    m2 = muK ** 2 if mu2 is None else mu2
    return k ** 2 / (K * Mth + theta_val * gL * k ** 2) + m2 / K


rp = sp.Symbol("r_p", positive=True)
dMp = sp.Symbol("dM", positive=True)


def large_k(w2, n):
    return sp.simplify(sp.limit(w2 / k ** n, k, sp.oo))


def exponent_table(w2):
    out = {}
    for sgn, lab in ((1, "rho+"), (-1, "rho-")):
        e = sp.simplify(w2.subs(r0, sgn * rp).subs(Mth, 1 + dMp))
        lead = None
        for n in (6, 4, 2, 0):
            c_ = large_k(e, n)
            if c_ != 0 and c_.is_finite is not False and c_ not in (sp.oo, -sp.oo):
                lead = (n, sp.simplify(c_))
                break
        out[lab] = {"n": lead[0] if lead else None, "coef": str(lead[1]) if lead else None,
                    "coef_positive": bool(sp.simplify(lead[1]).is_positive) if lead else None}
    return out


def aqual_point(r_m, a0v, GM):
    gN = GM / r_m ** 2
    g = 0.5 * (gN + math.sqrt(gN * gN + 4 * a0v * gN))
    Krho = 2 * a0v * GM / (r_m * math.sqrt(GM * GM + 4 * a0v * GM * r_m * r_m))
    return g, g / a0v, Krho


X14 = json.load(open(X14_JSON))

# ---- KA1: X3 B1-S (X14's R0)
w2_v3 = {}
r0res = {}
for tv in (1, 0):
    w = disp(tv)
    w2_v3[tv] = w
    r0res[tv] = sp.simplify(to_Mth(w) - sp.simplify(r0 * (k ** 2 / chi(tv) - K)))
check("KA1", all(v == 0 for v in r0res.values()), f"residuals {r0res}", "X3's B1-S reproduced on Theta 1 and 0")

# ---- fold-location numbers (X14 lines 438-461)
GM_MW = M_MW * GM_SUN
NUM = {}
for foot, a0v in FOOT.items():
    Ls = LSTAR_PC[foot] * PC
    NUM[foot] = []
    for r_k in R_FOLD_KPC:
        g, xv, Krho = aqual_point(r_k * KPC, a0v, GM_MW)
        c0 = Ls * math.sqrt(Krho / 2.0)
        NUM[foot].append({"r_kpc": r_k, "x": xv, "K_rho_ph_s-2": Krho, "rho_ph": Krho / (4 * math.pi * G),
                          "c0": c0, "Mach": min(w_ * 1e3 / c0 for w_ in W_KMS),
                          "q_K_S4": (1 + xv) * MUK_S4 * r_k * KPC})
mach_min = {f: min(r["Mach"] for r in NUM[f]) for f in FOOT}
qk = {f: max(r["q_K_S4"] for r in NUM[f] if r["r_kpc"] in (11.0, 156.0)) for f in FOOT}


# ---- KA2: C1 window (X14 lines 573-603)
def beta_max_at(mu):
    return 2 * H0_SI ** 2 / (C_SI ** 2 * mu ** 2 - 3 * H0_SI ** 2)


def beta_min_cons(foot):
    bm = []
    for r_ in NUM[foot]:
        for w_ in W_KMS:
            ww = (w_ * 1e3) ** 2
            den = r_["x"] * C_SI ** 2 - 3 * ww
            bm.append(2 * ww / den if den > 0 else float("inf"))
    return max(bm)


BMIN = {f: beta_min_cons(f) for f in FOOT}
BMAX = {"mu_0.1": beta_max_at(MUK_S4), "mu_0.03": beta_max_at(MUK_GAL), "mu_P9": beta_max_at(MUK_P9)}
xw = X14["classes"]["C1"]["FT_window"]
ka2 = all(rel(BMIN[f], xw["beta_min_conservative(M-1=x)"][f]) < 1e-6 for f in FOOT) and \
    rel(BMAX["mu_0.1"], xw["beta_max"]["mu_0.1"]) < 1e-6 and rel(BMAX["mu_0.03"], xw["beta_max"]["mu_0.03"]) < 1e-6
check("KA2", ka2, f"beta_min {BMIN}; beta_max(0.1) {BMAX['mu_0.1']:.7e}, (0.03) {BMAX['mu_0.03']:.7e}",
      "X14's C1 window reproduced (relative <= 1e-6)")

# ---- KA3: C3 row
x3m = X14["F5"]["Mach_min"]
x3q = X14["F5"]["q_K_max"]
C3 = {"P1": "PASS", "P2": "PASS", "P4": "PASS (3)", "P5": "PASS", "P6": "PASS", "FT": "FAIL"}
x14c3 = X14["classes"]["C3"]
same_c3 = all(x14c3[p]["grade"] == C3[p].split(" ")[0] for p in ("P1", "P2", "P4", "P5", "P6", "FT"))
ka3 = same_c3 and all(rel(mach_min[f], x3m[f]) < 1e-4 and rel(qk[f], x3q[f]["S4_decisive_11_156"]) < 1e-4 for f in FOOT)
check("KA3", ka3, f"grades {C3}; Mach_min {mach_min}; q_K(S4) {qk}", "X14's C3 row reproduced")

# ---- KA4: C5 row
w2c5 = to_Mth(disp(0, bern_extra=(nu ** 2 * k ** 2 / (4 * r0))))
r_c5 = sp.simplify(w2c5 - (r0 * (k ** 2 / chi(0) - K) + nu ** 2 * k ** 4 / 4))
et5 = exponent_table(w2c5.subs(muK, 0))
zl = sp.Symbol("z", positive=True)
sq = sp.Symbol("s_c", positive=True)
Qqp = sp.simplify(-(nu ** 2 / 2) * sp.diff(sp.sqrt(sq * zl), zl, 2) / sp.sqrt(sq * zl))
ka4 = r_c5 == 0 and all(et5[l]["n"] == 4 and et5[l]["coef"] == "nu**2/4" for l in et5) and \
    sp.simplify(Qqp - nu ** 2 / (8 * zl ** 2)) == 0 and X14["classes"]["C5"]["P4"]["grade"] == "FAIL" and \
    X14["classes"]["C5"]["FT"]["grade"] == "PASS-LIT"
check("KA4", ka4, f"residual {r_c5}; exponents {et5}; Q_nu {Qqp}; P4 FAIL (4), P6 FAIL, FT PASS-LIT",
      "X14's C5 row reproduced")

# ---- KA5: C7 row; c_T^2 = 1/(1 - c13) re-derived from the TT perturbation of the aether terms
tt, xx, yy, zz_ = sp.symbols("t x y z", real=True)
X4 = [tt, xx, yy, zz_]
eps = sp.Symbol("epsilon")
hpf = sp.Function("h")(tt, zz_)
gmat = sp.diag(-1, 1 + eps * hpf, 1 - eps * hpf, 1)
ginv = gmat.inv()


def christoffel(g, gi):
    return [[[sp.simplify(sum(gi[a, d] * (sp.diff(g[d, b], X4[c]) + sp.diff(g[d, c], X4[b]) - sp.diff(g[b, c], X4[d]))
                              for d in range(4)) / 2) for c in range(4)] for b in range(4)] for a in range(4)]


Gam = christoffel(gmat, ginv)
u_low = [-1, 0, 0, 0]
Du = sp.Matrix(4, 4, lambda a, b: sp.diff(u_low[b], X4[a]) - sum(Gam[c][a][b] * u_low[c] for c in range(4)))
Du_up = ginv * Du * ginv
c1s, c3s = sp.symbols("c_1 c_3")
aeth = sum(Du[a, b] * Du_up[a, b] for a in range(4) for b in range(4)) * c1s + \
    sum(Du[a, b] * Du_up[b, a] for a in range(4) for b in range(4)) * c3s
Kij = sp.Matrix(3, 3, lambda i, j: sp.diff(gmat[i + 1, j + 1], tt) / 2)
KK = sum(Kij[i, j] * Kij[l, m] * ginv[i + 1, l + 1] * ginv[j + 1, m + 1] for i in range(3) for j in range(3)
         for l in range(3) for m in range(3))
r_ka5 = sp.simplify(aeth - (c1s + c3s) * KK)
x14c7 = X14["classes"]["C7"]
ka5 = r_ka5 == 0 and x14c7["P4"]["grade"] == "FAIL" and x14c7["P5"]["grade"] == "PASS-WITH-BOUND" and \
    x14c7["FT"]["grade"] == "FAIL" and x14c7["P6"]["grade"].startswith("FAIL")
check("KA5", ka5, f"c1 DuDu + c3 DuDu^T - (c1+c3) K_ij K^ij = {r_ka5} (exact, TT about u = dt): kinetic "
      f"(1 - c13) K_ij K^ij, gradient unchanged -> c_T^2 = 1/(1 - c13); grades P4 FAIL (5), P5 PASS-WITH-BOUND, P6 FAIL, FT FAIL",
      "X14's C7 row reproduced")
RES["known_answers"] = {"beta_min": BMIN, "beta_max": BMAX, "Mach_min": mach_min, "q_K_S4": qk,
                        "C5_exponents": et5, "C7_TT_residual": str(r_ka5)}

# ================================================================== PART B: the shared lines (N, K-sym)
log("")
log("PART B: N lines and the symmetry statement")


def ngal_speed_needed():
    return max(W_KMS) * 1e3


def n_window_power(foot, gamma):
    """c^2 = c_web^2 (rho/rho_web)^(gamma-1) with c_web = 13 km/s at most: is c >= w_max at every fold location?"""
    return min(FOREST_CS * (r["rho_ph"] / RHO_WEB) ** ((gamma - 1) / 2) for r in NUM[foot]) >= ngal_speed_needed()


gamma_min = {}
for foot in FOOT:
    rmin = min(r["rho_ph"] for r in NUM[foot])
    gamma_min[foot] = 1 + 2 * math.log(ngal_speed_needed() / FOREST_CS) / math.log(rmin / RHO_WEB)
log(f"  rho_web (z 2, FLH1 line) = {RHO_WEB:.3e} kg/m^3; phantom at fold locations "
    + "; ".join(f"{f}: {min(r['rho_ph'] for r in NUM[f]):.3e}-{max(r['rho_ph'] for r in NUM[f]):.3e}" for f in FOOT))
log(f"  power-law pressure c^2 ~ rho^(gamma-1): window opens only for gamma >= {gamma_min}")
RES["N_lines"] = {"rho_web_z2": RHO_WEB, "w_max_m_s": ngal_speed_needed(), "forest_cs_m_s": FOREST_CS,
                  "gamma_min_power_law": gamma_min,
                  "gamma_2_window": {f: n_window_power(f, 2.0) for f in FOOT},
                  "gamma_1_window": {f: n_window_power(f, 1.0) for f in FOOT}}

# K-sym: planar and spherical flows are curl-free
vfun = sp.Function("v")
vpl = sp.Matrix([vfun(tt, xx), 0, 0])
rr = sp.sqrt(xx ** 2 + yy ** 2 + zz_ ** 2)
vsp = sp.Matrix([xx, yy, zz_]) * vfun(tt, rr) / rr


def curl3(v):
    return sp.Matrix([sp.diff(v[2], yy) - sp.diff(v[1], zz_), sp.diff(v[0], zz_) - sp.diff(v[2], xx),
                      sp.diff(v[1], xx) - sp.diff(v[0], yy)])


ksym = all(sp.simplify(e) == 0 for e in list(curl3(vpl)) + list(curl3(vsp)))
check("K-sym", ksym, "curl(v(x,t) e_x) = 0, curl(v(r,t) e_r) = 0", "no vorticity in X14's FT geometries, any class",
      required=False)

# ================================================================== PART C: classes
CL = {}
log("")
log("PART C: the classes")

# ---------------- C10 Clebsch clock
log(" C10 Clebsch clock")
tau_f, al_f, be_f = [sp.Function(n_)(*X4) for n_ in ("tau", "alpha", "beta")]


def d1(f):
    return [sp.diff(f, v) for v in X4]


Vc = [d1(tau_f)[a] + al_f * d1(be_f)[a] for a in range(4)]
dV = [[sp.diff(Vc[b], X4[a]) - sp.diff(Vc[a], X4[b]) for b in range(4)] for a in range(4)]
twist_ok = True
for (a, b, c) in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]:
    VdV = Vc[a] * dV[b][c] + Vc[b] * dV[c][a] + Vc[c] * dV[a][b]
    tdb = sp.Matrix([[d1(tau_f)[i], d1(al_f)[i], d1(be_f)[i]] for i in (a, b, c)]).det()
    twist_ok &= sp.simplify(sp.expand(VdV - tdb)) == 0
check("C10-F", twist_ok, "V ^ dV = d tau ^ d alpha ^ d beta (all four components, residual 0)",
      "C10 has a slicing iff d tau, d alpha, d beta are dependent (alpha = 0 is the linear-cosmology sector)", required=False)
# EL: L = G(V_t, V_x) in 1+1 (generic function) -> Pi.d alpha = 0 and Pi.d beta = 0
t2, x2 = sp.symbols("t x", real=True)
ta, aa, bb = [sp.Function(n_)(t2, x2) for n_ in ("tau", "alpha", "beta")]
gc = sp.symbols("g0:10")
v1, v2 = sp.symbols("v1 v2")
Gexpr = sum(gc[n_] * v1 ** i_ * v2 ** j_ for n_, (i_, j_) in enumerate(
    [(2, 0), (1, 1), (0, 2), (3, 0), (2, 1), (1, 2), (0, 3), (4, 0), (2, 2), (0, 4)]))   # generic polynomial G(V)
Vt = sp.diff(ta, t2) + aa * sp.diff(bb, t2)
Vx = sp.diff(ta, x2) + aa * sp.diff(bb, x2)
Lc = Gexpr.subs({v1: Vt, v2: Vx}, simultaneous=True)
elc = euler_equations(Lc, [ta, aa, bb], [t2, x2])
Pi_t = sp.diff(Gexpr, v1).subs({v1: Vt, v2: Vx}, simultaneous=True)
Pi_x = sp.diff(Gexpr, v2).subs({v1: Vt, v2: Vx}, simultaneous=True)
res_alpha = sp.simplify(elc[1].lhs - (Pi_t * sp.diff(bb, t2) + Pi_x * sp.diff(bb, x2)))
res_beta = sp.simplify(sp.expand(elc[2].lhs - aa * elc[0].lhs + (Pi_t * sp.diff(aa, t2) + Pi_x * sp.diff(aa, x2))))
res_beta2 = sp.simplify(sp.expand(elc[2].lhs - aa * elc[0].lhs - (Pi_t * sp.diff(aa, t2) + Pi_x * sp.diff(aa, x2))))
c10_el = res_alpha == 0 and (res_beta == 0 or res_beta2 == 0)
# Lie transport identity in 4D: L_Pi (d alpha ^ d beta) = d(Pi.d alpha) ^ d beta + d alpha ^ d(Pi.d beta)
PiV = [sp.Function(f"Pi{a}")(*X4) for a in range(4)]


def lie_scalar(f):
    return sum(PiV[m] * sp.diff(f, X4[m]) for m in range(4))


def two_form(f, g_):
    return [[sp.diff(f, X4[a]) * sp.diff(g_, X4[b]) - sp.diff(f, X4[b]) * sp.diff(g_, X4[a]) for b in range(4)]
            for a in range(4)]


wab = two_form(al_f, be_f)
lie_ok = True
for a in range(4):
    for b in range(4):
        L_w = sum(PiV[m] * sp.diff(wab[a][b], X4[m]) for m in range(4)) + \
            sum(sp.diff(PiV[m], X4[a]) * wab[m][b] + sp.diff(PiV[m], X4[b]) * wab[a][m] for m in range(4))
        rhs = two_form(lie_scalar(al_f), be_f)[a][b] + two_form(al_f, lie_scalar(be_f))[a][b]
        lie_ok &= sp.simplify(sp.expand(L_w - rhs)) == 0
check("C10-K", c10_el and lie_ok, f"EL(alpha) = Pi.d beta (res {res_alpha}); EL(beta) - alpha EL(tau) = -+Pi.d alpha "
      f"(res {res_beta if res_beta == 0 else res_beta2}); L_Pi(dα^dβ) = d(Pi.dα)^dβ + dα^d(Pi.dβ) (residual 0)",
      "C10: alpha, beta are carried by the conserved current, so d alpha ^ d beta = 0 is Lie-transported: "
      "NEVER BEFORE A FOLD (while Pi is a regular forward flow)", required=False)
# M1: alpha with a source s: Pi.d alpha = s -> L_Pi(dα^dβ) = ds ^ dβ != 0 for a generic s with alpha = 0 initially
s_src = xx ** 2 + yy
beta_ex = zz_ + xx
m1_form = two_form(s_src, beta_ex)
m1_nonzero = any(sp.simplify(m1_form[a][b]) != 0 for a in range(4) for b in range(4))
check("M1", m1_nonzero, f"with Pi.d alpha = s = x^2 + y, d s ^ d beta has component (x,y) = {m1_form[1][2]}",
      "MUTATE: a sourced alpha generates vorticity from alpha = 0 (K-gen bites)")
# DOF: momenta pi_tau = Pi^0, pi_beta = alpha Pi^0, pi_alpha = 0 -> second-class pair
p_t, p_al, p_be, al_s = sp.symbols("p_tau p_alpha p_beta alpha_s")
c_a = p_al
c_b = p_be - al_s * p_t
pb = sp.diff(c_a, al_s) * sp.diff(c_b, p_al) - sp.diff(c_a, p_al) * sp.diff(c_b, al_s)
CL["C10"] = {
    "graded_form": "n ~ d tau + alpha d beta; alpha, beta only through V; no new constant",
    "P1": "PASS (alpha = 0 sector is the adopted action)", "P2": "PASS",
    "P3": "n = 0 as the adopted action (X14 F5d: omega^2 -> K rho (M_theta - 1)); Clebsch modes omega = 0",
    "P4": f"FAIL (4: the pair (beta, alpha) adds one canonical pair; {{pi_alpha, pi_beta - alpha pi_tau}} = {pb}, second class)",
    "P5": "PASS (scalars; tensor principal part GR's)",
    "P6": "PASS in the vorticity-free sector (as the adopted action, G8b with its limits)",
    "FT": "FAIL (n = 0; vorticity is zero before the fold, and zero by symmetry in X14's planar and spherical folds)",
    "F": "SLICING WHILE IRROTATIONAL (V ^ dV = d tau ^ d alpha ^ d beta); where it fails, P lives on a twisting "
         "distribution and I1's ill-posedness applies (see F-I1)",
    "K": "NEVER BEFORE A FOLD: zero vorticity is Lie-transported by the conserved current Pi; the proof stops where Pi "
         "stops being a forward flow (a fold, or a zero of the sign-indefinite charge)",
    "N": "PASS (no constant in the graded form)",
    "SC": [], "summary": "FAILS (P4; FT)"}

# ---------------- F-I1: I1's tilted-slice roots (K4), for any twisting class
Asym, Bsym, Msym, wv, kap, Xs = sp.symbols("A B M w kappa X", real=True)
quadX = Asym * wv ** 4 * Xs ** 2 + (2 * Asym * kap ** 2 * wv ** 2 + Bsym * wv ** 2 - 1) * Xs + \
    Asym * kap ** 4 + Bsym * kap ** 2 + Msym ** 2
lhs_rel = sp.expand(Xs - (Asym * (kap ** 2 + wv ** 2 * Xs) ** 2 + Bsym * (kap ** 2 + wv ** 2 * Xs) + Msym ** 2))
disc = sp.discriminant(quadX, Xs)
disc_expected = (1 - Bsym * wv ** 2) ** 2 - 4 * Asym * kap ** 2 * wv ** 2 - 4 * Asym * wv ** 4 * Msym ** 2
fi1 = sp.simplify(lhs_rel + quadX) == 0 and sp.simplify(disc - disc_expected) == 0
kc2 = sp.solve(sp.Eq(disc_expected, 0), kap ** 2)
check("F-I1", fi1, f"X = gamma^2 omega^2 obeys X = A(kappa^2 + w^2 X)^2 + B(kappa^2 + w^2 X) + M^2; discriminant = "
      f"{sp.factor(disc_expected)}; complex iff kappa^2 > {kc2}",
      "I1 K4 reproduced: on any slice tilted by w != 0 against a frame whose stiffness symbol is p^4, Hadamard ill-posed",
      required=False)
RES["F_I1"] = {"discriminant": str(disc_expected), "kappa_c2": str(kc2)}

# ---------------- C11 comoving-label triplet
log(" C11 comoving-label triplet (solid / fluid)")
# K-gen: circulation rate along material loops is curl_q(F^T div_q P)
q1, q2, q3 = sp.symbols("q1 q2 q3", real=True)
Q3 = [q1, q2, q3]
psi = q1 ** 2 * q2 / 2 + q2 * q3 ** 2 / 3 + q1 * q3 ** 3 / 5
Fm = sp.Matrix(3, 3, lambda i, j: (1 if i == j else 0) + sp.diff(psi, Q3[i], Q3[j]))
Jd = Fm.det()
cof = Fm.adjugate().T                                         # cof(F) = J F^{-T}


def div_rows(M_):
    return sp.Matrix([sum(sp.diff(M_[i, j], Q3[j]) for j in range(3)) for i in range(3)])


def curlq(v):
    return sp.Matrix([sp.diff(v[2], q2) - sp.diff(v[1], q3), sp.diff(v[0], q3) - sp.diff(v[2], q1),
                      sp.diff(v[1], q1) - sp.diff(v[0], q2)])


piola = div_rows(cof)
pfun = sp.Function("p")
Jsym = sp.Symbol("J", positive=True)
P_fluid = -pfun(Jd) * cof
circ_fluid = curlq(Fm.T * div_rows(P_fluid))
fluid_zero = all(sp.simplify(sp.expand(e)) == 0 for e in circ_fluid) and all(sp.expand(e) == 0 for e in piola)
mu0 = sp.Symbol("mu_0", positive=True)
P_solid = mu0 * (Fm - cof / Jd)                               # neo-Hookean (shear) Piola stress
circ_solid = curlq(Fm.T * div_rows(mu0 * Fm))                 # the cof/J part is a fluid-type gradient (above)
pt_ = {q1: sp.Rational(1, 2), q2: sp.Rational(1, 3), q3: sp.Rational(1, 7)}
circ_val = [sp.nsimplify(sp.simplify(e.subs(pt_))) for e in circ_solid]
solid_nonzero = any(v != 0 for v in circ_val)
check("C11-K", fluid_zero and solid_nonzero,
      f"fluid P = -p(J) J F^-T: curl_q(F^T div P) = 0 exactly (Piola identity {[sp.expand(e) for e in piola]}); "
      f"neo-Hookean shear mu0 F on x = q + grad psi, psi = {psi}: curl_q(F^T div P) at q = (1/2,1/3,1/7) = {circ_val}",
      "C11: the fluid limit keeps Kelvin; a solid's shear generates circulation before any crossing", required=False)
# twist of n ~ J for a rigidly rotating label field (a frame with vorticity): non-zero
Om = sp.Symbol("Omega", positive=True)
phis = [xx * sp.cos(Om * tt) + yy * sp.sin(Om * tt), -xx * sp.sin(Om * tt) + yy * sp.cos(Om * tt), zz_]
Dphi = sp.Matrix(3, 4, lambda I_, m: sp.diff(phis[I_], X4[m]))
Jvec = []
for m in range(4):
    cols = [c for c in range(4) if c != m]
    Jvec.append((-1) ** m * Dphi[:, cols].det())
Jvec = [sp.simplify(e) for e in Jvec]
eta = sp.diag(-1, 1, 1, 1)
Jlow = [sp.simplify(sum(eta[a, b] * Jvec[b] for b in range(4))) for a in range(4)]
dJ = [[sp.diff(Jlow[b], X4[a]) - sp.diff(Jlow[a], X4[b]) for b in range(4)] for a in range(4)]
tw = sp.simplify(Jlow[0] * dJ[1][2] + Jlow[1] * dJ[2][0] + Jlow[2] * dJ[0][1])
check("C11-F", sp.simplify(tw.subs({tt: 0, xx: 0, yy: 0})) != 0, f"rotating labels: (J ^ dJ)_012 = {tw}",
      "C11: the label current twists when the medium rotates; no slicing there", required=False)
# elastic speeds and graviton mass for L = -rho0 b - mu_s S, S = 3 tr(B^2)/(tr B)^2 - 1
uf = sp.Function("u")(tt, zz_)
hT = sp.Function("hT")(tt, zz_)


def solid_L(phis_, gin):
    Bm = sp.Matrix(3, 3, lambda I_, J_: sum(gin[m, n_] * sp.diff(phis_[I_], X4[m]) * sp.diff(phis_[J_], X4[n_])
                                            for m in range(4) for n_ in range(4)))
    S_ = 3 * (Bm * Bm).trace() / Bm.trace() ** 2 - 1
    return Bm, S_


rho0s, mus = sp.symbols("rho_0 mu_s", positive=True)
etainv = sp.diag(-1, 1, 1, 1)
Bt, St = solid_L([xx - eps * uf, yy, zz_], etainv)
bt = sp.sqrt(Bt.det())
Lt = sp.expand(sp.series(-rho0s * bt - mus * St, eps, 0, 3).removeO().coeff(eps, 2))
cT2 = sp.simplify(-Lt.coeff(sp.diff(uf, zz_) ** 2) / Lt.coeff(sp.diff(uf, tt) ** 2))
Bl, Sl = solid_L([xx, yy, zz_ - eps * uf], etainv)
bl = sp.sqrt(Bl.det())
Ll = sp.expand(sp.series(-rho0s * bl - mus * Sl, eps, 0, 3).removeO().coeff(eps, 2))
cL2 = sp.simplify(-Ll.coeff(sp.diff(uf, zz_) ** 2) / Ll.coeff(sp.diff(uf, tt) ** 2))
gTT = sp.diag(-1, 1 + eps * hT, 1 - eps * hT, 1)
BT, ST = solid_L([xx, yy, zz_], gTT.inv())
s2 = sp.simplify(sp.series(ST, eps, 0, 3).removeO().coeff(eps, 2) / hT ** 2)
# GR TT: (1/(16 pi G)) (1/4) sum(hdot_ij^2) = (1/(32 pi G)) hdot^2 for h_+ -> m_g^2 = 32 pi G * mu_s * s2 / ... :
# L = (1/(32piG))(hdot^2 - h'^2) - mu_s s2 h^2  ->  m_g^2 = 32 pi G mu_s s2
mg2_expr = 32 * sp.pi * sp.Symbol("G") * mus * s2
cT_need = ngal_speed_needed() / math.sqrt(float(cL2 / cT2))       # c_L >= w_max
cT_web = FOREST_CS / math.sqrt(float(cL2 / cT2))                   # c_L <= 13 km/s
rho_mean0 = RHO_WEB / 27.0                                         # z = 0 mean cold density on the same line
mus_today = 0.75 * rho_mean0 * cT_need ** 2 * C_SI ** 0            # mu_s = 3/4 rho c_T^2 (Pa)
mg2 = 32 * math.pi * G * mus_today * float(s2) / C_SI ** 2       # s^-2 (mu_s in Pa)
mg_eV = math.sqrt(mg2) * 6.582119569e-16
dev_100Hz = mg2 / (2 * (2 * math.pi * 100) ** 2)
check("C11-speeds", sp.simplify(cL2 / cT2 - sp.Rational(4, 3)) == 0,
      f"c_T^2 = {cT2}, c_L^2 = {cL2} (c_L^2 = 4/3 c_T^2 on a dust bulk); TT shear term s2 = {s2}",
      "C11: shear acts as a longitudinal pressure in planar compression (n = 2)", required=False)
c11_window = cT_need <= cT_web
CL["C11"] = {
    "graded_form": "labels phi^I, n ~ eps d phi d phi d phi, dust bulk + constant shear speed c_T; law sector on n's planes",
    "P1": "PASS-WITH-BOUND (static shear stress of a strained medium, -> 0 as c_T -> 0)", "P2": "PASS-WITH-BOUND",
    "P3": f"n = 2, coefficient c_L^2 = 4/3 c_T^2 > 0 (a pressure on the label density, both signs of the law charge)",
    "P4": "FAIL (5: three label scalars, one longitudinal and two transverse, + 2 tensor; fluid limit: transverse at omega = 0)",
    "P5": f"FAIL as frozen (shear gives the graviton a mass, m_g^2 = 32 pi G mu_s s2/c^2, s2 = {s2}; the group speed -> 0 "
          f"as k -> 0); size at the N-gal edge and today's mean density: m_g = {mg_eV:.2e} eV, |c_T/c - 1| at 100 Hz = {dev_100Hz:.1e}",
    "P6": "PASS (c_L^2, c_T^2 > 0; label density positive; the P9 dust charge is >= 0)",
    "FT": "COND (n = 2), window empty (N)",
    "F": "SLICING WHILE IRROTATIONAL; NO SLICING once the medium carries vorticity (C11-F), then I1 applies (F-I1): "
         "ILL-POSED WHERE n TWISTS",
    "K": "GENERATED BEFORE A FOLD by shear (C11-K counterexample at second order); fluid limit NEVER (Kelvin); zero in "
         "X14's planar and spherical folds by symmetry",
    "N": f"FAIL: one constant c_T (speed; mu_s = 3/4 rho c_T^2). N-gal needs c_T >= {cT_need / 1e3:.2f} km/s, N-web allows "
         f"c_T <= {cT_web / 1e3:.2f} km/s: window empty. A density-dependent modulus c^2 ~ rho^(gamma-1) opens only for "
         f"gamma >= {gamma_min['canonical']:.2f} / {gamma_min['alt']:.2f}",
    "SC": ["c_T (or mu_s)", "the modulus' density dependence"],
    "summary": "FAILS (P4; P5 as frozen; F; N)"}

# ---------------- C7' Maxwell unit vector
log(" C7' Maxwell unit vector")
uu = [sp.Function(f"u{a}")(*X4) for a in range(4)]
Fd = [[sp.diff(uu[b], X4[a]) - sp.diff(uu[a], X4[b]) for b in range(4)] for a in range(4)]
FF = sum(Fd[a][b] * Fd[c][d] * eta[a, c] * eta[b, d] for a in range(4) for b in range(4) for c in range(4) for d in range(4))
DD = sum(sp.diff(uu[b], X4[a]) * sp.diff(uu[d], X4[c]) * eta[a, c] * eta[b, d] for a in range(4) for b in range(4)
         for c in range(4) for d in range(4))
DDT = sum(sp.diff(uu[b], X4[a]) * sp.diff(uu[d], X4[c]) * eta[a, d] * eta[b, c] for a in range(4) for b in range(4)
          for c in range(4) for d in range(4))
ff_ok = sp.simplify(sp.expand(FF - 2 * (DD - DDT))) == 0
F_dt = [[sp.diff([-1, 0, 0, 0][b], X4[a]) - sp.diff([-1, 0, 0, 0][a], X4[b]) for b in range(4)] for a in range(4)]
check("C7'-map", ff_ok and all(e == 0 for r_ in F_dt for e in r_),
      "F_ab F^ab = 2(D_a u_b D^a u^b - D_a u_b D^b u^a) (flat, residual 0) -> c1 = -c3, c2 = c4 = 0, c13 = 0; "
      "F = du is metric-free and vanishes for u = -dt, so no TT term: c_T = c exactly",
      "C7' is X14's C7 class (Einstein-aether) at c13 = 0, c123 = 0", required=False)
# K-gen at linear order: L = -(c/4) F^2 + P^i d_t du_i (Minkowski, u = (1, du_i))
cw = sp.Symbol("c_omega", positive=True)
du = [0] + [sp.Function(f"du{i}")(tt, xx, yy) for i in (1, 2, 3)]
Pf = [0] + [sp.Function(f"P{i}")(tt, xx, yy) for i in (1, 2, 3)]
X3_ = [tt, xx, yy]


def dd(f, a):
    return sp.diff(f, [tt, xx, yy, zz_][a]) if a < 3 else 0


Fl = [[dd(du[b], a) - dd(du[a], b) for b in range(4)] for a in range(4)]
FFl = sum(Fl[a][b] ** 2 * eta[a, a] * eta[b, b] for a in range(4) for b in range(4))
Ll7 = -cw / 4 * FFl + sum(Pf[i] * sp.diff(du[i], tt) for i in (1, 2, 3))
el7 = euler_equations(Ll7, du[1:4], X3_)
E1, E2 = el7[0].lhs, el7[1].lhs
curl_src = sp.simplify(sp.diff(E2, xx) - sp.diff(E1, yy))
curl_free = sp.simplify(curl_src.subs({du[1]: 0, du[2]: 0, du[3]: 0}).doit())
src_expected = -sp.diff(sp.diff(Pf[2], xx) - sp.diff(Pf[1], yy), tt)
c7k_lin = sp.simplify(curl_free - src_expected) == 0 or sp.simplify(curl_free + src_expected) == 0
# the law's P = f(|grad phi|) grad phi has a curl off symmetry (two unequal point masses)
px, py, pz = sp.symbols("px py pz", real=True)
phi2 = -1 / sp.sqrt((px - 1) ** 2 + py ** 2 + pz ** 2) - sp.Rational(1, 2) / sp.sqrt((px + 1) ** 2 + py ** 2 + pz ** 2)
gphi = [sp.diff(phi2, v) for v in (px, py, pz)]
gmag = sp.sqrt(sum(e ** 2 for e in gphi))
Plaw = [gmag * e for e in gphi]                               # deep-law response P ~ sqrt(g) g up to constants
curlP_z = sp.diff(Plaw[1], px) - sp.diff(Plaw[0], py)
cPz = float(curlP_z.subs({px: 0.3, py: 0.7, pz: 0.0}))
check("C7'-K", c7k_lin and abs(cPz) > 1e-6,
      f"linear Minkowski: curl of the du equation's source = +-d_t curl P (residual 0); law response curl at (0.3, 0.7, 0) "
      f"for two unequal masses = {cPz:.4f} (non-zero)",
      "C7': a moving non-symmetric source drives u's vorticity through the law's own polarisation, before any fold",
      required=False)
CL["C7'"] = {
    "graded_form": "u dynamical, u.u = -1, -(c_omega/4) F^2, F = du, replacing -d tau/Q in the law sector",
    "same_class_as_C7": "yes: Einstein-aether with c1 = -c3 (c13 = 0), c2 = c4 = 0 (c123 = 0, c14 = c1)",
    "differs_from_C7": "P5: c_T = c exactly (c13 = 0), not a bound; spin-0 aether speed c_0^2 = c123(2 - c14)/"
                       "(c14(1 - c13)(2 + c13 + 3 c2)) = 0 and spin-1 c_1^2 = 1 (literature formulas from memory, UNVERIFIED HERE); "
                       "no Q, so the K(Q) dust term has no argument: the cold component is the multiplier current lambda u "
                       "(conserved because d_m d_n F^{mn} = 0), a Gauss-law density of the frame's acceleration",
    "P1": "PASS-WITH-BOUND (static u = Killing normal: F = -dN ^ dt != 0; Gauss term renormalises the static coupling ~ c14)",
    "P2": "PASS-WITH-BOUND",
    "P3": "- (as X14 C7)",
    "P4": "FAIL (5: 2 tensor + 2 vector + 1 scalar, as X14 C7; the scalar is degenerate at c123 = 0)",
    "P5": "PASS (F metric-free, zero on u = -dt)",
    "P6": "FAIL: degenerate spin-0 (c123 = 0, zero kinetic coefficient) and the law's stiffness on a twisting frame "
          "(F); X14 C7's v4 negative-energy band not re-derived for this form",
    "FT": "FAIL for the claimed mechanism: the spin-up needs vorticity, which is zero by symmetry in X14's planar and "
          "spherical folds (K-sym); there the frame is khronometric with an extra c14 a^2 term. Not computed: whether the "
          "Gauss self-interaction of the multiplier current lambda u stops a symmetric fold (that would be a different "
          "mechanism, a self-charged dust, and is not the pasted claim)",
    "F": "SLICING WHILE IRROTATIONAL; K shows the twist is driven off symmetry, so ILL-POSED WHERE n TWISTS (I1 K1, K4 "
         "carry over: the stiffness symbol is p^4 on u's planes for any unit u)",
    "K": "GENERATED BEFORE A FOLD at linear order by d_t curl P of the law's own polarisation (moving, non-symmetric "
         "sources); zero in static and in planar or spherical configurations",
    "N": "one constant c_omega (dimensionless after the 1/(16 pi G) normalisation; sets G renormalisation c14/2); no "
         "window computed: P4 and FT fail first",
    "SC": ["c_omega"], "summary": "FAILS (P4; P6; FT; F)"}

# ---------------- C5' Mexican-hat complex clock
log(" C5' Mexican-hat complex clock")
tq, xq = sp.symbols("t x", real=True)
mu_, Kc, lamP, rh0, Qb, ss, mph = sp.symbols("mu K lambda_Phi rho_0 Qbar s m", positive=True)
e_ = sp.Symbol("e")
fa = sp.Function("a")(tq, xq)
fb = sp.Function("b")(tq, xq)
tau_ = Qb * tq + e_ * fa
rho_ = ss * rh0 + e_ * fb
Yr = sp.diff(rho_, tq) ** 2 - sp.diff(rho_, xq) ** 2
Q2_ = sp.diff(tau_, tq) ** 2 - sp.diff(tau_, xq) ** 2
Qt = (Yr / mph ** 2 + rho_ ** 2 * Q2_) / rh0 ** 2             # the phase normalisation m (Phi = rho e^{i m tau})
L5 = mu_ ** 2 / (2 * Kc) * (Qt - 1) ** 2 - lamP / 4 * (rho_ ** 2 - rh0 ** 2) ** 2
L5_1 = sp.diff(L5, e_).subs(e_, 0)
bg = sp.simplify(sp.diff(L5_1, fb))
lam_bg = sp.solve(bg, lamP)[0]
L5_2 = sp.expand(sp.diff(L5, e_, 2).subs(e_, 0) / 2)
sy = sp.symbols("T0 Tt Tx R0 Rt Rx")
L5s = L5_2.subs({sp.diff(fa, tq): sy[1], sp.diff(fa, xq): sy[2], sp.diff(fb, tq): sy[4], sp.diff(fb, xq): sy[5]}).subs(
    {fa: sy[0], fb: sy[3]})
wq, kq = sp.symbols("omega k", positive=True)
ph = [1, -sp.I * wq, sp.I * kq]
Hm5 = sp.zeros(2, 2)
for i in range(2):
    for j in range(2):
        Hm5[i, j] = sp.simplify(sum(sp.diff(L5s, sy[3 * i + p_], sy[3 * j + q_]) / 2 * sp.conjugate(ph[p_]) * ph[q_]
                                    for p_ in range(3) for q_ in range(3)))
epsQ = sp.Symbol("varepsilon", positive=True)                  # dust charge: Qt0 - 1 = s^2 Qbar^2 - 1
Wq = sp.Symbol("W")
det5 = sp.numer(sp.together(sp.simplify(Hm5.det().subs(lamP, lam_bg))))
det5 = sp.expand(det5.subs(wq, sp.sqrt(Wq)).subs(Qb, sp.sqrt(1 + epsQ) / ss))
P5poly = sp.Poly(det5, Wq)
coefs = [sp.factor(c_) for c_ in P5poly.all_coeffs()]
overall_eps = all(sp.simplify(c_.subs(epsQ, 0)) == 0 for c_ in coefs)
lam_eps = sp.factor(lam_bg.subs(Qb, sp.sqrt(1 + epsQ) / ss))
# low branch and its bound W/k^2 <= varepsilon (numerical sweep over the constants, s > 1 so lambda > 0)
Wroots = sp.solve(P5poly.as_expr(), Wq)
sup_ratio = 0.0
neg_low = 0
for sv in (1.0001, 1.01, 1.3, 3.0):
    for ev in (1e-6, 1e-3, 0.1):
        for kv in (1e-3, 0.3, 3.0, 30.0, 3e3):
            vals = [complex(r_.subs({ss: sv, epsQ: ev, kq: kv, mph: 1, mu_: 1, Kc: 1, rh0: 1})) for r_ in Wroots]
            low = min(vals, key=lambda z_: abs(z_))
            sup_ratio = max(sup_ratio, low.real / (kv ** 2 * ev))
            neg_low += low.real < 0
sig = sp.Symbol("sigma", positive=True)
# low-k speed of the light branch: -c/b with c's k^2 coefficient and b at k = 0 (exact)
cs2_low = sp.factor(sp.simplify(-sp.expand(coefs[2]).coeff(kq, 2) / sp.expand(coefs[1]).subs(kq, 0)))
lowk = f"low-k omega^2/k^2 = {cs2_low} (negative, a gradient instability, where lambda_Phi is below its threshold)"
check("C5'-P3", overall_eps and sup_ratio <= 1.0 + 1e-9,
      f"det coefficients all vanish at zero dust charge: {overall_eps}; lambda_Phi = {lam_eps}; sup over the sweep of "
      f"(low-branch omega^2)/(k^2 varepsilon) = {sup_ratio:.4f} (<= 1); negative low roots in sweep: {neg_low}",
      "C5': the amplitude's healing and dispersion scale with the dust charge; every speed <= c sqrt(varepsilon)",
      required=False)
eps_fold = {f: [2 * KSI * r["rho_ph"] / MUK_P9 ** 2 for r in NUM[f]] for f in FOOT}
c5p_speed = {f: [C_SI * math.sqrt(e) for e in eps_fold[f]] for f in FOOT}
CL["C5'"] = {
    "graded_form": "Phi = rho e^{i m tau}, Qt = |dPhi|^2/(m^2 rho_0^2) in mu_K^2 (Qt - 1)^2/(2K), Mexican hat; no canonical term",
    "hidden_constant": "m: the pasted e^{i tau} with Q -> |grad Phi|^2/rho_0^2 is dimensionally consistent only with a phase "
                       "normalisation m (1/length), as in the wave_clock lane",
    "background": f"lambda_Phi fixed by the amplitude equation: {lam_eps} (s = rhobar/rho_0 > 1 for lambda_Phi > 0)",
    "low_k": str(lowk),
    "P1": "PASS-WITH-BOUND after mu_K -> mu_K/2 (at rho = rho_0, Qt = Q^2, so (Qt - 1)^2 ~ 4 (Q - 1)^2); amplitude "
          "gradients enter the static equations through the (Qt - 1)-weighted term",
    "P2": "PASS-WITH-BOUND",
    "P3": "n = 2 with coefficient ~ varepsilon/2 (the dust's own speed); a k^4 band only for m^2 << k^2 << m^2/sigma; every "
          "coefficient vanishes with the dust charge",
    "P4": "FAIL (4: the amplitude, as X14 C5)",
    "P5": "PASS (minimally coupled scalars)",
    "P6": "FAIL: the whole quadratic form is proportional to the dust charge (degenerate at zero charge, ghost below it); "
          "amplitude gradient coefficient ~ (Qt - 1): no healing length at zero charge",
    "FT": "FAIL (the coefficient of every restoring term vanishes at zero dust charge, so X14's zero-charge fold F2 is untouched; "
          "at non-zero charge the speeds are <= c sqrt(varepsilon))",
    "F": "SLICING where rho > 0 and d tau is timelike (n = -d tau/Q exactly); none at amplitude zeros (phase vortices) or "
         "current reversals (wave_clock)",
    "K": "NEVER while rho > 0 (n is a gradient); vorticity only at amplitude zeros, which the record's examples build "
         "from several superposed waves (wave_clock RESULT.md:51-53), the field analogue of crossing streams",
    "N": "FAIL: constants m (1/length), lambda_Phi rho_0^4/mu_K^2 (dimensionless), rho_0 (normalisation); at P9 every speed "
         f"<= c sqrt(varepsilon), varepsilon = 2 K rho/mu_K^2 = {min(min(v) for v in eps_fold.values()):.1e}-"
         f"{max(max(v) for v in eps_fold.values()):.1e} at the fold locations: c_eff <= "
         f"{max(max(v) for v in c5p_speed.values()):.2e} m/s against 74.8 km/s, for every value of the constants",
    "SC": ["m", "lambda_Phi rho_0^4 / mu_K^2", "rho_0"], "summary": "FAILS (P4; P6; FT; N)"}

# ---------------- C1 at P9, C1-free, C1-L
log(" C1 at P9 / C1-free / C1-L")
win_p9 = {f: BMIN[f] <= BMAX["mu_P9"] for f in FOOT}
mu_edge = {f: math.sqrt((2 * H0_SI ** 2 / BMIN[f] + 3 * H0_SI ** 2) / C_SI ** 2) * MPC for f in FOOT}
check("M2", all(BMIN[f] <= BMAX["mu_0.1"] for f in FOOT) and not any(win_p9.values()),
      f"window at 0.1 per Mpc non-empty, at P9 empty: beta_max(P9) = {BMAX['mu_P9']:.3e} vs beta_min {BMIN}; "
      f"window edge mu_K = {mu_edge} per Mpc", "MUTATE M2: C1 at 0.1 differs from C1 at P9 (the window shrinks to empty as mu_K grows)")
# DOF / dispersion at zero charge (C1-free (i)): r0 = 0
w2c1_0 = to_Mth(disp(0, cont_extra=Bc * k ** 2 / K))
w2_mink = sp.factor(sp.simplify(w2c1_0.subs(r0, 0)))
w2_mink_M1 = sp.factor(sp.simplify(w2_mink.subs(Mth, 1)))
_, deg1, nr1 = disp(0, cont_extra=Bc * k ** 2 / K, roots=True)
lim_mink = sp.limit(w2_mink_M1, k, sp.oo)
check("C1-DOF", nr1 + 2 == 3 and sp.simplify(w2_mink_M1 + Bc * k ** 2 * muK ** 2 / (k ** 2 + muK ** 2)) == 0,
      f"one omega^2 root (+2 tensor = 3); zero charge: omega^2 = {w2_mink}; at M_theta = 1: {w2_mink_M1} -> {lim_mink}",
      "C1: no extra DOF; the khronon's omega = 0 Jordan pair becomes a band omega^2 = -B k^2 mu_K^2/(k^2 + mu_K^2) < 0 "
      "(no k^4 branch)", required=False)
# C1-L: beta per reading
beta_L = {}
for foot, a0v in FOOT.items():
    rde = a0v ** 2 / (KAPPA ** 2 * C_SI ** 2 * G)
    out = {}
    for lab, Lpc in (("L*=25pc", L_RUN_PC), (f"floor {L_FLOOR_PC[foot]}pc", L_FLOOR_PC[foot])):
        Lm = Lpc * PC
        out[lab] = {"(a-i) D = 1/(K L*)^2": 2.0, "(a-ii) D = rho_DE/K": 2 * KSI * rde * Lm ** 2,
                    "(b) quadratic branch, c = a0/(K c^2)": (Lm * a0v / C_SI ** 2) ** 2,
                    "(b) quadratic branch, c = rho_DE L*": (KSI * rde * Lm ** 2) ** 2}
    beta_L[foot] = {"rho_DE": rde, "beta": out}


def c_A_mach(beta, foot):
    B = beta * C_SI ** 2 / (2 + 3 * beta)
    return min(w_ * 1e3 / math.sqrt(B * r["x"]) for r in NUM[foot] for w_ in W_KMS)


c1L_rows = {}
for foot in FOOT:
    c1L_rows[foot] = {}
    for lab, b in beta_L[foot]["beta"]["L*=25pc"].items():
        c1L_rows[foot][lab] = {"beta": b, "subsonic_all_folds": b >= BMIN[foot], "IR_band_ok_P9": b <= BMAX["mu_P9"],
                               "min_Mach_at_folds": c_A_mach(b, foot)}
# reading (b): static-branch contribution of -gamma F(Pi(z) + c theta), theta = -sigma_zz at first order
zs = sp.Symbol("z", real=True)
sg = sp.Function("sigma")(tt, zs)
Pif = sp.Function("Pi")(zs)
Ff_ = sp.Function("F")
cc = sp.Symbol("c", positive=True)
elb = euler_equations(-gL * Ff_(Pif - cc * sp.diff(sg, zs, 2)), [sg], [tt, zs])[0].lhs
elb0 = sp.simplify(elb.subs(sg, 0).doit())
ela = euler_equations(-sp.Symbol("alpha") * sp.diff(sg, zs, 2) ** 2, [sg], [tt, zs])[0].lhs
ela0 = sp.simplify(ela.subs(sg, -sp.Symbol("C_s") * tt).doit())
check("C1-L-P1", ela0 == 0 and elb0 != 0,
      f"(a) alpha theta^2 on the static branch: {ela0}; (b) gamma_L F(Pi + c theta) at sigma = 0: {elb0}",
      "C1-L: reading (a) leaves the static screen; reading (b) sources the clock wherever F'(Pi) curves (inside the screen)",
      required=False)
CL["C1_at_P9"] = {
    "graded_form": "X14 C1 at mu_K = 1e9 per Mpc", "P1": "PASS", "P2": "PASS",
    "P3": "n = 2, B(M_theta - 1) > 0 (X14)", "P4": "PASS (3)", "P5": "PASS",
    "P6": f"FAIL at P6(c): beta_max(P9) = {BMAX['mu_P9']:.3e} < beta_min (rate <= H0 needs beta below it)",
    "FT": "COND; window EMPTY at P9 (beta_min > beta_max)",
    "F": "SLICING (n is a gradient)", "K": "NEVER (scalar gradient)",
    "N": f"FAIL: beta; window [{BMIN['canonical']:.2e} / {BMIN['alt']:.2e}, {BMAX['mu_P9']:.2e}] empty; it exists only for "
         f"mu_K <= {mu_edge['canonical']:.4f} / {mu_edge['alt']:.4f} per Mpc",
    "SC": ["beta"], "summary": "FAILS (P6(c); FT window; N)"}
CL["C1_free"] = dict(CL["C1_at_P9"], **{
    "claim_i_no_extra_DOF": f"HOLDS: 3 (one omega^2 root + 2), DOF1's count; the Minkowski omega = 0 Jordan pair becomes "
                            f"omega^2 = {w2_mink_M1} (a bounded-rate unstable band, rate -> sqrt(B) mu_K; no k^4 branch); "
                            f"with the law's field on, omega^2 = {w2_mink}",
    "claim_ii_smooth_core": "NOT DECIDED: X14's FT for this class is linear and subsonic (COND); no nonlinear planar or "
                            "spherical solver of L1 + the C1 term exists on the record and none was built here"})
CL["C1_L"] = {
    "graded_form": "reading (a) alpha theta^2, alpha = gamma_L x D; reading (b) gamma_L F(Pi + c theta)",
    "beta_by_reading": c1L_rows,
    "P1": "(a) PASS; (b) FAIL: the clock is sourced by -gamma_L c d_z^2 F'(Pi) inside the screen (C1-L-P1)",
    "P2": "(a) PASS; (b) FAIL with P1: Cassini, planets and the 21.7 / 22.9 pc floor NOT CHECKED",
    "P3": "(a) as C1; (b) beta_eff = (c K L*)^2 f''(Pi/b): zero at P = 0 (f ~ q^6 near 0), so no IR band and no C1 term on FRW",
    "P4": "PASS (3)", "P5": "PASS",
    "P6": "(a-i) beta = 2 and (a-ii) fail P6(c) at P9; (b) quadratic-branch values below beta_max(P9) only for the rho_DE^2 reading",
    "FT": "COND, window EMPTY at P9 for every reading; at the natural readings beta << beta_min (Mach >> 1): the fold is "
          "neither halted nor measurably delayed; beta = 2 (a-i) is subsonic everywhere but fails P6(c) by 25 orders",
    "F": "SLICING", "K": "NEVER (scalar gradient)",
    "N": "FAIL: alpha needs a dimensional partner D for gamma_L (a choice: 1/(K L*)^2, rho_DE/K, a0/(K c^2), rho_DE L*), "
         "with an O(1) number; with D = 1/(K L*)^2, L* drops out (beta = 2); window at P9 empty for every beta",
    "SC": ["the partner D and its number"], "summary": "FAILS (P1 for (b); P6(c) or FT window for (a); N)"}
RES["C1_L_beta"] = beta_L

# ---------------- twin T1: planted isothermal pressure c_s = 100 km/s
cs_t = sp.Symbol("c_s", positive=True)
w2t = to_Mth(disp(0, bern_extra=cs_t ** 2 / r0))
ett = exponent_table(w2t.subs(muK, 0))
cs_val = 100e3
t1_gal = all(cs_val >= ngal_speed_needed() for _ in NUM["canonical"])
t1_web = cs_val <= FOREST_CS
jeans_kpc = cs_val * math.sqrt(math.pi / (G * min(r["rho_ph"] for r in NUM["canonical"]))) / KPC
check("T1", all(ett[l]["n"] == 2 and ett[l]["coef_positive"] for l in ett) and t1_gal and not t1_web,
      f"exponents {ett}; c_s 100 km/s >= 74.8 at all folds (halts: FT COND met on the galaxy side); N-web: 100 > 13 km/s "
      f"-> N FAIL; Jeans length at the 156 kpc phantom {jeans_kpc:.0f} kpc", "twin: halts the fold in FT and fails N")

# C3 at P9 (information)
c3p9 = {f: {"q_K_P9_min": min((1 + r["x"]) * MUK_P9 * r["r_kpc"] * KPC for r in NUM[f]),
            "c_s_max_m_s": max(C_SI * math.sqrt(KSI * r["rho_ph"]) / (MUK_P9) for r in NUM[f])} for f in FOOT}
RES["C3_at_P9_information"] = c3p9
log(f"  C3 at P9 (information): {c3p9}")

# ================================================================== wrap up
RES["classes"] = clean(CL)
log("")
log("SUMMARY")
for c_, d_ in CL.items():
    log(f"  {c_}: {d_['summary']}")
req = [c_["id"] for c_ in CHECKS if c_["required"] and not c_["pass"]]
RES["required_failures"] = req
RES["n_checks"] = len(CHECKS)
RES["n_pass"] = sum(c_["pass"] for c_ in CHECKS)
RES["runtime_s"] = time.time() - T0
r_ = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
RES["peak_rss_gb"] = r_ / 1e9 if sys.platform == "darwin" else r_ * 1024 / 1e9
log(f"checks {RES['n_pass']}/{RES['n_checks']} pass; required failures {req}; {RES['runtime_s']:.0f} s; "
    f"peak RSS {RES['peak_rss_gb']:.3f} GB")
with open(JS, "w") as fh:
    json.dump(clean(RES), fh, indent=1)
with open(OUT, "w") as fh:
    fh.write("\n".join(_lines) + "\n")
sys.exit(0 if not req else 1)
