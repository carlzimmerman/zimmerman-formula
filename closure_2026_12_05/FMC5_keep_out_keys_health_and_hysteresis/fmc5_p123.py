#!/usr/bin/env python3
"""FMC5 Parts 1-3 (FROZEN_CRITERIA.md, commit 1a0ba968cd). POST HOC, information only.
Part 1: FMC1's |A| key against AKD1 / AEK1's R and W lines (sympy from the action; FMC2's kappa_U as second route).
Part 2: the polarization key -rho_s U(K|P|): P equation, mu_eff, convexity, quadratic forms, force, back-reaction.
Part 3: worst-case web growth against AEK1's web line L_web = 0.03677.
  caffeinate -i nice -n 17 python3 -I -B fmc5_p123.py   -> fmc5_p123.json / fmc5_p123.out
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing. No download."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = os.environ.get("FMC5_MUTATE", "")
T0 = time.time(); OUT = []
def P(s=""): OUT.append(s); print(s, flush=True)
RES = dict(lane="FMC5", part="1-3", criteria="1a0ba968cd", mutate=MUT, P1={}, P2={}, P3={}, checks={})
tag = ("_MUTATE_" + MUT) if MUT else ""
def finish():
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, f"fmc5_p123{tag}.json"), "w"), indent=1,
              default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
    open(os.path.join(HERE, f"fmc5_p123{tag}.out"), "w").write("\n".join(OUT) + "\n")

# ---------------- constants (FMC1's)
G = 6.6743e-11; MS = 1.98847e30; MPC = 3.0857e22; KPC = MPC / 1e3; C = 2.99792458e8
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FOOTS = ("canonical", "alt"); X = 5.41
H0 = 67.4e3 / MPC; OM = 1 - 0.6847; OS = OM * X / (1 + X); OB = OM / (1 + X); OL = 0.6847
h = 0.674; OR = 4.15e-5 * 1.6913 / h ** 2
KK = 4 * math.pi * G; rho_c = 3 * H0 ** 2 / (8 * math.pi * G)
def vstar(a0): return a0 / (10 * (1 + X) * H0)
def rho_s_mean(z): return OS * rho_c * (1 + z) ** 3
MU_K = 0.1 / MPC
ZS = (3400, 1100, 10, 3, 0)

# ======================================================================== Part 1 (sympy)
P("FMC5 Parts 1-3. POST HOC, information only. Adopts nothing.")
P("\n=== Part 1: FMC1's |A| key, derived from the action (sympy)")
t, x, eps = sp.symbols("t x epsilon", real=True)
Kc, mu, rho, vb, ab, a0s = sp.symbols("K mu_K rho_s v_b a_b a_0", positive=True)
A_, p_, y_ = sp.symbols("A p y", positive=True)
al = sp.Function("alpha")(x)
# (1) unitary gauge tau = t, lapse N = 1 + eps alpha(x), flat leaves: Q = 1/N, A_x = d_x ln N (from n_mu = -N d_mu t)
N = 1 + eps * al
# the khronon's unit normal and its acceleration computed from the metric g = diag(-N^2, 1) in (t, x)
gmn = sp.diag(-N ** 2, 1); ginv = gmn.inv(); coords = (t, x)
tau = t; dtau = [sp.diff(tau, c) for c in coords]
Q = sp.sqrt(-sum(ginv[i, j] * dtau[i] * dtau[j] for i in range(2) for j in range(2)))
n_lo = [-d / Q for d in dtau]; n_up = [sum(ginv[i, j] * n_lo[j] for j in range(2)) for i in range(2)]
Gam = [[[sum(ginv[l, m] * (sp.diff(gmn[m, i], coords[j]) + sp.diff(gmn[m, j], coords[i]) - sp.diff(gmn[i, j], coords[m])) / 2
             for m in range(2)) for j in range(2)] for i in range(2)] for l in range(2)]
def cov(i, j): return sp.diff(n_lo[j], coords[i]) - sum(Gam[l][i][j] * n_lo[l] for l in range(2))
A_lo = [sp.simplify(sum(n_up[i] * cov(i, j) for i in range(2))) for j in range(2)]
okQ = sp.simplify(Q ** 2 - 1 / N ** 2) == 0; okA = sp.simplify(A_lo[1] - sp.diff(sp.log(N), x)) == 0 and sp.simplify(A_lo[0]) == 0
P(f"KA-metric: Q = 1/N {okQ}; A = (0, d_x ln N) {okA}")
Ax = sp.diff(sp.log(N), x); Y = Ax ** 2
sqrtg = N
# dust term mu^2 (Q-1)^2/(2K) x sqrt(-g)
Ldust = sp.series(sqrtg * mu ** 2 * (Q - 1) ** 2 / (2 * Kc), eps, 0, 3).removeO()
# law: J(A) = stationary value of P A - W(K P); W(p) = (a0^2/K)[-p/a0 - ln(1 - p/a0)]
Wp = a0s ** 2 / Kc * (-p_ / a0s - sp.log(1 - p_ / a0s))
pstar = sp.solve(sp.Eq(sp.diff(p_ / Kc * A_ - Wp, p_), 0), p_)[0]
J = sp.simplify((pstar / Kc * A_ - Wp).subs(p_, pstar))
Jser = sp.series(J, A_, 0, 4).removeO()
P(f"  law sector eliminated: p* = {pstar}, J(A) = {sp.simplify(Jser)} + O(A^4)")
coefJ = sp.simplify(Jser.coeff(A_, 2))
# |A| key: -sqrt(-g) rho_s U(|A|), U = (v_b^2/2) S(|A|/a_b)
shapes = {"S2": y_ ** 2 / (1 + y_ ** 2), "S4": y_ ** 4 / (1 + y_ ** 4)}
if MUT == "SIGN": shapes = {k: -v for k, v in shapes.items()}                      # twin: the key's sign reversed
key_coef = {}
for nm, S in shapes.items():
    U = vb ** 2 / 2 * S.subs(y_, A_ / ab)
    key_coef[nm] = sp.simplify(sp.series(-U * rho, A_, 0, 3).removeO().coeff(A_, 2))
Rsym = sp.simplify(-key_coef["S2"] / coefJ)
P(f"  quadratic coefficients of |A|^2: law +{coefJ}, key S2 {key_coef['S2']}, key S4 {key_coef['S4']}")
P(f"  AKD1 weight R = -(key)/(law) = {Rsym}  (S4: {sp.simplify(-key_coef['S4'] / coefJ)})")
Lclock = sp.expand(Ldust + (coefJ + key_coef["S2"]) * sp.series(Y, eps, 0, 3).removeO())
c_alpha = sp.simplify(Lclock.coeff(eps, 2).coeff(al, 2)); c_grad = sp.simplify(Lclock.coeff(eps, 2).coeff(sp.diff(al, x), 2))
P(f"  clock's quadratic Lagrangian (unitary gauge): {c_alpha} alpha^2 + {c_grad} |grad alpha|^2")
# (2) decoupling limit: tau = t + eps pi on Minkowski; Q - 1 and A to first order; inertia I(k)
pi = sp.Function("pi")(t, x)
tau2 = t + eps * pi; g0 = sp.diag(-1, 1)
Q2 = sp.sqrt((1 + eps * sp.diff(pi, t)) ** 2 - eps ** 2 * sp.diff(pi, x) ** 2)
nl = [-sp.diff(tau2, t) / Q2, -sp.diff(tau2, x) / Q2]; nu = [-nl[0], nl[1]]
Ax2 = sum(nu[i] * sp.diff(nl[1], coords[i]) for i in range(2))
Ax2_1 = sp.simplify(sp.series(Ax2, eps, 0, 2).removeO().coeff(eps, 1))
dQ1 = sp.simplify(sp.series(Q2 - 1, eps, 0, 2).removeO().coeff(eps, 1))
P(f"  decoupling: delta Q = {dQ1}, A_x = {Ax2_1}  (AKD1 / FMC2: A = -grad delta Q)")
okDec = sp.simplify(Ax2_1 + sp.diff(dQ1, x)) == 0
kk, Rr = sp.symbols("k R", positive=True)
I_k = mu ** 2 / (2 * Kc) + (1 - Rr) * kk ** 2 / (2 * Kc)
k0 = sp.solve(sp.Eq(I_k, 0), kk)
P(f"  inertia I(k) = {I_k}; zero at k_0 = {k0} (exists only for R > 1; I < 0 above it)")
# FMC2 second route: bracket mu^2 + (1 - kappa_U) k^2 and kappa_U(0) = 150 Omega_c/(1+X)^2
kap150 = 150 * OS / (1 + X) ** 2
R0 = {f: KK * rho_s_mean(0) * vstar(A0[f]) ** 2 / (A0[f] / 100) ** 2 for f in FOOTS}
okFMC2 = all(abs(R0[f] / kap150 - 1) <= 1e-12 for f in FOOTS) and sp.simplify(2 * Kc * (c_alpha * 0 + I_k) - (mu ** 2 + (1 - Rr) * kk ** 2)) == 0
c_grad_R = sp.simplify(c_grad.subs(rho, Rr * ab ** 2 / (Kc * vb ** 2)))
okFMC2 = okFMC2 and sp.simplify(c_grad_R - (1 - Rr) / (2 * Kc)) == 0
P(f"KA1 (FMC2 second route): R(0) at a0/100 = {R0['canonical']:.13g} / {R0['alt']:.13g}; FMC2 150 Omega_c/(1+X)^2 = {kap150:.13g}; "
  f"|grad alpha|^2 coefficient = (1 - R)/(2K): {sp.simplify(c_grad_R - (1 - Rr) / (2 * Kc)) == 0} -> {'PASS' if okFMC2 else 'FAIL'}")
RES["checks"]["KA_metric"] = bool(okQ and okA); RES["checks"]["KA_decoupling"] = bool(okDec); RES["checks"]["KA1_FMC2"] = bool(okFMC2)
RES["P1"]["derivation"] = dict(law_A2=str(coefJ), key_S2=str(key_coef["S2"]), key_S4=str(key_coef["S4"]), R=str(Rsym), c_alpha=str(c_alpha),
                               c_grad=str(c_grad), deltaQ=str(dQ1), A_x=str(Ax2_1), I_k=str(I_k), k0=str(k0), R0_a0_100=R0, FMC2_kappa=kap150)
# (3) numbers: R(z) and W(z) per a_b, shape, footing
def Sfun(nm):
    if nm == "S2": return (lambda y: y * y / (1 + y * y), lambda y: 2 * y / (1 + y * y) ** 2)
    if nm == "S4": return (lambda y: y ** 4 / (1 + y ** 4), lambda y: 4 * y ** 3 / (1 + y ** 4) ** 2)
    if nm == "Sth":
        return (lambda y: np.where(y > 1, (y - 1) ** 2 / (1 + (y - 1) ** 2), 0.0), lambda y: np.where(y > 1, 2 * (y - 1) / (1 + (y - 1) ** 2) ** 2, 0.0))
AHALF = {"S2": 1.0, "S4": 1.0, "Sth": 2.0}
P1rows = {}
for f in FOOTS:
    a0 = A0[f]; v = vstar(a0); P1rows[f] = {}
    for lab, div in (("a0/1000", 1000), ("a0/100", 100), ("a0/10", 10)):
        a_b = a0 / div
        for nm in ("S2", "S4", "Sth"):
            Sv, Sd = Sfun(nm); row = {}
            for z in ZS:
                rs = rho_s_mean(z); Rz = KK * rs * v ** 2 / a_b ** 2 if nm == "S2" else 0.0
                yy = np.geomspace(1e-4, 1e3, 200001); Aa = yy * a_b
                Wt = KK * rs * (v ** 2 / 2) * Sd(yy) / a_b / Aa * (1 + Aa / a0)
                Wmax = float(np.max(Wt)); Wb = KK * rs * v ** 2 / (4 * (AHALF[nm] * a_b) ** 2)
                Rw = "CLOSED BY THE RECORD'S LINE" if Rz > 1 else "NOT CLOSED"
                Ww = ("CLOSED BY THE RECORD'S LINE" if Wmax > 1 else "NOT CLOSED") if nm != "S2" else None
                kth = (MU_K / math.sqrt(Rz - 1)) if Rz > 1 else None
                Hz = H0 * math.sqrt(OM * (1 + z) ** 3 + OR * (1 + z) ** 4 + OL)
                row[z] = dict(R=Rz, R_word=Rw, W=Wmax, W_bound=Wb, bound_ok=bool(Wmax >= Wb * (1 - 1e-6)), W_word=Ww,
                              k0_phys_per_Mpc=(kth * MPC if kth else None), horizon_k_phys_per_Mpc=Hz / C * MPC,
                              K0_AEK1=(2 * (2 * (1 - Rz)) / (2 - 2 * (1 - Rz)) if Rz > 0 else float("inf")))
            P1rows[f][f"{lab}|{nm}"] = row
RES["P1"]["rows"] = P1rows
okW = all(r["bound_ok"] for f in FOOTS for k in P1rows[f] for r in P1rows[f][k].values())
RES["checks"]["KA_Wbound"] = bool(okW)
for f in FOOTS:
    P(f"\n[{f}] v_b = {vstar(A0[f]) / 1e3:.1f} km/s. Per a_b and shape: R(z) [R-line word] ; W(z) (bound) [W-line word] at z = {ZS}")
    for key, row in P1rows[f].items():
        s = "; ".join(f"z{z}: R {r['R']:.3g} [{'C' if r['R'] > 1 else 'N'}] W {r['W']:.3g} (>= {r['W_bound']:.3g})" + (f" [{'C' if r['W'] > 1 else 'N'}]" if r['W_word'] else "") for z, r in row.items())
        P(f"  {key:12s}: {s}")
P("  (C = CLOSED BY THE RECORD'S LINE, N = NOT CLOSED; the W line applies to S4 and Sth; S2's W is AKD1's transverse weight, reported)")
P(f"KA-Wbound: max transverse weight >= the shape-free bound K rho v_b^2/(4 A_half^2) in every row -> {'PASS' if okW else 'FAIL'}")
for f in FOOTS:
    r = P1rows[f]["a0/100|S2"]
    P(f"  [{f}] a0/100 S2 ghost band: z 1100 I(k) < 0 for k_phys > {r[1100]['k0_phys_per_Mpc']:.3g}/Mpc (horizon {r[1100]['horizon_k_phys_per_Mpc']:.3g}/Mpc); "
      f"z 3400 above {r[3400]['k0_phys_per_Mpc']:.3g}/Mpc (horizon {r[3400]['horizon_k_phys_per_Mpc']:.3g}); AEK1 K_0 at z 0 = {r[0]['K0_AEK1']:.3g}, z 3 = {r[3]['K0_AEK1']:.3g}")
zc = {lab: (1 / (R0['canonical'] * (100 / d) ** 2)) ** (1 / 3) - 1 for lab, d in (("a0/1000", 1000), ("a0/100", 100), ("a0/10", 10))}
RES["P1"]["z_R_equals_1"] = zc; P(f"  R = 1 at z = " + ", ".join(f"{k} {v:.4g}" for k, v in zc.items()) + " (footing-free: v_b / a_b scales with a0)")

# ======================================================================== Part 2
P("\n=== Part 2: the polarization key -rho_s U(K|P|), U = (v_b^2/2) S(p/p_b)")
pb, Rk = sp.symbols("p_b R", positive=True)
Up = {"S2": vb ** 2 / 2 * (p_ / pb) ** 2 / (1 + (p_ / pb) ** 2), "S4": vb ** 2 / 2 * (p_ / pb) ** 4 / (1 + (p_ / pb) ** 4),
      "LOG": -vb ** 2 / 2 * sp.log(1 - p_ / a0s)}
Wd = sp.diff(Wp, p_)
Ap = {nm: sp.simplify(Kc * (Wd + rho * sp.diff(U, p_))) for nm, U in Up.items()}       # |A| = K [W'(p) + rho U'(p)]
lawA = sp.simplify(Kc * Wd)
P(f"  P equation: |A| = K[W'(p) + rho_s U'(p)];  law alone K W'(p) = {lawA}  (p = a0 A/(a0 + A))")
okBR = sp.simplify(Ap["S2"].subs(rho, 0) - lawA) == 0 and sp.simplify(Ap["LOG"].subs(rho, 0) - lawA) == 0
P(f"  back-reaction with rho_s = 0: A(p) = the law exactly -> {okBR}")
floors = {}
for nm in ("S2", "S4", "LOG"):
    expr = Ap[nm].subs(rho, Rk * pb ** 2 / (Kc * vb ** 2)) if nm != "LOG" else Ap[nm]
    a_at0 = sp.simplify(expr.subs(p_, 0)); slope = sp.simplify(sp.diff(expr, p_).subs(p_, 0))
    # standing clock: g = A, g_N = A - p; mu_eff = (A - p)/A at p -> 0
    if a_at0 == 0:
        mfloor = sp.simplify(sp.limit((expr - p_) / expr, p_, 0))
    else:
        mfloor = sp.Integer(1)
    floors[nm] = dict(A_at_p0=str(a_at0), dA_dp_at0=str(slope), mu_eff_floor=str(mfloor))
    P(f"  {nm}: A(0) = {a_at0}, A'(0) = {slope}, mu_eff(A -> 0) = {mfloor}")
RES["P2"]["sympy"] = dict(A_of_p={k: str(v) for k, v in Ap.items()}, backreaction_zero=bool(okBR), floors=floors)
RES["checks"]["KA_backreaction"] = bool(okBR)

# numerics
def S_derivs(nm, y):
    if nm == "S2": return 2 * y / (1 + y * y) ** 2, (2 - 6 * y * y) / (1 + y * y) ** 3
    if nm == "S4": return 4 * y ** 3 / (1 + y ** 4) ** 2, (12 * y ** 2 - 20 * y ** 6) / (1 + y ** 4) ** 3
def Afun(nm, p, a0, Rloc, pbv):
    """|A|(p) for local R = K rho v^2 / p_b^2 (S2, S4) or rho via R at p_b = a0 for LOG."""
    law = a0 * p / (a0 - p)
    if nm == "LOG":  # K rho v^2 / (2 (a0 - p)), with K rho v^2 = Rloc a0^2 (R evaluated at p_b = a0)
        return law + Rloc * a0 ** 2 / (2 * (a0 - p))
    s1, _ = S_derivs(nm, p / pbv); return law + Rloc * pbv / 2 * s1
def dAfun(nm, p, a0, Rloc, pbv):
    law = a0 ** 2 / (a0 - p) ** 2
    if nm == "LOG": return law + Rloc * a0 ** 2 / (2 * (a0 - p) ** 2)
    _, s2 = S_derivs(nm, p / pbv); return law + Rloc / 2 * s2
PBS = (("a0/1000", 1000), ("a0/100", 100), ("a0/10", 10), ("a0", 1))
Rc = {}
for nm in ("S2", "S4"):
    for lab, d in PBS:
        a0 = 1.0; pbv = a0 / d; pp = np.concatenate([np.geomspace(1e-6 * pbv, 0.999 * a0, 40000)])
        def mind(Rl): return float(np.min(dAfun(nm, pp, a0, Rl, pbv)))
        lo, hi = 1e-3, 1e8
        if mind(hi) > 0: Rc[f"{nm}|{lab}"] = None; continue
        Rc[f"{nm}|{lab}"] = brentq(mind, lo, hi, xtol=1e-10, rtol=1e-10) if mind(lo) > 0 else 0.0
RES["P2"]["R_c_nonconvex"] = Rc
P("  convexity: A(p) non-monotone (two healthy branches) above R_c = " + ", ".join(f"{k} {v:.4g}" if v is not None else f"{k} never" for k, v in Rc.items()) + "; LOG: never (U'' > 0)")

# FRW: |A|^2 coefficient after eliminating P = 1/(2K A'(0)); AKD1 weight; inertia; AEK1 K_0
P2frw = {}
for f in FOOTS:
    a0 = A0[f]; v = vstar(a0); P2frw[f] = {}
    for nm in ("S2", "S4", "LOG"):
        for lab, d in (PBS if nm != "LOG" else (("a0", 1),)):
            pbv = a0 / d; row = {}
            for z in ZS:
                Rl = KK * rho_s_mean(z) * v ** 2 / pbv ** 2
                if nm == "LOG":
                    Ath = Rl * a0 / 2; cA = 0.0                 # dead zone: P = 0 for |A| < A_th; J = 0 there
                else:
                    Ath = 0.0; cA = 1.0 / dAfun(nm, 0.0, a0, Rl, pbv)   # coefficient of |A|^2 in units of 1/(2K)
                w = 1 - cA; Cc = 2 * cA
                K0 = (2 * Cc / (2 - Cc)) if Cc != 2 else float("inf")
                Imin = MU_K ** 2 / (2 * KK)                       # I(k) = [mu^2 + c_A k^2]/(2K) >= mu^2/(2K) > 0 since c_A >= 0
                row[z] = dict(R=Rl, c_A=cA, AKD1_weight=w, K0=K0, I_positive=bool(cA >= 0), A_th_over_a0=Ath / a0)
            P2frw[f][f"{nm}|{lab}"] = row
RES["P2"]["FRW"] = P2frw
for f in FOOTS:
    P(f"  [{f}] FRW (z {ZS}): |A|^2 coefficient c_A (law = 1), AKD1 weight, AEK1 K_0:")
    for k, row in P2frw[f].items():
        P(f"    {k:12s}: " + "; ".join(f"z{z}: c_A {r['c_A']:.3g} w {r['AKD1_weight']:.3g} K0 {r['K0']:.3g}" + (f" A_th/a0 {r['A_th_over_a0']:.2g}" if k.startswith('LOG') else '') for z, r in row.items()))

# static galaxy: point mass + optional SIS cold profile (5.41 M_b inside r_ta, FMC1's radii())
import importlib.util
L = np.load(os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule", "rgk1_layout.npz"))
LMG = L["LMG"]; FL = list(L["foots"]); VL = list(L["variants"]); IZ0 = int(np.argmin(np.abs(L["ZG"] - 0.0)))
def node(f, lg):
    i = int(np.argmin(np.abs(LMG - lg))); fi, vi = FL.index(f), VL.index("c")
    return {k: float(L[k][fi, vi, i, IZ0]) for k in ("xs", "xta", "xf", "xset", "mode", "rM")}
def rM(Mb, a0): return math.sqrt(G * Mb * MS / a0)
def radii(f, Mb):                                         # FMC1's radii(), copied (fallbacks as FMC1)
    p = node(f, math.log10(Mb)); r = rM(Mb, A0[f]); rta = p["xta"] * r
    R3 = 0.535 * p["xf"] * r if int(round(p["mode"])) == 0 else p["xset"] * r
    if R3 >= rta: R3 = rta / 2
    return R3, rta
def solve_branches(nm, gN, a0, Rl, pbv, npts=6000):
    """all roots p in (0, a0) of A(p) - p = gN; returns sorted roots with A'(p)."""
    pp = np.geomspace(1e-9 * a0, a0 * (1 - 1e-12), npts)
    F = Afun(nm, pp, a0, Rl, pbv) - pp - gN; out = []
    for i in np.nonzero(np.sign(F[:-1]) != np.sign(F[1:]))[0]:
        r = brentq(lambda q: Afun(nm, q, a0, Rl, pbv) - q - gN, pp[i], pp[i + 1], xtol=1e-30, rtol=1e-14)
        out.append((r, dAfun(nm, r, a0, Rl, pbv)))
    return out
P2gal = {}
for f in FOOTS:
    a0 = A0[f]; v = vstar(a0); P2gal[f] = {}
    for nm, lab, d in (("S2", "a0/1000", 1000), ("S2", "a0/100", 100), ("S2", "a0/10", 10), ("S2", "a0", 1), ("S4", "a0/1000", 1000), ("S4", "a0/100", 100), ("S4", "a0/10", 10), ("S4", "a0", 1), ("LOG", "a0", 1)):
        pbv = a0 / d; rowsM = {}
        for lgM in (8, 9, 10, 11, 12):
            Mb = 10.0 ** lgM; R3, rta = radii(f, Mb); rr = np.geomspace(1e-3 * rta, 3 * rta, 160)
            res_c = {}
            for case in ("without", "with"):
                Ms = X * Mb * MS
                rho_r = (Ms / (4 * math.pi * rta * rr ** 2)) * (rr <= rta) if case == "with" else np.zeros_like(rr)
                Mc = np.where(rr <= rta, Ms * rr / rta, Ms) if case == "with" else np.zeros_like(rr)
                gN = G * (Mb * MS + Mc) / rr ** 2
                Rl = KK * rho_r * v ** 2 / (pbv ** 2 if nm != "LOG" else a0 ** 2)
                # branch: from outside in, continuous from the low (FRW-connected) root; jump only when the branch vanishes
                ps, minL, minT, jumps, prev, deadz = np.zeros_like(rr), np.inf, np.inf, [], None, 0
                for i in range(len(rr) - 1, -1, -1):
                    br = solve_branches(nm, gN[i], a0, Rl[i], pbv)
                    br = [b for b in br if b[1] > 0] or br
                    if not br:                                    # below the reachable range: LOG dead zone (p = 0) or tiny g_N (linear root)
                        a_0 = Afun(nm, 0.0, a0, Rl[i], pbv)
                        if a_0 > gN[i]: ps[i] = 0.0; prev = None; deadz += 1; continue
                        sl = dAfun(nm, 0.0, a0, Rl[i], pbv) - 1; q = gN[i] / sl; br = [(q, dAfun(nm, q, a0, Rl[i], pbv))]
                    if prev is None: pick = br[0]
                    else:
                        pick = min(br, key=lambda b: abs(math.log(b[0] / prev)))
                        if abs(math.log(pick[0] / prev)) > 1.0 and len(br) > 0: jumps.append(float(rr[i] / KPC))
                    ps[i] = pick[0]; prev = pick[0]
                    Along = 1 / (KK * pick[1]); Atr = pick[0] / (KK * Afun(nm, pick[0], a0, Rl[i], pbv))
                    minL = min(minL, Along * KK); minT = min(minT, Atr * KK)
                g = gN + ps; mu_eff = gN / g
                Uv = (v ** 2 / 2) * (Sfun(nm)[0](ps / pbv) if nm != "LOG" else -np.log(1 - ps / a0))
                force = -np.gradient(Uv, rr)                  # outward positive
                ratio = force / g
                half = None
                if nm != "LOG":
                    idx = np.nonzero(ps >= pbv)[0]; half = float(rr[idx.max()] / KPC) if len(idx) else None
                res_c[case] = dict(dead_zone_points=deadz, min_long=minL, min_trans=minT, healthy=bool(minL > 0 and minT > 0), jumps_kpc=jumps[:5], n_jumps=len(jumps),
                                   max_force_over_g=float(np.max(ratio)), r_at_max_kpc=float(rr[np.argmax(ratio)] / KPC),
                                   mu_eff_R3=float(np.interp(R3, rr, mu_eff)), mu_eff_rta=float(np.interp(rta, rr, mu_eff)), r_half_kpc=half,
                                   U_center_over_vb2=float(Uv[0] / v ** 2), U_rta_over_vb2=float(np.interp(rta, rr, Uv) / v ** 2))
            # boundary back-reaction: at r_ta the SIS density jumps to 0 outside; mu_eff just inside vs just outside
            rowsM[lgM] = dict(R3_kpc=R3 / KPC, rta_kpc=rta / KPC, **res_c)
        P2gal[f][f"{nm}|{lab}"] = rowsM
RES["P2"]["static"] = P2gal
healthy_static = {f: {k: all(rowsM[m][c]["healthy"] for m in rowsM for c in ("with", "without")) for k, rowsM in P2gal[f].items()} for f in FOOTS}
for f in FOOTS:
    P(f"  [{f}] static galaxies (M_b 1e8..1e12): all coefficients > 0 on the occupied branch, with / without cold field:")
    for k, rowsM in P2gal[f].items():
        P(f"    {k:10s}: healthy {healthy_static[f][k]}; " + "; ".join(
            f"1e{m}: mu_eff(R3) w/o {rowsM[m]['without']['mu_eff_R3']:.3f} with {rowsM[m]['with']['mu_eff_R3']:.3f}, "
            f"force/g max w/o {rowsM[m]['without']['max_force_over_g']:.2g} @ {rowsM[m]['without']['r_at_max_kpc']:.3g} kpc, with {rowsM[m]['with']['max_force_over_g']:.2g}, "
            f"jumps {rowsM[m]['with']['n_jumps']}" for m in rowsM))
P2word = {}
for f in FOOTS:
    P2word[f] = {}
    for k in P2frw[f]:
        frw_ok = all(r["I_positive"] and r["K0"] >= 0 for r in P2frw[f][k].values())
        st = healthy_static[f].get(k)
        if st is None: P2word[f][k] = "HEALTHY ON FRW (static not run at this p_b)" if frw_ok else "UNHEALTHY (FRW)"; continue
        P2word[f][k] = "HEALTHY ON BOTH BACKGROUNDS" if (frw_ok and st) else ("UNHEALTHY (" + ("FRW" if not frw_ok else "static galaxy") + ")")
    P(f"  PART 2 WORD [{f}]: " + "; ".join(f"{k}: {w}" for k, w in P2word[f].items()))
RES["P2"]["words"] = P2word
# mu_eff curves (information): g/a0 grid, low branch, cosmic-mean rho_s today and x200, p_b = a0/100
curves = {}
for f in FOOTS:
    a0 = A0[f]; v = vstar(a0); pbv = a0 / 100; curves[f] = {}
    for dens in (1.0, 200.0):
        Rl = KK * dens * rho_s_mean(0) * v ** 2 / pbv ** 2; xs = np.geomspace(1e-4, 10, 41); m_lo, m_hi = [], []
        for xg in xs:
            # given total g = xg a0 (standing clock A = g): solve A(p) = g; low and high roots
            pp = np.geomspace(1e-12 * a0, a0 * (1 - 1e-12), 8000); Fv = Afun("S2", pp, a0, Rl, pbv) - xg * a0
            roots = [brentq(lambda q: Afun("S2", q, a0, Rl, pbv) - xg * a0, pp[i], pp[i + 1], xtol=1e-30) for i in np.nonzero(np.sign(Fv[:-1]) != np.sign(Fv[1:]))[0]]
            m_lo.append(1 - roots[0] / (xg * a0)); m_hi.append(1 - roots[-1] / (xg * a0))
        curves[f][f"x{dens:g}"] = dict(R=Rl, x=xs, mu_low=m_lo, mu_high=m_hi)
    P(f"  [{f}] mu_eff (p_b a0/100, cosmic mean today, R = {curves[f]['x1']['R']:.3g}) at g/a0 = 1e-4, 1e-2, 1: low branch "
      + ", ".join(f"{curves[f]['x1']['mu_low'][i]:.3f}" for i in (0, 16, 32)) + f"; x200 (R = {curves[f]['x200']['R']:.3g}): low "
      + ", ".join(f"{curves[f]['x200']['mu_low'][i]:.3f}" for i in (0, 16, 32)) + ", high " + ", ".join(f"{curves[f]['x200']['mu_high'][i]:.3f}" for i in (0, 16, 32)))
RES["P2"]["mu_eff_curves"] = curves

# ======================================================================== Part 3
P("\n=== Part 3: worst-case web (clock standing everywhere), linear growth with G_eff/G = 1/mu_eff(0)")
LWEB = 0.03677
def Hof(a): return H0 * math.sqrt(OM / a ** 3 + OR / a ** 4 + OL)
def dlnH(a):
    e2 = OM / a ** 3 + OR / a ** 4 + OL; return (-3 * OM / a ** 3 - 4 * OR / a ** 4) / (2 * e2)
def growth(Geff):
    def rhs(la, y):
        a = math.exp(la); e2 = OM / a ** 3 + OR / a ** 4 + OL
        Osrc = (OS if a < 1 / 1101 else OM) / a ** 3 / e2
        return [y[1], -(2 + dlnH(a)) * y[1] + 1.5 * Osrc * Geff(1 / a - 1) * y[0]]
    la0 = math.log(1e-5); sol = solve_ivp(rhs, (la0, 0.0), [1.0, 1.0], rtol=1e-10, atol=1e-14, dense_output=True, method="DOP853")
    return lambda z: float(sol.sol(-math.log(1 + z))[0])
Dref = growth(lambda z: 1.0)
P3 = {}
for f in FOOTS:
    a0 = A0[f]; v = vstar(a0); P3[f] = {}
    for nm, lab, d in (("S2", "a0/1000", 1000), ("S2", "a0/100", 100), ("S2", "a0/10", 10), ("S2", "a0", 1), ("S4", "any", 100), ("LOG", "a0", 1)):
        pbv = a0 / d
        if nm == "S2":
            Rz = lambda z: KK * rho_s_mean(z) * v ** 2 / pbv ** 2
            Gf = (lambda z: 1 + 1 / Rz(z)) if MUT != "GEFF1" else (lambda z: 1.0)
            pg = 1 / Rz(0.25); D = growth(Gf)
            row = dict(p_over_gN_z025=pg, factor=pg / LWEB, D0_ratio=D(0) / Dref(0), D1100_ratio=D(1100) / Dref(1100), Geff_z0=Gf(0), Geff_z1100=Gf(1100))
        elif nm == "S4":
            row = dict(p_over_gN_z025=float("inf"), factor=float("inf"), D0_ratio=None, D1100_ratio=None, note="A'(0) = law's: the linear response keeps the law's pole (G_eff unbounded)")
        else:
            Ath = KK * rho_s_mean(0.25) * v ** 2 / (2 * a0)
            row = dict(p_over_gN_z025=0.0, factor=0.0, D0_ratio=1.0, D1100_ratio=1.0, A_th_z025_over_a0=Ath / a0,
                       note="dead zone: P = 0 for |A| < A_th, so the linear response is G")
            # information: p/g_N at web accelerations 0.01 and 0.03 a0 (above the dead zone) at z 0.25
            Rl = KK * rho_s_mean(0.25) * v ** 2 / a0 ** 2; info = {}
            for xa in (0.01, 0.03):
                gq = xa * a0; br = [q for q in np.geomspace(1e-14 * a0, 0.999 * a0, 20000)]
                ff = lambda q: Afun("LOG", q, a0, Rl, a0) - gq
                pr = brentq(ff, 1e-14 * a0, 0.999 * a0, xtol=1e-30, rtol=1e-15) if ff(1e-14 * a0) < 0 else 0.0
                info[xa] = pr / (gq - pr)
            row["info_p_over_gN_at_web_A"] = info
        if nm == "S2":
            Rl = KK * rho_s_mean(0.25) * v ** 2 / pbv ** 2; info = {}
            for xa in (0.01, 0.03):
                gq = xa * a0; pp = np.geomspace(1e-14 * a0, 0.999999 * a0, 20000); Fv = Afun("S2", pp, a0, Rl, pbv) - gq
                rts = [brentq(lambda q: Afun("S2", q, a0, Rl, pbv) - gq, pp[i], pp[i + 1], xtol=1e-30, rtol=1e-15) for i in np.nonzero(np.sign(Fv[:-1]) != np.sign(Fv[1:]))[0]]
                info[xa] = dict(low=rts[0] / (gq - rts[0]), high=rts[-1] / (gq - rts[-1]))
            row["info_p_over_gN_at_web_A"] = info
        row["word"] = "WEB AT REFERENCE" if row["p_over_gN_z025"] <= LWEB else f"WEB CHANGED BY {row['factor']:.3g}"
        row["same_at_k"] = [0.03, 0.1, 0.3]
        P3[f][f"{nm}|{lab}"] = row
    # information: largest p_b meeting the line (S2)
    Rneed = 1 / LWEB; pbmax = math.sqrt(KK * rho_s_mean(0.25) * v ** 2 / Rneed)
    P3[f]["info_pb_max_over_a0"] = pbmax / a0
    P(f"  [{f}] (scale-free: same at k = 0.03, 0.1, 0.3 h/Mpc)")
    for k, r in P3[f].items():
        if k.startswith("info"): continue
        P(f"    {k:10s}: p/g_N(z 0.25) = {r['p_over_gN_z025']:.4g} vs L_web 0.03677 -> {r['word']}"
          + (f"; D(0)/D_ref = {r['D0_ratio']:.4g}, D(1100)/D_ref = {r['D1100_ratio']:.10g}, G_eff/G today {r.get('Geff_z0', 1):.4g}" if r.get("D0_ratio") else "")
          + (f"; info p/g_N at A = 0.01 / 0.03 a0: {r['info_p_over_gN_at_web_A']}" if "info_p_over_gN_at_web_A" in r else ""))
    P(f"    information: S2 meets the line only for p_b <= a0 / {1 / P3[f]['info_pb_max_over_a0']:.1f}")
RES["P3"] = P3
RES["checks"]["all_pass"] = bool(RES["checks"]["KA_metric"] and RES["checks"]["KA_decoupling"] and RES["checks"]["KA1_FMC2"] and okW and okBR)
P(f"\nchecks: {RES['checks']}; done [{time.time() - T0:.0f} s]. POST HOC, information only. Adopts nothing.")
finish()
