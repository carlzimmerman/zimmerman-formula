#!/usr/bin/env python3
"""CAN2 symbolic part: items 1a, 3, 4a, 4b, 7 (7a-7d) and controls K4, K7, K7b for the Pi-ratio screen
G = (K L*^2/2) Pi^2 z^4/(1+z^4), z = L*|Pi|/|P|, in place of form B's gamma_L F(Pi).
Criteria FROZEN_CRITERIA.md (committed alone, origin 7755c4b2ec); departure D1 (origin 0037b3bce0).
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.

Run from the repo root:
  PYTHONHASHSEED=0 OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/CAN2_pi_ratio_screen/can2_symbolic.py [--mutate]
MUTATE: z_P built from the tidal norm |D_i P_j| (Christoffels) instead of D_i P^i: 7a must show a nonzero principal
coefficient, item 7 flips to FAILS LOCALLY, exit 1.
"""
import json, math, os, random, sys, time
import numpy as np
import sympy as sp
from sympy.calculus.euler import euler_equations

MUTATE = "--mutate" in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
TAG = "_MUTATE" if MUTATE else ""
OUT, RES, FAILS = [], {"lane": "CAN2", "mutate": MUTATE}, []
T0 = time.time()


def log(s=""):
    print(s, flush=True); OUT.append(str(s))


def check(name, ok, detail):
    log(f"  [{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    RES.setdefault("checks", {})[name] = {"ok": bool(ok), "detail": detail}
    if not ok:
        FAILS.append(name)


log(f"CAN2 symbolic{' -- MUTATE (tidal-norm z_P)' if MUTATE else ''}. kappa = 1/2 FITTED; adopts nothing.")

# ===================================================================== item 1a: static weak limit, spherical
log("\nITEM 1a: static weak limit (spherical, p = K P, D = div p, L*K: -Phi'^2/2 + p Phi' - K W(p) - U(D, p) - K rho Phi)")
r = sp.Symbol("r", positive=True)
a0, Kc = sp.symbols("a0 K", positive=True)
Phi, p, rho = sp.Function("Phi")(r), sp.Function("p")(r), sp.Function("rho")(r)
Uf = sp.Function("U")
Dexpr = sp.diff(r ** 2 * p, r) / r ** 2
KW = lambda q: a0 ** 2 * (-q / a0 - sp.log(1 - q / a0))     # K W(K|P|) with q = K|P| = p
L1 = r ** 2 * (-sp.diff(Phi, r) ** 2 / 2 + p * sp.diff(Phi, r) - KW(p) - Uf(Dexpr, p) - Kc * rho * Phi)
eqs = euler_equations(L1, [Phi, p], r)
E_phi = sp.simplify(eqs[0].lhs)
phi_has_U = E_phi.has(Uf)
log(f"  Phi equation: {E_phi} = 0  (contains U: {phi_has_U})")
L0 = L1.subs(Uf(Dexpr, p), 0)
eqs0 = euler_equations(L0, [Phi, p], r)
E_p0 = sp.simplify(eqs0[1].lhs)
g_ = sp.Symbol("g", positive=True); pp = sp.Symbol("pp", positive=True)
sol_p = sp.solve(sp.Eq(E_p0.subs(sp.diff(Phi, r), g_).subs(p, pp), 0), pp)
law_ok = False
for s_ in sol_p:
    lhs = sp.simplify(g_ - s_)                                  # Gauss: Phi' - p = g_N
    if sp.simplify(lhs - g_ ** 2 / (a0 + g_)) == 0:
        law_ok = True
log(f"  U = 0: p equation solves p = {sol_p}; Phi' - p = g^2/(a0 + g) = g_N (the law): {law_ok}")
w1a = "REPRODUCES THE LAW" if (law_ok and not phi_has_U) else "DOES NOT REPRODUCE THE LAW"
check("K1a", law_ok, "U = 0 gives the law exactly (Phi' - p = g^2/(a0+g))")
log(f"  -> 1a: {w1a}")
RES["1a"] = {"word": w1a, "phi_eq": str(E_phi), "phi_eq_has_U": bool(phi_has_U)}

# ===================================================================== item 3: Phi = Psi
log("\nITEM 3: lensing, weak static metric -(1+2 eps Phi) dt^2 + (1 - 2 eps Psi) dx^2, P = eps p(x)")
eps = sp.Symbol("epsilon", positive=True)
X3 = sp.symbols("x y z", real=True)
PhiF, PsiF = sp.Function("Phi3")(*X3), sp.Function("Psi3")(*X3)
pF = [sp.Function(f"p{i}")(*X3) for i in range(3)]
Ls = sp.Symbol("L", positive=True)
fac = 1 - 2 * eps * PsiF
sqg3 = fac ** sp.Rational(3, 2)
Pi3 = sum(sp.diff(sqg3 * eps * pF[i] / fac, X3[i]) for i in range(3)) / sqg3
Pn2 = sum((eps * pF[i]) ** 2 for i in range(3)) / fac
Gc = Pi3 ** 2 * (Ls ** 4 * Pi3 ** 4) / (Pn2 ** 2 + Ls ** 4 * Pi3 ** 4)
Lnew = (1 + eps * PhiF) * sqg3 * Gc
ser = sp.series(Lnew, eps, 0, 3).removeO()
c2 = sp.simplify(ser.coeff(eps, 2))
c1 = sp.simplify(ser.coeff(eps, 1)); c0 = sp.simplify(ser.coeff(eps, 0))
has_psi2 = c2.has(PsiF); has_phi2 = c2.has(PhiF)
pi_has_phi = Pi3.has(PhiF)
w3 = "PHI = PSI AT O(GM) HOLDS" if (c0 == 0 and c1 == 0 and not has_psi2 and not has_phi2 and not pi_has_phi) else "SLIP"
log(f"  Pi carries Phi: {pi_has_phi}; new term O(1), O(eps) coefficients zero: {c0 == 0 and c1 == 0}; "
    f"O(eps^2) coefficient carries Psi: {has_psi2}, Phi: {has_phi2}")
log(f"  -> 3: {w3}  (Psi enters only at O(eps^3), multiplied by P^2: a slip of order a0 r / c^2)")
RES["3"] = {"word": w3}

# ===================================================================== item 4a: exact identity at rational points
log("\nITEM 4a: Pi (4D, unitary gauge) = (1/sqrt(gamma)) d_i(sqrt(gamma) gamma^ij P_j) at 50 random rational points")
random.seed(20261207)
T4 = sp.symbols("t x y z", real=True)


def rpoly(scale):
    """random polynomial of degree 2 in (t, x, y, z) with small rational coefficients"""
    e = sp.Rational(0)
    mons = [1] + list(T4) + [T4[i] * T4[j] for i in range(4) for j in range(i, 4)]
    for m in mons:
        e += sp.Rational(random.randint(-9, 9), 10 * scale) * m
    return e


Nf = 1 + rpoly(20)
Nsh = [rpoly(15) for _ in range(3)]
gam = sp.zeros(3, 3)
for i in range(3):
    for j in range(i, 3):
        gam[i, j] = (1 if i == j else 0) + rpoly(15)
        gam[j, i] = gam[i, j]
Pj = [rpoly(1) for _ in range(3)]


def at(e, pt):
    return e.subs(dict(zip(T4, pt)))


ok4a, okn = True, True
maxres = sp.Rational(0)
for ip in range(50):
    pt = [sp.Rational(random.randint(-5, 5), 7) for _ in range(4)]
    gv = gam.applyfunc(lambda e: at(e, pt)); Nv = at(Nf, pt); Shv = sp.Matrix([at(e, pt) for e in Nsh])
    dg = [gam.applyfunc(lambda e: at(sp.diff(e, T4[m]), pt)) for m in range(4)]
    dN = [at(sp.diff(Nf, T4[m]), pt) for m in range(4)]
    dSh = [sp.Matrix([at(sp.diff(e, T4[m]), pt) for e in Nsh]) for m in range(4)]
    Pv = sp.Matrix([at(e, pt) for e in Pj]); dP = [sp.Matrix([at(sp.diff(e, T4[m]), pt) for e in Pj]) for m in range(4)]
    # 4D metric g and its derivatives at the point
    def g4(gm, Nn, Sh):
        Nl = gm * Sh
        g = sp.zeros(4, 4)
        g[0, 0] = -Nn ** 2 + (Sh.T * gm * Sh)[0]
        for i in range(3):
            g[0, i + 1] = g[i + 1, 0] = Nl[i]
            for j in range(3):
                g[i + 1, j + 1] = gm[i, j]
        return g
    g = g4(gv, Nv, Shv)
    # derivative of g by the product rule
    dg4 = []
    for m in range(4):
        Nl = gv * Shv; dNl = dg[m] * Shv + gv * dSh[m]
        d = sp.zeros(4, 4)
        d[0, 0] = -2 * Nv * dN[m] + (dSh[m].T * gv * Shv)[0] + (Shv.T * dg[m] * Shv)[0] + (Shv.T * gv * dSh[m])[0]
        for i in range(3):
            d[0, i + 1] = d[i + 1, 0] = dNl[i]
            for j in range(3):
                d[i + 1, j + 1] = dg[m][i, j]
        dg4.append(d)
    gi = g.inv()
    dgi = [-gi * dg4[m] * gi for m in range(4)]
    P4 = sp.Matrix([(Shv.T * Pv)[0]] + list(Pv))                    # P_0 = N^i P_i (n^m P_m = 0)
    dP4 = [sp.Matrix([(dSh[m].T * Pv)[0] + (Shv.T * dP[m])[0]] + list(dP[m])) for m in range(4)]
    Pup = gi * P4
    dPup = [dgi[m] * P4 + gi * dP4[m] for m in range(4)]
    dlnsqg = [sum(gi[a, b] * dg4[m][a, b] for a in range(4) for b in range(4)) / 2 for m in range(4)]
    divP = sum(dPup[m][m] for m in range(4)) + sum(Pup[m] * dlnsqg[m] for m in range(4))
    Q2 = -gi[0, 0]
    dl = [-dgi[m][0, 0] / (2 * Q2) for m in range(4)]                 # d_m l, l = ln Q = (1/2) ln(-g^00)
    Q = None
    n_lo = sp.Matrix([-1, 0, 0, 0])                                   # n_m = -d_m tau / Q, times Q
    n_up = gi * n_lo                                                  # Q n^m
    # h_m^n = delta + n_m n^n = delta + (n_lo)(n_up)/Q^2
    h_mix = sp.eye(4) + n_lo * n_up.T / Q2
    A = [-sum(h_mix[m, nn] * dl[nn] for nn in range(4)) for m in range(4)]
    Pi4 = divP - sum(Pup[m] * A[m] for m in range(4))
    # 3D target
    gvi = gv.inv()
    dgvi = [-gvi * dg[m] * gvi for m in range(1, 4)]
    P3up = gvi * Pv
    dP3up = [dgvi[i] * Pv + gvi * dP[i + 1] for i in range(3)]
    dln3 = [sum(gvi[a, b] * dg[i + 1][a, b] for a in range(3) for b in range(3)) / 2 for i in range(3)]
    Pi3t = sum(dP3up[i][i] for i in range(3)) + sum(P3up[i] * dln3[i] for i in range(3))
    res_ = sp.nsimplify(Pi4 - Pi3t)
    hup = gi + n_up * n_up.T / Q2                                     # h^{mn} = g^{mn} + n^m n^n
    Pn4 = (P4.T * hup * P4)[0]; Pn3 = (Pv.T * gvi * Pv)[0]
    if res_ != 0:
        ok4a = False; maxres = max(maxres, abs(res_))
    if sp.nsimplify(Pn4 - Pn3) != 0:
        okn = False
w4a = "3 DOF (UNITARY GAUGE, STRUCTURAL)" if (ok4a and okn) else "COUNT OPEN"
log(f"  Pi_4D - Pi_3D exactly zero at all 50 points: {ok4a} (max residual {maxres}); |P|^2 = gamma^ij P_i P_j: {okn}")
log(f"  -> 4a: {w4a}; Pi has no lapse, no shift, no time derivative, so 2b CARRIES G9 iff this holds")
RES["4a"] = {"word": w4a, "identity": bool(ok4a), "norm": bool(okn)}

# ===================================================================== item 4b: X14 disp (CAN1's copy) with theta
log("\nITEM 4b: X3/X14 linear PN system (CAN1's copy of disp, CAN1 origin 239e2482e5) with the candidate's theta")
k, om = sp.symbols("k omega", positive=True)
r0 = sp.Symbol("rho0", real=True)
thv = sp.Symbol("theta", real=True)
ML, MT = sp.symbols("M_L M_T", positive=True)
K, gL, muK = sp.symbols("K gamma_L mu_K", positive=True)
Bc = sp.Symbol("B", positive=True)
W2 = sp.Symbol("W2")
Mth = sp.Symbol("M_theta", positive=True)
TH = sp.Symbol("Theta", nonnegative=True)
CAN1_SYM = os.path.join(REPO, "closure_2026_12_07", "CAN1_candidate_covariant_action", "can1_symbolic.py")
src = open(CAN1_SYM).read().splitlines()
i0 = next(i for i, l in enumerate(src) if l.startswith("def disp("))
i1 = next(i for i, l in enumerate(src) if l.startswith("def to_Mth("))
i2 = next(i for i, l in enumerate(src) if l.startswith("def chi("))
i3 = next(i for i, l in enumerate(src) if l.startswith("w2_0 = "))
exec("\n".join(src[i0:i3]), globals())                             # disp, to_Mth, chi: verbatim from CAN1
w2_0 = {tv: to_Mth(disp(tv)) for tv in (0, 1)}
ka1 = all(sp.simplify(w2_0[tv] - r0 * (k ** 2 / chi(tv) - K)) == 0 for tv in (0, 1))
tz, zz = sp.symbols("t z", real=True)
sig = sp.Function("sigma")(tz, zz)
el_c1 = euler_equations(-(Bc / (2 * K)) * sp.diff(sig, zz, 2) ** 2, [sig], [tz, zz])[0].lhs
w2c1 = to_Mth(disp(0, cont_extra=Bc * k ** 2 / K))
ka2 = (sp.simplify(el_c1 + (Bc / K) * sp.diff(sig, zz, 4)) == 0
       and sp.simplify(w2c1 - (r0 + Bc * k ** 2 / K) * (k ** 2 / chi(0) - K)) == 0
       and sp.simplify(w2c1.subs({r0: 0, Mth: 1}) + Bc * k ** 2 * muK ** 2 / (k ** 2 + muK ** 2)) == 0)
w2T, degT, nrT = disp(TH, roots=True)
w2T = sp.simplify(w2T)
ka3 = sp.simplify(to_Mth(w2T.subs(TH, 0)) - w2_0[0]) == 0
check("K4", ka1 and ka2 and ka3, f"GDS1 KA1 {ka1}, KA2 {ka2}; Theta = 0 returns form B's omega^2 exactly: {ka3}")
w2M1 = sp.factor(sp.simplify(w2T.subs({ML: 1, MT: 1})))
log(f"  omega^2 at M_L = M_T = 1 (P0 = 0): {w2M1}")
log(f"  ... at mu_K = 0: {sp.factor(sp.simplify(w2M1.subs(muK, 0)))}")
RES["4b_omega2_M1"] = str(w2M1)


def theta_eff(kL, n=20001):
    """4 < sin^2(phi) s(kL |tan phi|) >, phi uniform on (0, pi/2) (D1)."""
    ph_ = (np.arange(n) + 0.5) * (math.pi / 2) / n
    zt = kL * np.abs(np.tan(ph_))
    s_ = np.where(zt > 1e30, 1.0, zt ** 4 / (1 + zt ** 4))
    return 4 * float(np.mean(np.sin(ph_) ** 2 * s_))


f_w2 = sp.lambdify((k, r0, ML, MT, thv, muK, TH, gL, K), w2T, "numpy")
ks = np.logspace(-3, 3, 241)
thetas = np.array([theta_eff(kv) for kv in ks])                    # L* = 1, K = 1, gamma_L = 1/2
log(f"  theta_eff(k L*): 1e-3 -> {thetas[0]:.3e}, 1e-1 -> {theta_eff(0.1):.3e}, 1 -> {theta_eff(1.0):.4f}, "
    f"10 -> {theta_eff(10.0):.4f}, 1e3 -> {thetas[-1]:.6f}")
cnt_bg, cnt_new, examples, rates = 0, 0, [], []
for mu_ in (0.0, 1.0):
    for rr in (-1.0, -0.1, 0.0, 0.1, 1.0):
        for (mlv, mtv) in ((1.0, 1.0), (2.0, 1.5), (10.0, 5.0), (0.5, 0.8)):
            for thx in (0.0, math.pi / 4, math.pi / 2):
                base = np.real(f_w2(ks, rr, mlv, mtv, thx, mu_, 0.0, 0.5, 1.0))
                if not np.all(np.isfinite(base)) or np.min(base) < 0:
                    continue
                cnt_bg += 1
                TT = thetas if (mlv == 1.0 and mtv == 1.0) else 0.0 * thetas
                w = np.real(f_w2(ks, rr, mlv, mtv, thx, mu_, TT, 0.5, 1.0))
                if np.any(w < -1e-12 * np.max(np.abs(w) + 1e-300)):
                    cnt_new += 1
                    rate = np.sqrt(np.maximum(-w, 0))
                    rates.append(dict(muK=mu_, rho0=rr, theta_P=thx, rate_k10=float(np.interp(10, ks, rate)),
                                      rate_k100=float(np.interp(100, ks, rate)), rate_k1000=float(rate[-1])))
                    if len(examples) < 4:
                        examples.append(dict(muK=mu_, rho0=rr, ML=mlv, MT=mtv, theta_P=thx, min_w2=float(np.min(w))))
grad = "GRADIENT STABLE (no new instability)" if cnt_new == 0 else "GRADIENT UNSTABLE (new)"
unb = None
if rates:
    unb = all(rt["rate_k1000"] > 5 * rt["rate_k100"] > 0 for rt in rates)
    grad += ", UNBOUNDED (rate grows ~ k)" if unb else ", BOUNDED"
ghost = "NO GHOST" if nrT + 2 == 3 else "GHOST"
w4b = f"{ghost}; {grad}"
log(f"  roots {nrT} + 2 tensor = {nrT + 2}; G >= 0 (energy added non-negative); backgrounds with form B omega^2 >= 0: "
    f"{cnt_bg}; new negative omega^2: {cnt_new}")
for rt in rates:
    log(f"    rho0 {rt['rho0']}, mu_K {rt['muK']}, theta_P {rt['theta_P']:.3f}: rate (units sqrt(K |rho0|)/..., L* = 1) "
        f"k=10 {rt['rate_k10']:.3e}, k=100 {rt['rate_k100']:.3e}, k=1000 {rt['rate_k1000']:.3e}")
log(f"  -> 4b: {w4b}")
log("  4c (information): G is degree-2 homogeneous and non-analytic at P = 0 (z_P = 0/0); on P0 != 0 backgrounds it is "
    "Pi^6/|P0|^4 with no quadratic term (theta = 0, form B unchanged); on P0 = 0 it switches the full stiffness on.")
w4 = "PASSES" if (w4a.startswith("3 DOF") and ghost == "NO GHOST" and cnt_new == 0) else "FAILS AT 4"
RES["4b"] = {"word": w4b, "n_backgrounds": cnt_bg, "n_new_unstable": cnt_new, "examples": examples, "rates": rates,
             "unbounded": unb, "theta_eff_k1": theta_eff(1.0), "theta_eff_k1000": float(thetas[-1])}
RES["4"] = {"word": w4}
log(f"  -> item 4: {w4}")

# ===================================================================== item 7: exact second-order tensor action
log("\nITEM 7: exact eps^2 tensor action of sqrt(gamma) N G at a generic static background point")
x, y, z = X3
w0, wx, wy, wz, N0 = sp.symbols("w0 w_x w_y w_z N0", real=True)
P0 = sp.symbols("P0_0:3", real=True)
Bm = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"B_{i}{j}", real=True))
Cs = {}
for j in range(3):
    for a in range(3):
        for b in range(a, 3):
            Cs[(j, a, b)] = Cs[(j, b, a)] = sp.Symbol(f"C_{j}{a}{b}", real=True)
G0, G1, G2 = sp.symbols("G0 G1 G2", real=True)
dl = sp.Symbol("delta", real=True)
Q0 = sp.symbols("Q0_0:3", real=True); Q1 = sp.symbols("Q1_0:3", real=True); Q2s = sp.symbols("Q2_0:3", real=True)
nn = sp.Symbol("n", real=True)
gamz = G0 + G1 * z + G2 * z ** 2 / 2
wfun = w0 + wx * x + wy * y + wz * z
Xv = [x, y, z]
Pfun = [P0[j] + sum(Bm[j, a] * Xv[a] for a in range(3))
        + sum(Cs[(j, a, b)] * Xv[a] * Xv[b] for a in range(3) for b in range(3)) / 2
        + dl * (Q0[j] + Q1[j] * z + Q2s[j] * z ** 2 / 2) for j in range(3)]
o3 = {x: 0, y: 0, z: 0}
gP, gN_, gPP, gPN, gNN, gT, gTT = sp.symbols("G_P G_N G_PP G_PN G_NN G_T G_TT", real=True)


def christ(gm, gi):
    return [[[sum(gi[l, m] * (sp.diff(gm[m, i], Xv[j]) + sp.diff(gm[m, j], Xv[i]) - sp.diff(gm[i, j], Xv[m]))
                  for m in range(3)) / 2 for j in range(3)] for i in range(3)] for l in range(3)]


def tensor_action(pol, mut):
    Hm = sp.diag(gamz, -gamz, 0) if pol == "plus" else sp.Matrix([[0, gamz, 0], [gamz, 0, 0], [0, 0, 0]])
    E = sp.eye(3) + eps * Hm
    if pol == "plus":
        Ei = sp.diag(1 / (1 + eps * gamz), 1 / (1 - eps * gamz), 1)
    else:
        dd = 1 - eps ** 2 * gamz ** 2
        Ei = sp.Matrix([[1 / dd, -eps * gamz / dd, 0], [-eps * gamz / dd, 1 / dd, 0], [0, 0, 1]])
    detE = sp.expand(E.det())
    gm = sp.exp(2 * wfun) * E
    gmi = sp.exp(-2 * wfun) * Ei
    sqg = sp.exp(3 * wfun) * sp.sqrt(detE)
    Pup = [sum(gmi[i, j] * Pfun[j] for j in range(3)) for i in range(3)]
    Pi = sum(sp.diff(sqg * Pup[i], Xv[i]) for i in range(3)) / sqg
    Pn = sum(gmi[i, j] * Pfun[i] * Pfun[j] for i in range(3) for j in range(3))
    vals = [Pi.subs(o3), Pn.subs(o3), sqg.subs(o3)]
    if mut:                                   # tidal norm of the covector P with Christoffels (CAN1-family-B-like)
        Cg = christ(gm, gmi)                  # D2: the exact inverse, not gm.inv()
        DP = sp.Matrix(3, 3, lambda i, j: sp.diff(Pfun[j], Xv[i]) - sum(Cg[kk][i][j] * Pfun[kk] for kk in range(3)))
        DP0 = DP.subs(o3); gmi0 = gmi.subs(o3)
        T2 = sum(gmi0[i, kk] * gmi0[j, l] * DP0[i, j] * DP0[kk, l] for i in range(3) for j in range(3)
                 for kk in range(3) for l in range(3))
        vals.append(T2)
    return vals


def second_order(vals, mut):
    """eps^2 and eps*delta coefficients of N0 (1 + delta n) sqrt(gamma) G(Pi, Pn[, T2]) by Taylor in the arguments."""
    ser = []
    for v in vals:
        try:
            s = sp.series(sp.series(v, eps, 0, 3).removeO(), dl, 0, 2).removeO()
        except NotImplementedError:          # D2: Taylor by differentiation where sympy's nseries refuses
            s = sum(sp.diff(v, eps, a, dl, b).subs({eps: 0, dl: 0}) * eps ** a * dl ** b
                    / (sp.factorial(a) * sp.factorial(b)) for a in range(3) for b in range(2))
        ser.append(sp.expand(s))
    def part(e, ie, idl):
        return sp.expand(e).coeff(eps, ie).coeff(dl, idl)
    Pi_, Pn_, sq_ = ser[0], ser[1], ser[2]
    d = {}
    for name, e in (("Pi", Pi_), ("Pn", Pn_), ("sq", sq_)) + ((("T", ser[3]),) if mut else ()):
        d[name] = {(a, b): part(e, a, b) for a in range(3) for b in range(2)}
    if not mut:
        dPi = {kk: v for kk, v in d["Pi"].items() if kk != (0, 0)}
        dPn = {kk: v for kk, v in d["Pn"].items() if kk != (0, 0)}
        # second-order Taylor of G(Pi, Pn); gP etc. are the derivatives at the background
        def G2(ie, idl):
            tot = 0
            tot += gP * dPi.get((ie, idl), 0) + gN_ * dPn.get((ie, idl), 0)
            for (a1, b1), v1 in dPi.items():
                for (a2, b2), v2 in dPi.items():
                    if a1 + a2 == ie and b1 + b2 == idl:
                        tot += gPP * v1 * v2 / 2
                for (a2, b2), v2 in dPn.items():
                    if a1 + a2 == ie and b1 + b2 == idl:
                        tot += gPN * v1 * v2
            for (a1, b1), v1 in dPn.items():
                for (a2, b2), v2 in dPn.items():
                    if a1 + a2 == ie and b1 + b2 == idl:
                        tot += gNN * v1 * v2 / 2
            return tot
    else:
        dT = {kk: v for kk, v in d["T"].items() if kk != (0, 0)}
        def G2(ie, idl):
            tot = gT * dT.get((ie, idl), 0)
            for (a1, b1), v1 in dT.items():
                for (a2, b2), v2 in dT.items():
                    if a1 + a2 == ie and b1 + b2 == idl:
                        tot += gTT * v1 * v2 / 2
            return tot
    Gb = sp.Symbol("G_bg", real=True)
    Gser = {(0, 0): Gb, (1, 0): G2(1, 0), (2, 0): G2(2, 0), (0, 1): G2(0, 1), (1, 1): G2(1, 1)}
    sqs = d["sq"]
    def prod(ie, idl):
        tot = 0
        for (a1, b1), v1 in sqs.items():
            for (a2, b2), v2 in Gser.items():
                if a1 + a2 == ie and b1 + b2 == idl:
                    tot += v1 * v2
        return tot
    L_ee = sp.expand(N0 * prod(2, 0))
    L_ed = sp.expand(N0 * (prod(1, 1) + nn * prod(1, 0)))
    return L_ee, L_ed


res7 = {}
ok7a = ok7b = True
for pol in ("plus", "cross"):
    vals = tensor_action(pol, MUTATE)
    L_ee, L_ed = second_order(vals, MUTATE)
    princ = sp.simplify(sp.expand(L_ee).coeff(G1, 2))
    c22 = sp.simplify(sp.expand(L_ee).coeff(G2, 2)); c12 = sp.simplify(sp.expand(L_ee).coeff(G1, 1).coeff(G2, 1))
    c02 = sp.simplify(sp.expand(L_ee).coeff(G0, 1).coeff(G2, 1))
    c00 = sp.simplify(sp.expand(L_ee).coeff(G0, 2)); c01 = sp.simplify(sp.expand(L_ee).coeff(G0, 1).coeff(G1, 1))
    a_ok = all(v == 0 for v in (princ, c22, c12, c02))
    # 7b: allowed monomials in the eps*delta coupling
    mons = sp.Poly(L_ed, G0, G1, G2, *Q0, *Q1, *Q2s, nn).monoms() if L_ed != 0 else []
    gens = [G0, G1, G2, *Q0, *Q1, *Q2s, nn]
    allowed = set()
    for qq in list(Q0) + [Q1[2], nn]:
        allowed.add(tuple(1 if (gg == G0 or gg == qq) else 0 for gg in gens))
    bad = [m for m in mons if tuple(m) not in allowed]
    b_ok = len(bad) == 0
    ok7a &= a_ok; ok7b &= b_ok
    res7[pol] = dict(principal=str(princ), c_G2G2=str(c22), c_G1G2=str(c12), c_G0G2=str(c02), mass_G0G0=str(c00)[:400],
                     c_G0G1=str(c01)[:400], bad_monomials=[str(dict(zip([str(g) for g in gens], m))) for m in bad][:6],
                     ok_7a=bool(a_ok), ok_7b=bool(b_ok))
    log(f"  {pol}: principal coef(G1^2) = {princ if len(str(princ)) < 300 else str(princ)[:300] + ' ...'}; "
        f"G2^2 {c22}, G1 G2 {c12}, G0 G2 {c02} -> 7a {'holds' if a_ok else 'FAILS'}")
    log(f"     eps*delta coupling monomials outside {{G0 Q0_j, G0 Q1_z, G0 n}}: {len(bad)} -> 7b {'holds' if b_ok else 'FAILS'}")
    if pol == "plus":
        RES["7_mass_plus"] = (c00, c01)
# 7c: G_PiPi > 0 for the candidate
u = sp.Symbol("u", positive=True)
fu = u ** 6 / (1 + u ** 4)
fpp = sp.factor(sp.simplify(sp.diff(fu, u, 2)))
ok7c = sp.simplify(fpp - (30 * u ** 4 + 2 * u ** 12) / (1 + u ** 4) ** 3) == 0
log(f"  7c: f(u) = u^6/(1+u^4) (G = gamma_L (|P|/L*)^2 f(L* Pi/|P|)), f'' = {fpp} > 0 for u != 0: {ok7c}; at Pi = 0 "
    f"every coupling coefficient carries u^4 or higher")

# 7d: local size of the mass-like terms, |delta v| = m^2 / (2 k^2), m^2 = 4 L*^2 |c00 + c01 / r| (D units, c = 1)
C_SI = 299792458.0; G_SI = 6.67430e-11; PC = 3.0856775814913673e16; AU = 1.495978707e11; MSUN = 1.98892e30
LST = 25 * PC; LEFF = math.sqrt(2) * LST
FOOT = dict(canonical=9.3603e-11, alt=1.1312e-10)
c00, c01 = RES["7_mass_plus"]
Dsym, Pnsym = sp.symbols("Dsym Pnsym", positive=True)
Gc_expr = Dsym ** 2 * (LST ** 4 * Dsym ** 4) / (Pnsym ** 2 + LST ** 4 * Dsym ** 4)    # D^2 s, Pn = |p|^2
dv_max = {}
if not MUTATE:
    derivs = {gP: sp.diff(Gc_expr, Dsym), gN_: sp.diff(Gc_expr, Pnsym), gPP: sp.diff(Gc_expr, Dsym, 2),
              gPN: sp.diff(Gc_expr, Dsym, Pnsym), gNN: sp.diff(Gc_expr, Pnsym, 2), sp.Symbol("G_bg", real=True): Gc_expr}
    kGW = 2 * math.pi * 10.0 / C_SI
    for foot, a0v in FOOT.items():
        a0c = a0v / C_SI ** 2
        best = 0.0
        cases = []
        for rr_ in np.logspace(math.log10(1 * AU), math.log10(LST), 9):          # the Sun's hedgehog
            pm = G_SI * MSUN / LEFF ** 2 / C_SI ** 2
            cases.append((pm, 2 * pm / rr_, rr_))
        for rr_ in np.logspace(math.log10(1e-3 * PC), math.log10(100 * PC), 11):  # galaxy nuclei
            cases.append((a0c, 2 * a0c / rr_, rr_))
        for (pm, Dm, rr_) in cases:
            # radial background at the point: P along x, B = D/3 isotropic + tidal (p' - p/r) shear, w = 0
            sub = {P0[0]: pm, P0[1]: 0, P0[2]: 0, w0: 0, wx: 0, wy: 0, wz: 0, N0: 1}
            for i_ in range(3):
                for j_ in range(3):
                    # radial background: d_a P_j = (p/r) delta_aj + (p' - p/r) xhat xhat, p' = D - 2 p / r
                    sub[Bm[i_, j_]] = (pm / rr_ if i_ == j_ else 0) + ((Dm - 3 * pm / rr_) if (i_ == j_ == 0) else 0)
            for kk_ in Cs.values():
                sub[kk_] = 0
            sub.update({Dsym: Dm, Pnsym: pm ** 2})
            v00 = abs(float(c00.subs(derivs).subs(sub)))
            v01 = abs(float(c01.subs(derivs).subs(sub)))
            m2 = 4 * LST ** 2 * (v00 + v01 / rr_)
            dv = m2 / (2 * kGW ** 2)
            best = max(best, dv)
        dv_max[foot] = best
        log(f"  7d {foot}: max |delta v| at 10 Hz over the Sun's hedgehog (1 AU - L*) and nuclei (1e-3 - 100 pc) = {best:.3e}")
ok7d = all(v <= 7e-16 for v in dv_max.values()) if dv_max else MUTATE   # MUTATE: 7d not run, the flip must come from 7a
w7 = "PASSES (c_T = 1 EXACTLY AT THE PRINCIPAL LEVEL)" if (ok7a and ok7b and ok7c and ok7d) else "FAILS LOCALLY"
log(f"  -> 7: {w7}")
RES["7"] = {"word": w7, "ok_7a": bool(ok7a), "ok_7b": bool(ok7b), "ok_7c": bool(ok7c), "ok_7d": bool(ok7d),
            "dv_max": dv_max, "per_pol": res7}
RES.pop("7_mass_plus", None)

# ===================================================================== K7: CAN1 family B's c_T numbers, verbatim code
log("\nCONTROL K7: CAN1's item 7 code (verbatim exec, family B) must reproduce 2.9955e-14 / 4.3749e-14")
if not MUTATE:
    j0 = next(i for i, l in enumerate(src) if l.startswith("# ============================================================ item 7"))
    j1 = next(i for i, l in enumerate(src) if l.startswith("alpha_ct = "))
    j_c = next(i for i, l in enumerate(src) if l.startswith("def christoffel("))
    ns = {"sp": sp, "np": np, "math": math, "eps": eps, "a0": sp.Symbol("a0", positive=True), "JC": 4,
          "log": lambda s="": None}
    exec("\n".join(src[j_c:j_c + 5]), ns)
    exec("\n".join(src[j0:j1]), ns)
    can1 = json.load(open(os.path.join(REPO, "closure_2026_12_07", "CAN1_candidate_covariant_action", "can1_symbolic.json")))
    k7 = True; txt = []
    for foot in ("canonical", "alt"):
        mine = ns["max7"][(foot, "B")]; ref = can1["7"]["max_dcT2"][f"{foot}|B"]
        k7 &= abs(mine / ref - 1) <= 1e-3
        txt.append(f"{foot} {mine:.4e} vs {ref:.4e}")
    k7 &= str(ns["res7"]["B"]) != "0"
    check("K7", k7, "; ".join(txt) + "; CAN1 family B principal coefficient nonzero")
    check("K7b", ok7a, "form B's G = F(Pi) is the special case G_N = G_PN = G_NN = 0 of the generic 7a: principal 0")

# ===================================================================== summary
RES["fails"] = FAILS; RES["seconds"] = round(time.time() - T0, 1)
log(f"\nWORDS: 1a {w1a}; 3 {w3}; 4 {w4} ({w4b}); 7 {w7}")
log(f"controls failed: {FAILS if FAILS else 'none'}; {RES['seconds']} s")
json.dump(RES, open(os.path.join(HERE, f"can2_symbolic{TAG}.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, f"can2_symbolic{TAG}.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(1 if (FAILS or (MUTATE and not w7.startswith("PASSES"))) else 0)
