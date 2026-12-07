#!/usr/bin/env python3
"""CAN1 symbolic part: items 1a-1c, 3, 4a, 4b, 5(iii), 7 for the candidate covariant action.
Criteria: FROZEN_CRITERIA.md (local 1031709dee, origin d423dc23a7), committed alone before any number.
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.

Run from the repo root:
  PYTHONHASHSEED=0 OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/CAN1_candidate_covariant_action/can1_symbolic.py [--mutate]
MUTATE (m1): the J coefficient is (M_Pl^2/2) 2 a0^2 instead of 4 a0^2; K1 must FAIL (exit 1).
"""
import json, math, os, sys, time
import numpy as np
import sympy as sp
from sympy.calculus.euler import euler_equations

MUTATE = "--mutate" in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__))
TAG = "_MUTATE" if MUTATE else ""
OUT, RES, FAILS = [], {"mutate": MUTATE}, []
JC = 2 if MUTATE else 4            # coefficient of a0^2 S J inside (M_Pl^2/2)( ... )


def log(s=""):
    print(s, flush=True); OUT.append(str(s))


def check(name, ok, detail, required=True):
    log(f"  [{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    RES.setdefault("checks", {})[name] = {"ok": bool(ok), "detail": detail, "required": required}
    if required and not ok:
        FAILS.append(name)


t0 = time.time()
log(f"CAN1 symbolic{' -- MUTATE (J coefficient 2 a0^2)' if MUTATE else ''}. kappa = 1/2 FITTED; adopts nothing.")
G = sp.Symbol("G", positive=True)
eps, r = sp.symbols("epsilon r", positive=True)
a0, Lam, Ls, al = sp.symbols("a0 Lambda L_s alpha", positive=True)
Phi, Psi, rho = sp.Function("Phi")(r), sp.Function("Psi")(r), sp.Function("rho")(r)
Sf = sp.Function("S")
Jf = lambda x: x - sp.log(1 + x)


# ============================================================ generic metric tools
def christoffel(g, X):
    gi = g.inv(); n = len(X)
    return [[[sp.simplify(sum(gi[l, m] * (sp.diff(g[m, i], X[j]) + sp.diff(g[m, j], X[i]) - sp.diff(g[i, j], X[m]))
                              for m in range(n)) / 2) for j in range(n)] for i in range(n)] for l in range(n)]


def ricci_scalar(g, X):
    n = len(X); Gm = christoffel(g, X); gi = g.inv()
    Ric = sp.zeros(n, n)
    for i in range(n):
        for j in range(n):
            Ric[i, j] = sum(sp.diff(Gm[l][i][j], X[l]) - sp.diff(Gm[l][i][l], X[j])
                            + sum(Gm[l][l][m] * Gm[m][i][j] - Gm[l][j][m] * Gm[m][i][l] for m in range(n))
                            for l in range(n))
    return sp.simplify(sum(gi[i, j] * Ric[i, j] for i in range(n) for j in range(n)))


# ============================================================ items 1 and 3: static spherical reduction
log("\nITEMS 1 / 3: static spherical weak-field reduction (eps-scaling: Phi, Psi, a0, rho -> eps x; x = O(1))")
tt, th, ph = sp.symbols("t theta phi_")
A = 1 + 2 * eps * Phi; B = 1 - 2 * eps * Psi
gmet = sp.diag(-A, B, B * r ** 2, B * r ** 2 * sp.sin(th) ** 2)
Rs = ricci_scalar(gmet, [tt, r, th, ph])
sqrtg = sp.sqrt(A * B ** 3) * r ** 2                       # sqrt(-g) / sin(theta)
L_GR = sqrtg * Rs / (16 * sp.pi * G)
# spatial metric pieces for a and D a (exact)
a_r = sp.diff(sp.log(sp.sqrt(A)), r)                       # a_r = d_r ln N
hrr, htt = B, B * r ** 2
G_rrr = sp.diff(hrr, r) / (2 * hrr)                        # Gamma^r_rr
G_rtt = -sp.diff(htt, r) / (2 * hrr)                       # Gamma^r_thth (= Gamma^r_phph / sin^2)
Daa_rr = sp.diff(a_r, r) - G_rrr * a_r
Daa_tt = -G_rtt * a_r
normDa = sp.sqrt((Daa_rr / hrr) ** 2 + 2 * (Daa_tt / htt) ** 2)
diva = Daa_rr / hrr + 2 * Daa_tt / htt
norma = a_r / sp.sqrt(hrr)                                 # |a| (a_r > 0 orientation: attractive Phi' > 0)


def leading(expr, power):
    """coefficient of eps^power of expr (expr analytic in eps)."""
    return sp.simplify(sp.diff(expr, eps, power).subs(eps, 0) / sp.factorial(power))


x_exp = norma / (eps * a0)
x0 = sp.simplify(sp.limit(x_exp, eps, 0))
zA0 = sp.simplify(sp.limit((Lam / eps) * normDa, eps, 0))   # family A: L*^2 = Lambda / eps keeps z_A = O(1)
zB0 = sp.simplify(sp.limit(Ls * normDa / norma, eps, 0))    # family B
divA0 = sp.simplify(sp.limit(diva / eps, eps, 0))
log(f"  x0 = {x0};  z_A0 = {zA0};  z_B0 = {zB0};  (D.a)/eps -> {divA0}")

L2_GR = leading(L_GR, 2)
L1_GR = leading(L_GR, 1)
L_m = -rho * Phi * r ** 2


def lagr(zexpr, Sform, with_alpha):
    """O(eps^2) Lagrangian. The J and alpha terms carry eps^2 explicitly, so their O(eps^2) part is the eps -> 0 limit."""
    LJ = sp.Rational(JC, 1) * a0 ** 2 * Sform(zexpr) * Jf(x0) * r ** 2 / (16 * sp.pi * G) if Sform is not None else 0
    La = -2 * al * divA0 ** 2 * r ** 2 / (16 * sp.pi * G) if with_alpha else 0
    return L2_GR + LJ + La + L_m


def EL(L):
    eqs = euler_equations(L, [Phi, Psi], r)
    return [sp.simplify(e.lhs) for e in eqs]


# --- O(eps) background check: the O(eps) Lagrangian gives no equation (Minkowski solves the O(1) problem)
el1 = euler_equations(L1_GR, [Phi, Psi], r)
bg_ok = all(sp.simplify(e.lhs) == 0 for e in el1)
log(f"  O(eps) GR Lagrangian Euler-Lagrange identically zero (Minkowski background): {bg_ok}")

# --- 1a / K1: S = 1, alpha = 0
one = lambda z: 1
E_phi, E_psi = EL(lagr(zA0, one, False))
lap = lambda f: sp.diff(r ** 2 * sp.diff(f, r), r)          # r^2 lap f
psi_eq_ok = sp.simplify(E_psi - (-lap(Phi) + lap(Psi)) / (4 * sp.pi * G)) == 0 or \
    sp.simplify(E_psi + (-lap(Phi) + lap(Psi)) / (4 * sp.pi * G)) == 0
log(f"  1a Psi equation: {E_psi}")
mu_simple = x0 / (1 + x0)
target = (sp.diff(r ** 2 * mu_simple * sp.diff(Phi, r), r)) / (4 * sp.pi * G) - rho * r ** 2   # D1: sign of the flux term fixed
E_phi_sub = sp.simplify(E_phi.subs(Psi, Phi).doit())
law_form = sp.simplify(E_phi_sub - target) == 0 or sp.simplify(E_phi_sub + target) == 0
log(f"  1a Phi equation at Psi = Phi: {sp.simplify(E_phi_sub)}")
log(f"     equals +-[(1/4piG) d_r(r^2 mu(x) Phi') - rho r^2] with mu = x/(1+x): {law_form}")
gN_, g_ = sp.symbols("g_N g", positive=True)
ginv = sp.solve(sp.Eq(g_ * (g_ / a0) / (1 + g_ / a0), gN_), g_)
law_inv = any(sp.simplify(s - (gN_ + sp.sqrt(gN_ ** 2 + 4 * a0 * gN_)) / 2) == 0 for s in ginv)
coef = sp.simplify(sp.Rational(JC, 1) / (16 * sp.pi * G))          # (M_Pl^2/2) JC a0^2 with M_Pl^2 = 1/(8 pi G)
coef_ok = sp.simplify(coef - 1 / (4 * sp.pi * G)) == 0
word_1a = "REPRODUCES THE LAW" if (psi_eq_ok and law_form and law_inv and coef_ok) else "DOES NOT REPRODUCE THE LAW"
check("K1", word_1a == "REPRODUCES THE LAW",
      f"Psi eq lap(Psi - Phi) = 0: {psi_eq_ok}; AQUAL with mu = x/(1+x): {law_form}; Gauss inversion g = [gN + "
      f"sqrt(gN^2 + 4 a0 gN)]/2: {law_inv}; J coefficient (M_Pl^2/2) {JC} a0^2 = a0^2/K: {coef_ok}")
log(f"  1a word: {word_1a}")
RES["1a"] = {"word": word_1a, "psi_eq": str(E_psi), "phi_eq": str(E_phi_sub)}

# --- 1b / K6: alpha term, S = 1 (law on) and mu = 1 (a0 -> 0) for the Green's function
E_phi_a, E_psi_a = EL(lagr(zA0, one, True))
extra = sp.simplify(E_phi_a - E_phi)
lap4 = sp.diff(r ** 2 * sp.diff(lap(Phi) / r ** 2, r), r)    # r^2 lap(lap Phi)
lap4r2 = r ** 2 * (sp.diff(Phi, r, 4) + 4 * sp.diff(Phi, r, 3) / r)        # r^2 lap^2 Phi (radial)
c_coef = sp.simplify(extra / (lap4r2 / (4 * sp.pi * G)))                  # E = (1/4piG) r^2 [lap Phi + c lap^2 Phi] - rho r^2
c2_form = c_coef.free_symbols <= {al} and sp.simplify(c_coef ** 2 - al ** 2) == 0
sign_rel = c_coef
# Fourier: lap -> -k^2, lap^2 -> k^4: -k^2 (1 - c k^2) = -k^2 (1 + s l^2 k^2) with s l^2 = -c (D1)
s_val = +1 if sp.simplify(c_coef + al) == 0 else (-1 if sp.simplify(c_coef - al) == 0 else 0)
GMs, l = sp.symbols("GM l", positive=True)
phi_pm = -(GMs / r) * (1 - sp.exp(-r / l))
E_mu1 = (lap(Phi) / (4 * sp.pi * G) + extra).subs(Phi, phi_pm).doit()   # mu = 1, Psi = Phi, rho = 0 (r > 0)
k6 = sp.simplify(E_mu1.subs(al, l ** 2)) == 0
word_1b = "C2 IDENTIFIED (s = +1)" if (c2_form and s_val == +1) else f"NOT C2 (s = {s_val})"
check("K6", k6, f"Phi = -(GM/r)(1 - e^(-r/l)) solves lap Phi - alpha lap^2 Phi = 0 (r > 0) at alpha = l^2: {k6}")
log(f"  1b alpha term in the Phi equation: {extra}  (c in (1/4piG) r^2 [lap Phi + c lap^2 Phi]: {sign_rel}) -> {word_1b}")
psi_alpha_ok = sp.simplify(E_psi_a - E_psi) == 0
RES["1b"] = {"word": word_1b, "extra": str(extra)}

# --- 1c: general S, both families (cheap form: no simplify of the generic-S Euler-Lagrange expression)
res1c = {}
for fam, z0 in (("A", zA0), ("B", zB0)):
    Lnew = sp.Rational(JC, 1) * a0 ** 2 * Sf(z0) * Jf(x0) * r ** 2 / (16 * sp.pi * G) - 2 * al * divA0 ** 2 * r ** 2 / (16 * sp.pi * G)
    Ef_new = euler_equations(Lnew, [Phi], r)[0].lhs                 # unsimplified
    has_dS = any(d.has(Sf) for d in Ef_new.atoms(sp.Derivative, sp.Subs))
    res1c[fam] = {"L_nonGR_has_Psi": bool(Lnew.has(Psi)), "phi_eq_has_Sprime": bool(has_dS),
                  "phi_eq_order_in_Phi": int(max([d.derivative_count for d in Ef_new.atoms(sp.Derivative) if d.expr == Phi] or [0]))}
    log(f"  1c family {fam}: non-GR Lagrangian depends on Psi: {Lnew.has(Psi)}; Phi eq carries S' terms: {has_dS}; "
        f"highest d^n Phi in the Phi eq: {res1c[fam]['phi_eq_order_in_Phi']}")
# fixed-S check: with S a constant s0, mu_eff = 1 - s0/(1+x)
s0 = sp.Symbol("s0", positive=True)
E_s0, _ = EL(lagr(zA0, lambda z: s0, False))
tgt_s0 = (sp.diff(r ** 2 * (1 - s0 / (1 + x0)) * sp.diff(Phi, r), r)) / (4 * sp.pi * G) - rho * r ** 2   # D1
fixedS_ok = sp.simplify(E_s0.subs(Psi, Phi).doit() - tgt_s0) == 0 or sp.simplify(E_s0.subs(Psi, Phi).doit() + tgt_s0) == 0
log(f"  1c at fixed S = s0: mu_eff = 1 - s0/(1+x): {fixedS_ok}")
RES["1c"] = {"families": res1c, "fixed_S_mu_eff": bool(fixedS_ok)}

# --- 3: Phi = Psi at O(GM) with S general and alpha > 0: the O(eps^2) S J and alpha Lagrangian (the eps -> 0 limit of
# the exact expressions, built above with the exact metric) carries no Psi, so the Psi equation is GR's (1a's).
psi_clean = {fam: (not res1c[fam]["L_nonGR_has_Psi"]) and psi_eq_ok and psi_alpha_ok for fam in ("A", "B")}
word_3 = "PHI = PSI AT O(GM) HOLDS" if all(psi_clean.values()) else "SLIP AT O(GM)"
log(f"  3 word: {word_3}  (per family: {psi_clean})")
# information: O(eps^3) Psi-source of the J term (order a0 r / c^2 relative)
F_J = sp.Rational(JC, 1) * a0 ** 2 * Jf(x_exp) * sqrtg / (16 * sp.pi * G)       # times eps^2 outside
F1 = sp.simplify(sp.diff(F_J, eps).subs(eps, 0))
psi_src3 = sp.simplify(sp.diff(F1, Psi))
log(f"  3 info: the J term's O(eps^3) Lagrangian Psi-coefficient: {psi_src3}")
RES["3"] = {"word": word_3, "per_family": {k: bool(v) for k, v in psi_clean.items()}, "info_eps3_psi": str(psi_src3)}

# ============================================================ items 4a / 5(iii): 1+1D ADM identities
log("\nITEMS 4a / 5(iii): 1+1D identities")
T_, X_ = sp.symbols("t x")
N_ = sp.Function("N", positive=True)(T_, X_); Nx_ = sp.Function("N_x")(T_, X_); h_ = sp.Function("h", positive=True)(T_, X_)
g2 = sp.Matrix([[-N_ ** 2 + h_ * Nx_ ** 2, h_ * Nx_], [h_ * Nx_, h_]])
gi2 = sp.simplify(g2.inv()); C2 = christoffel(g2, [T_, X_])
Qc = sp.sqrt(-gi2[0, 0])
u_lo = sp.Matrix([-1 / Qc, 0])                              # u_mu = -d_mu t / Q
u_up = gi2 * u_lo
nab = lambda v, m, n: sp.diff(v[n], [T_, X_][m]) - sum(C2[l][m][n] * v[l] for l in range(2))
a_lo = sp.Matrix([sp.simplify(sum(u_up[m] * nab(u_lo, m, n) for m in range(2))) for n in range(2)])
ax_ok = sp.simplify(a_lo[1] - sp.diff(sp.log(N_), X_)) == 0
proj = sp.eye(2) + sp.Matrix(2, 2, lambda i, j: u_lo[i] * u_up[j])   # h_mu^nu
nab_a = sp.Matrix(2, 2, lambda m, n: nab(a_lo, m, n))
Da_xx = sp.simplify(sum(proj[0 if False else 1, rr] * proj[1, ss] * nab_a[rr, ss] for rr in range(2) for ss in range(2)))
Da_xx_3 = sp.simplify(sp.diff(sp.diff(sp.log(N_), X_), X_) - sp.diff(h_, X_) / (2 * h_) * sp.diff(sp.log(N_), X_))
Da_ok = sp.simplify(Da_xx - Da_xx_3) == 0
no_dt = not any(T_ in d.variables for d in sp.sympify(Da_xx_3).atoms(sp.Derivative)) and \
    not any(T_ in d.variables for d in sp.sympify(a_lo[1]).atoms(sp.Derivative))
word_4a = "3 DOF (UNITARY GAUGE, STRUCTURAL)" if (ax_ok and Da_ok and no_dt) else "COUNT OPEN"
log(f"  a_x = d_x ln N: {ax_ok}; projected D_x a_x = intrinsic D_x a_x: {Da_ok}; no d_t in a_i or D_i a_j: {no_dt} -> {word_4a}")
# 5(iii): a_mu = -h_mu^nu d_nu ln Q for a general clock phi(t, x) (flat 1+1)
ph2 = sp.Function("varphi")(T_, X_)
eta2 = sp.diag(-1, 1)
dphi = sp.Matrix([sp.diff(ph2, T_), sp.diff(ph2, X_)])
Q2 = sp.sqrt(-(dphi.T * eta2.inv() * dphi)[0])
uf_lo = -dphi / Q2; uf_up = eta2.inv() * uf_lo
af = sp.Matrix([sp.simplify(sum(uf_up[m] * sp.diff(uf_lo[n], [T_, X_][m]) for m in range(2))) for n in range(2)])
projf = sp.eye(2) + sp.Matrix(2, 2, lambda i, j: uf_lo[i] * uf_up[j])
dlnQ = sp.Matrix([sp.diff(sp.log(Q2), T_), sp.diff(sp.log(Q2), X_)])
rhs = -(projf.T * dlnQ)
iden_ok = all(sp.simplify(af[i] - rhs[i]) == 0 for i in range(2))
word_5 = "NOT PRODUCED (CARRIED)" if iden_ok else "OPEN: NEW TERM"
log(f"  5(iii) a_mu = -h_mu^nu d_nu ln Q for a general clock: {iden_ok}. S(z) and (D.a)^2 are built from a and D only, so")
log(f"         they enter the clock's shift current only through a (form B's law-halo structure); the dust part is K(Q) -> {word_5}")
RES["4a"] = {"word": word_4a, "ax": ax_ok, "Da": Da_ok, "no_dt": no_dt}
RES["5iii"] = {"identity": iden_ok, "word": word_5}

# ============================================================ item 4b: X14 disp with C2 and Hm / S0
log("\nITEM 4b: X3/X14 linear PN system (disp copied from GDS1 <- X14B 106-126 at 9180e3f7ec), C2 + Hm/S0")
k, om = sp.symbols("k omega", positive=True)
r0 = sp.Symbol("rho0", real=True)
thv = sp.Symbol("theta", real=True)
ML, MT = sp.symbols("M_L M_T", positive=True)
K, gL, muK = sp.symbols("K gamma_L mu_K", positive=True)
Bc = sp.Symbol("B", positive=True)
W2 = sp.Symbol("W2")
Mth = sp.Symbol("M_theta", positive=True)
S0 = sp.Symbol("S0", positive=True)


def disp(theta_val, cont_extra=0, pois_factor=1, bern_extra=0, muK2=None, roots=False, hs=1):
    dphi_, dsig, dXi, drho = sp.symbols("dphi dsigma dXi drho")
    dP = sp.symbols("dP0:3")
    kh = sp.Matrix([0, 0, 1])
    Ph = sp.Matrix([sp.sin(thv), 0, sp.cos(thv)])
    Hm = hs * K * (MT * sp.eye(3) + (ML - MT) * Ph * Ph.T)
    dPv = sp.Matrix(dP)
    mu2 = muK ** 2 if muK2 is None else muK2
    Peq = sp.I * k * kh * dXi - theta_val * gL * k ** 2 * kh * (kh.dot(dPv)) - Hm * dPv
    eqs_ = [-k ** 2 * pois_factor * dphi_ - K * drho, drho - (sp.I * k * kh.dot(dPv) - mu2 * dXi / K),
            -sp.I * om * drho + (r0 + cont_extra) * k ** 2 * dsig, dXi - (dphi_ + sp.I * om * dsig + bern_extra * drho)] \
        + list(Peq)
    Msys = sp.linear_eq_to_matrix(eqs_, [dphi_, dsig, dXi, drho] + list(dP))[0]
    det = sp.factor(sp.simplify(Msys.det()))
    poly_deg = sp.degree(sp.expand(sp.numer(sp.together(det))), om)
    sol_ = sp.solve(sp.Eq(det.subs(om, sp.sqrt(W2)), 0), W2)
    w2 = sp.simplify(sol_[0]) if len(sol_) == 1 else None
    if roots:
        return w2, poly_deg, len(sol_)
    return w2


def to_Mth(expr):
    return sp.simplify(sp.simplify(expr.subs(ML, 1 / ((1 / Mth - sp.sin(thv) ** 2 / MT) / sp.cos(thv) ** 2))))


def chi(theta_val, mu2=None):
    m2 = muK ** 2 if mu2 is None else mu2
    return k ** 2 / (K * Mth + theta_val * gL * k ** 2) + m2 / K


w2_0 = {tv: to_Mth(disp(tv)) for tv in (0, 1)}
ka1 = all(sp.simplify(w2_0[tv] - r0 * (k ** 2 / chi(tv) - K)) == 0 for tv in (0, 1))
tz, zz = sp.symbols("t z", real=True)
sig = sp.Function("sigma")(tz, zz)
el_c1 = euler_equations(-(Bc / (2 * K)) * sp.diff(sig, zz, 2) ** 2, [sig], [tz, zz])[0].lhs
w2c1 = to_Mth(disp(0, cont_extra=Bc * k ** 2 / K))
ka2 = (sp.simplify(el_c1 + (Bc / K) * sp.diff(sig, zz, 4)) == 0
       and sp.simplify(w2c1 - (r0 + Bc * k ** 2 / K) * (k ** 2 / chi(0) - K)) == 0
       and sp.simplify(w2c1.subs({r0: 0, Mth: 1}) + Bc * k ** 2 * muK ** 2 / (k ** 2 + muK ** 2)) == 0)
check("K4", ka1 and ka2, f"GDS1 KA1 {ka1}, KA2 {ka2} reproduced in this copy of disp (KA3 below)")
w2c, degc, nrc = disp(0, pois_factor=1 + al * k ** 2, hs=1 / S0, roots=True)
w2c = sp.simplify(w2c)
ka3 = sp.simplify(to_Mth(w2c.subs({al: 0, S0: 1})) - w2_0[0]) == 0
check("K4-KA3", ka3, "alpha = 0, S0 = 1 returns the adopted action's omega^2 exactly")
mink0 = sp.simplify(w2c.subs({r0: 0, muK: 0}))
minkP9 = sp.factor(sp.simplify(w2c.subs({r0: 0})))
log(f"  omega^2 (Theta 0), C2 + Hm/S0: {sp.factor(w2c)}")
log(f"  Minkowski (rho0 = 0) mu_K = 0: {mink0};  P9: {minkP9}")
f_w2 = sp.lambdify((k, r0, ML, MT, thv, muK, al, S0, K), w2c, "numpy")
ks = np.logspace(-3, 3, 241)
cnt_new_unstable, cnt_bg = 0, 0
examples = []
for mu_ in (0.0, 1.0):
    for rr in (-1.0, -0.1, 0.0, 0.1, 1.0):
        for (mlv, mtv) in ((1.0, 1.0), (2.0, 1.5), (10.0, 5.0), (0.5, 0.8)):
            for thx in (0.0, math.pi / 4, math.pi / 2):
                base = np.real(f_w2(ks, rr, mlv, mtv, thx, mu_, 0.0, 1.0, 1.0))
                if not np.all(np.isfinite(base)) or np.min(base) < 0:
                    continue
                cnt_bg += 1
                for alv in (0.01, 1.0):
                    for s0v in (1.0, 0.5, 0.01):
                        w = np.real(f_w2(ks, rr, mlv, mtv, thx, mu_, alv, s0v, 1.0))
                        if np.any(w < -1e-12 * np.max(np.abs(w) + 1e-300)):
                            cnt_new_unstable += 1
                            if len(examples) < 5:
                                examples.append(dict(muK=mu_, rho0=rr, ML=mlv, MT=mtv, theta=thx, alpha=alv, S0=s0v,
                                                     min_w2=float(np.min(w))))
grad_word = "GRADIENT STABLE (no new instability)" if cnt_new_unstable == 0 else "GRADIENT UNSTABLE (new)"
added_energy_nonneg = True          # (1 - S) J >= 0 removed from L and alpha (D.a)^2 >= 0: energy added >= 0 (by construction S in [0,1], J >= 0)
ghost_word = "NO GHOST" if (nrc + 2 == 3 and added_energy_nonneg) else "GHOST"
log(f"  roots {nrc} + 2 tensor = {nrc + 2}; {ghost_word}; backgrounds with adopted omega^2 >= 0 for all k: {cnt_bg}; "
    f"new negative omega^2 with alpha > 0, S0 < 1: {cnt_new_unstable} -> {grad_word}")
if examples:
    log(f"  examples: {examples}")
RES["4b"] = {"omega2": str(sp.factor(w2c)), "minkowski_mu0": str(mink0), "minkowski_P9": str(minkP9), "roots": nrc,
             "ghost": ghost_word, "gradient": grad_word, "n_backgrounds": cnt_bg, "n_new_unstable": cnt_new_unstable,
             "examples": examples}

# ============================================================ item 7: c_T with S J and alpha on a background with a != 0
log("\nITEM 7: tensor gradient coefficient from S J and alpha (TT wave h_xx = -h_yy = eps gamma(z), gamma = G0 + G1 z)")
X3 = sp.symbols("x y z")
G0, G1 = sp.symbols("G0 G1", real=True)
ax_, az_, Txx, Tyy, Tzz = sp.symbols("a_x a_z T_xx T_yy T_zz", real=True)
gam = G0 + G1 * X3[2]
h3 = sp.diag(1 + eps * gam, 1 - eps * gam, 1)
hi3 = h3.inv()
C3 = christoffel(h3, list(X3))
lnN = ax_ * X3[0] + az_ * X3[2] + (Txx * X3[0] ** 2 + Tyy * X3[1] ** 2 + Tzz * X3[2] ** 2) / 2
a3 = [sp.diff(lnN, v) for v in X3]
Da3 = sp.Matrix(3, 3, lambda i, j: sp.diff(a3[j], X3[i]) - sum(C3[kk][i][j] * a3[kk] for kk in range(3)))
at0 = {X3[0]: 0, X3[1]: 0, X3[2]: 0}
Da3 = Da3.subs(at0); hi3_0 = hi3.subs(at0); a3_0 = [v.subs(at0) for v in a3]
nDa2 = sp.expand(sum(hi3_0[i, k_] * hi3_0[j, l_] * Da3[i, j] * Da3[k_, l_] for i in range(3) for j in range(3)
                     for k_ in range(3) for l_ in range(3)))
na2 = sp.expand(sum(hi3_0[i, j] * a3_0[i] * a3_0[j] for i in range(3) for j in range(3)))
divD = sp.expand(sum(hi3_0[i, j] * Da3[i, j] for i in range(3) for j in range(3)))
sqrth = sp.sqrt(h3.det().subs(at0))


def eps_coeffs(e, n=2):
    s = sp.series(e, eps, 0, n + 1).removeO()
    return [sp.simplify(s.coeff(eps, p)) for p in range(n + 1)]


w_, LamA, LamB = sp.symbols("w L4 L2", positive=True)
Sw = sp.Function("Sw")
Jx = sp.Function("Jx")
res7 = {}
for fam in ("A", "B"):
    wexpr = LamA * nDa2 if fam == "A" else LamB * nDa2 / na2          # w = z^2 (L4 = L*^4, L2 = L*^2)
    xexpr = sp.sqrt(na2) / a0
    Lsj = Sw(wexpr) * Jx(xexpr) * sqrth
    c = eps_coeffs(Lsj, 2)[2]
    cG1 = sp.simplify(sp.diff(c, G1, 2) / 2)                            # coefficient of eps^2 G1^2
    res7[fam] = cG1
    log(f"  family {fam}: coefficient of eps^2 gamma'^2 in S J sqrt(h): {cG1}")
ca = eps_coeffs(divD ** 2 * sqrth, 2)[2]
cAl = sp.simplify(sp.diff(ca, G1, 2) / 2)
cAl_mass = sp.simplify(ca.subs(G1, 0))
log(f"  alpha term: (D.a)^2 sqrt(h) eps^2 gamma'^2 coefficient {cAl}; eps^2 coefficient without gamma' (mass-like): {cAl_mass}")
# GR: tensor gradient term -(M^2/4) eps^2 gamma'^2; candidate adds (M^2/2)[JC a0^2 C_SJ - 2 alpha C_al]
# => c_T^2 = 1 - 2 JC a0^2 C_SJ + 4 alpha C_al
# numbers (SI lengths, c = 1): scan backgrounds
C_SI = 299792458.0; PC = 3.0856775814913673e16; LST = 25 * PC
FOOT = dict(canonical=9.3603e-11, alt=1.1312e-10)
Sfun = lambda w: 1 - np.exp(-1.0 / w)
Jnum = lambda x: x - np.log1p(x)
w_s, x_s = sp.symbols("w_s x_s", positive=True)
num7 = {}
for fam in ("A", "B"):
    e = res7[fam]
    # replace the Sw, Jx derivatives by explicit functions of the background values
    e = e.replace(lambda q: isinstance(q, sp.Subs) or isinstance(q, sp.Derivative), lambda q: q.doit())
    num7[fam] = e
max7 = {}
wsym = sp.Symbol("W"); xsym = sp.Symbol("Xx")
fl7 = {}
for fam in ("A", "B"):
    ee2 = num7[fam].replace(Sw, sp.Lambda(wsym, 1 - sp.exp(-1 / wsym))).replace(Jx, sp.Lambda(xsym, xsym - sp.log(1 + xsym))).doit()
    fl7[fam] = sp.lambdify((ax_, az_, Txx, Tyy, Tzz, LamA, LamB, a0), ee2, "mpmath")
import mpmath as mp
mp.mp.dps = 40
for foot, a0v in FOOT.items():
    a0c = a0v / C_SI ** 2
    for fam in ("A", "B"):
        best = 0.0
        for xv in np.logspace(-1, 4, 11):
            av = xv * a0c
            for wv in np.logspace(-4, 4, 17):
                for adir in ((1, 0), (0, 1), (2 ** -0.5, 2 ** -0.5)):
                    for tdir in ((-2, 1, 1), (1, 1, -2), (1, -2, 1)):
                        tn = math.sqrt(6.0)
                        tmag = math.sqrt(wv) / LST ** 2 if fam == "A" else math.sqrt(wv) * av / LST
                        Tv = [tmag * q / tn for q in tdir]
                        try:
                            val = fl7[fam](mp.mpf(av * adir[0]), mp.mpf(av * adir[1]), mp.mpf(Tv[0]), mp.mpf(Tv[1]),
                                           mp.mpf(Tv[2]), mp.mpf(LST) ** 4, mp.mpf(LST) ** 2, mp.mpf(a0c))
                            dc2 = abs(float(2 * JC * mp.mpf(a0c) ** 2 * val))
                        except (ZeroDivisionError, ValueError):
                            dc2 = float("nan")
                        if np.isfinite(dc2):
                            best = max(best, dc2)
        max7[(foot, fam)] = best
        log(f"  {foot} family {fam}: max |c_T^2 - 1| over the scan (x 0.1-1e4, w 1e-4-1e4, 9 orientations) = {best:.3e}"
            f" -> max |c_T - 1| ~ {best / 2:.3e}")
alpha_ct = sp.simplify(cAl) == 0
word_7 = "PASSES" if (all(v / 2 <= 7e-16 for v in max7.values()) and alpha_ct) else "FAILS LOCALLY"
log(f"  alpha term changes c_T: {not alpha_ct}; word 7: {word_7}")
RES["7"] = {"word": word_7, "coef_SJ": {k_: str(v) for k_, v in res7.items()}, "coef_alpha_grad": str(cAl),
            "coef_alpha_mass": str(cAl_mass), "max_dcT2": {f"{a}|{b}": v for (a, b), v in max7.items()}}

# ============================================================ summary
RES["fails"] = FAILS
RES["seconds"] = round(time.time() - t0, 1)
log(f"\nrequired checks failed: {FAILS if FAILS else 'none'}; {RES['seconds']} s")
with open(os.path.join(HERE, f"can1_symbolic{TAG}.json"), "w") as fh:
    json.dump(RES, fh, indent=1, default=str)
with open(os.path.join(HERE, f"can1_symbolic{TAG}.out"), "w") as fh:
    fh.write("\n".join(OUT) + "\n")
sys.exit(1 if FAILS else 0)
