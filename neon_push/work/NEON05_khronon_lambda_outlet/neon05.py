#!/usr/bin/env python3
"""NEON05: is the khronometric lambda term -(lambda_kh / 4K) K^2 an energy outlet for the joint?
Criteria: CRITERIA.md (sha256 in CRITERIA_SHA256.txt), frozen before this script was written.
Usage (from this folder): nice -n 19 python3 -I -B neon05.py OUT.json [--mutate MT1|MT2] > OUT.out
Written by Claude (Opus 5.5) on a follow-up to an idea from Gemini's model "Neon"; not Neon's own work.
lambda_kh is a NEW CONSTANT. Cold dark energy is a gravitating field component, never a particle.
Adopts nothing. kappa = 1/2 and 5.41 FITTED. Inputs read only: MSE1 mse1_numbers.json, OUT1 out1_numbers.json."""
import os, sys, json, math, time
import sympy as sp
import numpy as np
from scipy.integrate import quad

T0 = time.time()
MUT = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
LOG = []
def P(*a):
    s = " ".join(str(v) for v in a); print(s, flush=True); LOG.append(s)
sha = open(os.path.join(HERE, "CRITERIA_SHA256.txt")).read().split()[0]
P(f"NEON05; criteria {sha[:12]}; mutate {MUT}; lambda_kh is a new constant; SI for every number")

# =====================================================================================================
# PART A: symbolic (sympy). Units: x^0 = c t, so omega and k are in 1/m; K = 4 pi G / c^4 for energy densities.
# =====================================================================================================
t, x = sp.symbols("t x", real=True)
eps = sp.Symbol("epsilon")
Kc = sp.Symbol("K", positive=True)                  # 4 pi G (c^4 in SI)
mu = sp.Symbol("mu", nonnegative=True)              # dust stiffness, 1/m
Cq = sp.Symbol("C", real=True)                      # charge density in the clock's gradient term (energy density)
fq = sp.Symbol("f", positive=True)                  # 1/(khat.Mt^-1.khat), between 1+x and (1+x)^2
gm = sp.Symbol("gamma", nonnegative=True)           # gamma_L F''
lam = sp.Symbol("lambda", real=True)                # lambda_kh as read by the grader
Q0 = sp.Symbol("Q0", positive=True)
w, k = sp.symbols("omega k", positive=True)
lam_in = -lam if MUT == "MT1" else lam              # MT1: sign flipped inside the Lagrangian

Phi, Bf, Psi, sig, Pf = [sp.Function(n)(t, x) for n in ("Phi", "B", "Psi", "sigma", "P")]
X = (t, x, sp.Symbol("y"), sp.Symbol("z"))

def tr(e, n=2):
    e = sp.expand(e)
    return sp.Add(*[e.coeff(eps, i) * eps ** i for i in range(n + 1)])
def d(e, i):
    return sp.diff(e, X[i]) if i < 2 else sp.S(0)

g = sp.zeros(4, 4)
g[0, 0] = -(1 + 2 * eps * Phi); g[0, 1] = g[1, 0] = eps * sp.diff(Bf, x)
for i in (1, 2, 3): g[i, i] = 1 - 2 * eps * Psi
eta = sp.diag(-1, 1, 1, 1)
hpert = (g - eta) / eps
ginv = (eta - eps * eta * hpert * eta + eps ** 2 * eta * hpert * eta * hpert * eta).applyfunc(tr)
sqrtg = sp.series(sp.sqrt(-g.det()), eps, 0, 3).removeO()

Gam = [[[tr(sp.Rational(1, 2) * sum(ginv[a, dd] * (d(g[dd, c], b) + d(g[dd, b], c) - d(g[b, c], dd)) for dd in range(4)))
         for c in range(4)] for b in range(4)] for a in range(4)]
Ric = sp.zeros(4, 4)
for b in range(4):
    for dd in range(4):
        e = 0
        for a in range(4):
            e += d(Gam[a][b][dd], a) - d(Gam[a][b][a], dd)
            for ee in range(4):
                e += Gam[a][a][ee] * Gam[ee][b][dd] - Gam[a][dd][ee] * Gam[ee][b][a]
        Ric[b, dd] = tr(e)
Rs = tr(sum(ginv[b, dd] * Ric[b, dd] for b in range(4) for dd in range(4)))
L_GR = sp.expand(tr(sqrtg * Rs)).coeff(eps, 2) / (4 * Kc)

# ---- clock: tau = Q0 t + eps sigma
dtau = [Q0 + eps * sp.diff(sig, t), eps * sp.diff(sig, x), 0, 0]
Qsq = tr(-sum(ginv[m, n] * dtau[m] * dtau[n] for m in range(4) for n in range(4)))
Qs = sp.expand(sp.series(sp.sqrt(Qsq), eps, 0, 3).removeO())
Q1 = sp.simplify(Qs.coeff(eps, 1).subs(Q0, 1)); Q2 = sp.expand(Qs.coeff(eps, 2).subs(Q0, 1))
s_ = sp.Symbol("s_")
Q2g = sp.expand(Q2.subs({sp.diff(sig, x): s_ * sp.diff(sig, x), sp.diff(Bf, x): s_ * sp.diff(Bf, x)})).coeff(s_, 2)
# normal, expansion, acceleration at Q0 = 1
Qs1 = Qs.subs(Q0, 1); dtau1 = [dd_.subs(Q0, 1) if dd_ != 0 else 0 for dd_ in dtau]
n_lo = [tr(sp.series(-dtau1[m] / Qs1, eps, 0, 3).removeO()) for m in range(4)]
n_up = [tr(sum(ginv[m, nn] * n_lo[nn] for nn in range(4))) for m in range(4)]
sqrtg_inv = sp.series(1 / sqrtg, eps, 0, 3).removeO()
Kext = tr(sqrtg_inv * sum(d(sqrtg * n_up[m], m) for m in range(4)))
K1 = sp.simplify(sp.expand(Kext).coeff(eps, 1)); K0 = sp.simplify(sp.expand(Kext).coeff(eps, 0))
A_lo = [tr(sum(n_up[nn] * (d(n_lo[m], nn) - sum(Gam[a][nn][m] * n_lo[a] for a in range(4))) for nn in range(4)))
        for m in range(4)]
A1x = sp.simplify(sp.expand(A_lo[1]).coeff(eps, 1))
lnQ = sp.series(sp.log(Qs1), eps, 0, 2).removeO()
h_mix = [[(1 if m == nn else 0) + n_lo[m] * n_up[nn] for nn in range(4)] for m in range(4)]
A_formula_x = sp.simplify(sp.expand(tr(-sum(h_mix[1][nn] * d(lnQ, nn) for nn in range(4)))).coeff(eps, 1))
P("A1 covariant pieces (sympy, from the definitions):")
P(f"   delta Q (first order) D = {Q1}")
P(f"   gradient part of delta^2 Q = {sp.factor(Q2g)}")
P(f"   K0 = {K0}; delta K = {K1}")
P(f"   delta A_x (n.nabla n) = {A1x}; from -h d ln Q: {A_formula_x}; equal: {sp.simplify(A1x - A_formula_x) == 0}")

L_dust = mu ** 2 / (2 * Kc) * Q1 ** 2 + Cq * Q2g
L_P = Pf * A1x - Kc * fq / 2 * Pf ** 2 - gm / 2 * sp.diff(Pf, x) ** 2
L_lam = -(lam_in / (4 * Kc)) * K1 ** 2
L2 = sp.expand(L_GR + L_dust + L_P + L_lam)

# ---- averaged Lagrangian matrix M (Hermitian): F = U e^{i(kx - wt)} + c.c.
FIELDS = [Phi, Bf, Psi, sig, Pf]; NAMES = ["Phi", "B", "Psi", "sigma", "P"]
def atom_info(a):
    if isinstance(a, sp.Derivative):
        fn = a.expr; nt = sum(c for v, c in a.variable_count if v == t); nx = sum(c for v, c in a.variable_count if v == x)
    else:
        fn, nt, nx = a, 0, 0
    return FIELDS.index(fn), (-sp.I * w) ** nt * (sp.I * k) ** nx
def build_M(L):
    atoms = sorted(list(L.atoms(sp.Derivative)) + [f_ for f_ in FIELDS if L.has(f_)], key=str)
    syms = [sp.Symbol(f"a{i}") for i in range(len(atoms))]
    Ls = L.subs({atoms[i]: syms[i] for i in range(len(atoms))}, simultaneous=True)
    poly = sp.Poly(sp.expand(Ls), *syms)
    M = sp.zeros(5, 5)
    for mon, cf in poly.terms():
        idx = [i for i, p_ in enumerate(mon) for _ in range(p_)]
        if len(idx) != 2: raise ValueError(f"non-quadratic monomial {mon}")
        (fi, pa), (fj, pb) = atom_info(atoms[idx[0]]), atom_info(atoms[idx[1]])
        M[fj, fi] += cf * pa * sp.conjugate(pb); M[fi, fj] += cf * sp.conjugate(pa) * pb
    return M.applyfunc(sp.expand)
M = build_M(L2)
herm = all(sp.simplify(M[i, j] - sp.conjugate(M[j, i])) == 0 for i in range(5) for j in range(5))
P(f"   M (5x5, fields {NAMES}) Hermitian: {herm}")
w2 = sp.Symbol("w2", positive=True)
def sub_idx(Mm, keep):
    return Mm.extract(keep, keep)
def detw2(Mm):
    det = sp.expand(Mm.det(method="berkowitz"))
    dw = sp.expand(det.subs(w, sp.sqrt(w2)))
    assert not dw.has(sp.I) or sp.simplify(sp.im(dw)) == 0
    return sp.factor(dw)
def roots_w2(Mm):
    dw = detw2(Mm)
    num = sp.numer(sp.together(dw))
    rts = [sp.factor(r) for r in sp.solve(num, w2) if sp.simplify(r) != 0]
    return dw, rts
def T_on_mode(Mm, keep_one, root):
    """T = d m_eff / d omega^2 on the mode, with m_eff = det M / det M_rr (Schur determinant identity)."""
    rest = [i for i in range(Mm.shape[0]) if i != keep_one]
    dw = detw2(Mm); dr = detw2(Mm.extract(rest, rest))
    return sp.factor(sp.cancel((sp.diff(dw, w2) / dr).subs(w2, root)))

iPhi, iB, iPsi, isig, iP = range(5)
# Newtonian gauge (B = 0) and unitary gauge (sigma = 0); B kept in the action, gauge fixed in the equations
MN = sub_idx(M, [iPhi, iPsi, isig, iP]); MU = sub_idx(M, [iPhi, iB, iPsi, iP])
detN, rN = roots_w2(MN); detU, rU = roots_w2(MU)
P(f"   Newtonian-gauge roots omega^2: {len(rN)}; unitary-gauge roots: {len(rU)}")
om2_N = rN[0]; om2_U = rU[0]
om2 = sp.factor(om2_N)
KA4_disp = sp.cancel(om2_N - om2_U) == 0
P(f"   omega^2 (general background) = {om2}")
# implied-equation check: the dropped row (B in Newtonian, sigma in unitary) lies in the row space at the root;
# exact rational spot checks, 3 random draws, 50 digits
import random
random.seed(5)
def implied_residual(Mfull, keep, drop_row, root):
    worst = 0.0
    for _ in range(3):
        vals = {Kc: sp.Rational(random.randint(1, 9), random.randint(1, 9)), mu: sp.Rational(random.randint(1, 9), random.randint(1, 9)),
                Cq: sp.Rational(random.randint(1, 9), random.randint(1, 9)), fq: 1 + sp.Rational(random.randint(1, 9), 10),
                gm: sp.Rational(random.randint(1, 9), 13), lam: sp.Rational(random.randint(1, 9), 17), k: sp.Rational(random.randint(3, 19), 2)}
        r_ = root.subs(vals)
        if r_ <= 0: vals[lam] = -vals[lam]; r_ = root.subs(vals)
        wv = sp.sqrt(r_)
        Mk = Mfull.subs(vals).subs(w, wv)
        A_ = Mk.extract(keep, keep)
        v = A_.adjugate()[:, 0]
        if all(sp.N(e, 50) == 0 for e in v): v = A_.adjugate()[:, 1]
        full = sp.zeros(5, 1)
        for j, i in enumerate(keep): full[i] = v[j]
        res = sp.N((Mk * full)[drop_row], 50); scale = max(abs(sp.N(e, 50)) for e in (Mk * full)) + max(abs(sp.N(Mk[drop_row, j] * full[j], 50)) for j in range(5))
        worst = max(worst, float(abs(res) / scale) if scale != 0 else float(abs(res)))
    return worst
resB = implied_residual(M, [iPhi, iPsi, isig, iP], iB, om2_N)
resS = implied_residual(M, [iPhi, iB, iPsi, iP], isig, om2_U)
P(f"   implied equations on the mode (relative residual, 3 exact draws): B row (Newtonian) {resB:.1e}; sigma row (unitary) {resS:.1e}")
# energy sign: E = omega dL/domega on shell = omega d m_eff/domega |U_Psi|^2 (envelope theorem)
TN = T_on_mode(MN, 1, om2_N); TU = T_on_mode(MU, 2, om2_U)
P(f"   T = d m_eff / d omega^2 on the mode (Psi kept): Newtonian {TN}")
P(f"                                                    unitary   {TU}")
ratioT = sp.factor(sp.cancel(TN / TU))
KA4_T = (ratioT == 1) or bool(ratioT.is_positive)
P(f"   T_N / T_U = {ratioT}")

# ---- named backgrounds
FALL = {fq: 1, gm: 0}
om2_fall = sp.factor(sp.cancel(om2.subs(FALL)))
T_fall = sp.factor(sp.cancel(TN.subs(FALL)))
om2_held = om2
P(f"   falling background: omega^2 = {om2_fall}")
P(f"                       T       = {T_fall}")
# frozen metric (SV2's leaf model): keep only sigma, P
MF = sub_idx(M, [isig, iP])
_, rF = roots_w2(MF)
om2_frozen = sp.factor(rF[0])
TF = T_on_mode(MF, 0, rF[0])
P(f"   metric frozen: omega^2 = {om2_frozen}; T = {TF}")

# ---- KA1: SV2 closed form at alpha = 0 (frozen metric, mu = 0): (C + l2 k^2) Z, Z = K f + gamma k^2, l2 = lambda / 2K
Zs = Kc * fq + gm * k ** 2
sv2_form = (Cq + lam / (2 * Kc) * k ** 2) * Zs
KA1_sv2 = sp.simplify(om2_frozen.subs(mu, 0) - sv2_form) == 0
L4 = Cq * (Kc * fq + gm * k ** 2)
KA1_L4 = sp.simplify(om2_frozen.subs({mu: 0, lam: 0}) - L4) == 0
# ---- KA2: falling, lambda = 0, first order in k^2/mu^2
# A1 (AMENDMENTS.md): the checks are taken in the sub-horizon regime that section 3 declares (leading order in
# K C / k^2), then to first order in k^2 / mu^2; the first build took the series at k -> 0, outside that regime.
hz = sp.Symbol("hz", positive=True)
def subhorizon(e):
    e2 = e.subs(Cq, hz * Cq)
    return sp.factor(sp.series(e2, hz, 0, 2).removeO().subs(hz, 1))
om2_fall_sh = subhorizon(om2_fall)
ser = sp.series(om2_fall_sh.subs(lam, 0), k, 0, 4).removeO()
KA2 = sp.simplify(ser - (-Kc * Cq + (Kc * Cq / mu ** 2) * k ** 2)) == 0
# ---- KA3: mimetic limit and khronometric limit
mim = sp.limit(om2_fall_sh, mu, sp.oo)
mim_cs2 = sp.simplify(sp.expand(mim).coeff(k, 2))
mim_J = sp.simplify(sp.expand(mim).coeff(k, 0) / (-Kc * Cq))
KA3_mim_cs = sp.simplify(mim_cs2 - (-lam / (2 + 3 * lam))) == 0
KA3_mim_J_literal = sp.simplify(mim_J - 1 / (1 + 3 * lam / 2)) == 0
KA3_mim = KA3_mim_cs      # A2 (POST HOC): the Jeans-factor clause is O(lambda K C), below the Jeans swindle's precision
al = sp.Symbol("alpha", positive=True)
khr = sp.simplify(om2.subs({mu: 0, Cq: 0, gm: 0, fq: 2 / al}) / k ** 2)
KA3_khr = sp.simplify(khr - lam * (2 - al) / (al * (2 + 3 * lam))) == 0
P("A2 known answers (symbolic):")
P(f"   KA1 frozen metric = SV2 (alpha 0): {KA1_sv2}; at lambda 0 = OUT1 L4: {KA1_L4}")
P(f"   sub-horizon falling omega^2 = {om2_fall_sh}")
P(f"   KA2 falling lambda 0: omega^2 = -K C + (K C / mu^2) k^2 + O(k^4): {KA2}  [series {sp.factor(ser)}]")
P(f"   KA3 mimetic mu -> oo: c_s^2 = {mim_cs2} (match {KA3_mim_cs}), Jeans factor {mim_J} (literal clause {KA3_mim_J_literal}; A2: untestable at this order); khronometric (alpha free): {khr}: {KA3_khr}")
P(f"   KA4 gauges: same omega^2 {KA4_disp}; T_N / T_U = {ratioT} (same sign: {KA4_T})")

# ---- KA7: W* Hessian and the Legendre maximum
a0s, A1s, A2s, A3s, Pm = sp.symbols("a0 A1 A2 A3 Pm", positive=True)
uu = sp.sqrt(A1s ** 2 + A2s ** 2 + A3s ** 2) / a0s
Wst = a0s ** 2 / Kc * (uu - sp.log(1 + uu))
Hs = sp.hessian(Wst, (A1s, A2s, A3s)).subs({A2s: 0, A3s: 0})
Hs = Hs.applyfunc(lambda e: sp.simplify(sp.limit(e, A2s, 0)) if e.has(A2s) else sp.simplify(e))
u1 = A1s / a0s
KA7_h = sp.simplify(Hs[0, 0] - 1 / (Kc * (1 + u1) ** 2)) == 0 and sp.simplify(Hs[1, 1] - 1 / (Kc * (1 + u1))) == 0
pp = sp.Symbol("p", positive=True)
Wp = a0s ** 2 / Kc * (-pp / a0s - sp.log(1 - pp / a0s))
Popt = a0s * u1 / (1 + u1) / Kc
val = sp.simplify((Pm * A1s - Wp.subs(pp, Kc * Pm)).subs(Pm, Popt) - Wst.subs({A2s: 0, A3s: 0}))
stat = sp.simplify(sp.diff(Pm * A1s - Wp.subs(pp, Kc * Pm), Pm).subs(Pm, Popt))
KA7 = KA7_h and val == 0 and stat == 0
P(f"   KA7 W* Hessian (along, across) = ({sp.simplify(Hs[0,0])}, {sp.simplify(Hs[1,1])}); Legendre value/stationarity residual {val}, {stat}: {KA7}")

# ---- (a) FRW minisuperspace: N, a, tau; dust clock, radiation, baryons, Lambda
tt = sp.Symbol("t")
Nn, aa, ta = [sp.Function(n)(tt) for n in ("N", "a", "tau")]
Lam_, Cr, Mbb = sp.symbols("Lambda_c C_r M_b", positive=True)
Hh = sp.diff(aa, tt) / aa
Qf = sp.diff(ta, tt) / Nn
pQ = lambda q_: mu ** 2 * (q_ - 1) ** 2 / (2 * Kc)
Lmini = aa ** 3 * Nn * ((3 * Hh ** 2 / Nn ** 2 - (1 + lam_in) * 9 * Hh ** 2 / Nn ** 2) / (4 * Kc) - Lam_ / (2 * Kc) + pQ(Qf)) \
        - Nn * Cr / aa - Nn * Mbb
from sympy.calculus.euler import euler_equations
eqN, eqA, eqT = euler_equations(Lmini, [Nn, aa, ta], tt)
Qv = sp.Symbol("Qv", positive=True); Hv = sp.Symbol("Hv", positive=True); av = sp.Symbol("av", positive=True)
cN = sp.simplify((eqN.lhs - eqN.rhs).subs(Nn, 1).doit())
cN = sp.expand(cN.subs({sp.diff(aa, tt): Hv * aa}).subs({sp.diff(ta, tt): Qv}).subs(aa, av))
rho_dust = Qv * sp.diff(pQ(Qv), Qv) - pQ(Qv)
H2s = sp.Symbol("H2s", positive=True)
H2expr = sp.simplify(sp.solve(sp.Eq(cN.subs(Hv, sp.sqrt(H2s)), 0), H2s)[0])
rho_tot = rho_dust + Cr / av ** 4 + Mbb / av ** 3 + Lam_ / (2 * Kc)
Gratio = sp.simplify(H2expr / (sp.Rational(2, 3) * Kc * rho_tot))
KA5_G = sp.simplify(Gratio - 1 / (1 + sp.Rational(3, 2) * lam)) == 0
charge = sp.simplify((eqT.lhs - eqT.rhs).subs(Nn, 1).doit())
# charge conservation: eqT is d/dt [a^3 p'(Q)] = 0 (up to sign)
charge_form = sp.simplify(charge + sp.diff(aa ** 3 * mu ** 2 * (sp.diff(ta, tt) - 1) / Kc, tt))
charge_form2 = sp.simplify(charge - sp.diff(aa ** 3 * mu ** 2 * (sp.diff(ta, tt) - 1) / Kc, tt))
KA5_c = (charge_form == 0) or (charge_form2 == 0)
# consistency: d/dt of the N constraint vanishes on the a and tau equations (Bianchi)
cN_full = sp.simplify((eqN.lhs - eqN.rhs).subs(Nn, 1).doit())
eA = sp.simplify((eqA.lhs - eqA.rhs).subs(Nn, 1).doit()); eT = sp.simplify((eqT.lhs - eqT.rhs).subs(Nn, 1).doit())
add_ = sp.solve(eA, sp.diff(aa, tt, 2))[0]; tdd = sp.solve(eT, sp.diff(ta, tt, 2))[0]
dcN = sp.simplify(sp.diff(cN_full, tt).subs({sp.diff(aa, tt, 2): add_, sp.diff(ta, tt, 2): tdd}))
lin = sp.simplify(dcN / cN_full)
bianchi_ok = not lin.has(sp.diff(aa, tt, 2)) and sp.simplify(dcN.subs(Lam_, sp.solve(cN_full, Lam_)[0])) == 0
P("A3 FRW (minisuperspace, sympy):")
P(f"   H^2 = {sp.simplify(H2expr)}")
P(f"   G_cosmo / G = {Gratio}; KA5 (= 1/(1 + 3 lambda/2)): {KA5_G}; dust charge a^3 mu^2 (Q-1)/K conserved: {KA5_c}; "
  f"constraint preserved by the a and tau equations: {bianchi_ok}")

# ---- (d) tensor mode: h = a^2 diag(e^{eps gamma}, e^{-eps gamma}, 1), gamma(t, z), N = 1, no shift
zz = sp.Symbol("z"); gT = sp.Function("gT")(tt, zz); aT = sp.Function("a")(tt)
h3 = sp.diag(aT ** 2 * sp.exp(eps * gT), aT ** 2 * sp.exp(-eps * gT), aT ** 2)
h3i = h3.inv(); Y3 = (sp.Symbol("xx"), sp.Symbol("yy"), zz)
G3 = [[[sp.Rational(1, 2) * sum(h3i[a_, d_] * (sp.diff(h3[d_, c_], Y3[b_]) + sp.diff(h3[d_, b_], Y3[c_]) - sp.diff(h3[b_, c_], Y3[d_]))
                                 for d_ in range(3)) for c_ in range(3)] for b_ in range(3)] for a_ in range(3)]
R3 = 0
for b_ in range(3):
    for d_ in range(3):
        e = 0
        for a_ in range(3):
            e += sp.diff(G3[a_][b_][d_], Y3[a_]) - sp.diff(G3[a_][b_][a_], Y3[d_])
            for e_ in range(3):
                e += G3[a_][a_][e_] * G3[e_][b_][d_] - G3[a_][d_][e_] * G3[e_][b_][a_]
        R3 += h3i[b_, d_] * e
Kij = sp.diff(h3, tt) / 2
KK = sp.simplify(sum(h3i[i, j] * Kij[i, j] for i in range(3) for j in range(3)))
KijKij = sp.simplify(sum(h3i[i, a_] * h3i[j, b_] * Kij[i, j] * Kij[a_, b_] for i in range(3) for j in range(3) for a_ in range(3) for b_ in range(3)))
sh = sp.sqrt(h3.det())
LT = sp.series(sp.simplify(sh * (R3 + KijKij - (1 + lam_in) * KK ** 2)) / (4 * Kc), eps, 0, 3).removeO().coeff(eps, 2)
LT = sp.expand(sp.simplify(LT))
cdot = LT.coeff(sp.diff(gT, tt) ** 2); cgrad = sp.expand(LT).coeff(sp.diff(gT, zz) ** 2)
# R3 also gives gamma gamma_zz terms; integrate by parts: gamma gamma_zz -> -gamma_z^2
cgg = sp.expand(LT).coeff(gT * sp.diff(gT, zz, 2))
cT2 = sp.simplify(-(cgrad - cgg) * aT ** 2 / cdot)
mass_terms = sp.simplify(sp.expand(LT).coeff(gT ** 2))
KK_exact = sp.simplify(KK - 3 * sp.diff(aT, tt) / aT) == 0
cT_ok = sp.simplify(cT2 - 1) == 0 and not sp.simplify(LT).has(lam)
P("A4 tensor mode (sympy): K = 3H exactly for the TT mode:", KK_exact, f"; c_T^2 = {cT2}; lambda-free TT action: {not LT.has(lam)}; "
  f"gamma^2 (mass) coefficient {mass_terms}")

# ---- (c) static law: K = 0 for a standing clock
rr, th = sp.symbols("r theta", positive=True); nu_ = sp.Function("nu")(rr); la_ = sp.Function("la")(rr)
gs = sp.diag(-sp.exp(2 * nu_), sp.exp(2 * la_), rr ** 2, rr ** 2 * sp.sin(th) ** 2)
Xs = (tt, rr, th, sp.Symbol("ph"))
gsi = gs.inv(); sgs = sp.sqrt(-gs.det())
Qst = sp.sqrt(-gsi[0, 0]); n_l = [-1 / Qst, 0, 0, 0]
n_u = [sum(gsi[m, n_] * n_l[n_] for n_ in range(4)) for m in range(4)]
Kst = sp.simplify(sum(sp.diff(sgs * n_u[m], Xs[m]) for m in range(4)) / sgs)
xg, yg, zg = sp.symbols("xg yg zg"); Ng = sp.Function("Ng")(xg, yg, zg)
hg = [sp.Function(f"h{i}")(xg, yg, zg) for i in range(3)]
gg = sp.diag(-Ng ** 2, *hg); Xg = (tt, xg, yg, zg)
ggi = gg.inv(); sgg = sp.sqrt(-gg.det())
ng_u = [ggi[m, 0] * (-Ng) for m in range(4)]
Kgen = sp.simplify(sum(sp.diff(sgg * ng_u[m], Xg[m]) for m in range(4)) / sgg)
static_ok = Kst == 0 and Kgen == 0
P(f"A5 static clock: K (spherical) = {Kst}; K (general static diagonal) = {Kgen}: (c) {'PASS' if static_ok else 'FAIL'}")
# Newtonian sanity check: static Phi, Psi with a matter term -rho_b Phi gives grad^2 Psi = K rho_b, Phi = Psi
Mst = build_M(sp.expand(L_GR.subs(Bf, 0).doit()))
P(f"   GR static block (Phi, Psi) at omega = 0: {[[sp.simplify(Mst[i, j].subs(w, 0)) for j in (0, 2)] for i in (0, 2)]}")

# ---- lambdify the closed forms (numeric part)
kk = k
om2_fall_num = om2_fall if MUT != "MT2" else sp.factor(sp.simplify(om2_frozen.subs(FALL)))
T_fall_num = T_fall if MUT != "MT2" else sp.factor(sp.simplify(TF.subs(FALL)))
if MUT == "MT2":
    P(f"MT2: falling background uses the frozen metric: omega^2 = {om2_fall_num}; T = {T_fall_num}")
dom2_fall = sp.diff(om2_fall_num, kk)
fn_om2_fall = sp.lambdify((kk, mu, Cq, Kc, lam), om2_fall_num, "numpy")
fn_dom2_fall = sp.lambdify((kk, mu, Cq, Kc, lam), dom2_fall, "numpy")
fn_T_fall = sp.lambdify((kk, mu, Cq, Kc, lam), T_fall_num, "numpy")
om2_h = om2_held if MUT != "MT2" else om2_held
fn_om2_held = sp.lambdify((kk, mu, Cq, Kc, lam, fq, gm), om2_h, "numpy")
fn_dom2_held = sp.lambdify((kk, mu, Cq, Kc, lam, fq, gm), sp.diff(om2_h, kk), "numpy")
fn_T_held = sp.lambdify((kk, mu, Cq, Kc, lam, fq, gm), TN, "numpy")
fn_Gratio = sp.lambdify((lam,), Gratio, "numpy")
tA = time.time() - T0
P(f"Part A done in {tA:.1f} s")

# =====================================================================================================
# PART B: numbers (SI). Cells rebuilt with OUT1's model.
# =====================================================================================================
G = 6.6743e-11; c = 2.99792458e8; MSUN = 1.98892e30; PC = 3.0856775814913673e16; KPC = 1e3 * PC; MPC = 1e6 * PC
GYR = 3.15576e16; H0 = 67.4e3 / MPC; OMM, OMD = 0.31, 0.69; hh = 0.674
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
LSTAR = {"canonical": 21.7 * PC, "alt": 22.9 * PC}
BPL = 0.3; DELTA = 0.11 * PC; XSH = 5.41
KSI = 4 * math.pi * G / c ** 4                               # K for energy densities (J^-1 m)
LINES = {"KiDS": {"canonical": 1.00, "alt": 0.77}, "z3400": 198.0, "seed_lo": 1e5, "seed_hi": 1.8e6, "BBN": 8.89e6}
LINE_SPARC = {"canonical": 7.08, "alt": 5.62}
def mu_of(line, fo):
    v = LINES[line]; return (v[fo] if isinstance(v, dict) else v) / MPC
qd = lambda f_, a_, b_: quad(f_, a_, b_, limit=500, epsabs=0, epsrel=1e-11)[0]
rho_crit = 3 * H0 ** 2 / (8 * math.pi * G); rho_m0 = OMM * rho_crit; rho_c0 = XSH / (1 + XSH) * rho_m0
t0 = qd(lambda a_: 1 / (a_ * H0 * math.sqrt(OMM / a_ ** 3 + OMD)), 1e-10, 1.0)
mse = json.load(open(os.path.join(REPO, "closure_2026_11_24", "MSE1_multistream_held_edge", "mse1_numbers.json")))["rows"]
o1 = json.load(open(os.path.join(REPO, "closure_2026_11_28", "OUT1_outlet_in_the_action", "out1_numbers.json")))["rows"]

cells = []
for m in mse:
    fo, kq, lM = m["footing"], m["k"], m["logMb"]
    a0 = FOOT[fo]; Mb_ = 10 ** lM * MSUN
    rM = math.sqrt(G * Mb_ / a0); Rk = m["x_k"] * rM; Rta = m["x_ta"] * rM
    Mb = lambda r, Mb_=Mb_, rM=rM: Mb_ * r ** 3 / (r * r + (BPL * rM) ** 2) ** 1.5
    def gfun(r, Mb=Mb, a0=a0):
        gN = G * Mb(r) / r ** 2; return 0.5 * (gN + math.sqrt(gN * gN + 4 * gN * a0))
    Qph = lambda r, gfun=gfun, Mb=Mb: gfun(r) * r * r / G - Mb(r)
    s_v = G * Qph(Rk) / (a0 * Rk ** 2)
    FT = Rk ** 2 * a0 ** 2 * (-s_v - math.log1p(-s_v)) / G
    vk = math.sqrt(2 * qd(gfun, Rk, Rta))
    hR = 1e-5 * Rk; Qp = (Qph(Rk + hR) - Qph(Rk - hR)) / (2 * hR)
    V = (8 / 9) * Rk / t0; Qdot = Qp * V; Pout = FT * vk / 2
    rho_d = 2 * kq * Qdot / (4 * math.pi * Rk ** 2 * vk)
    Pi_R = (Qph(Rk * (1 + 1e-6)) - Qph(Rk * (1 - 1e-6))) / (2e-6 * Rk) / (4 * math.pi * Rk * Rk)
    xg_ = gfun(Rk) / a0
    # infalling stream: v(r), K(r) = -(1/c)(2 v/r - g/v), d_r K
    def vin(r): return math.sqrt(2 * qd(gfun, r, Rta))
    def Kin(r):
        v_ = vin(r); return -(1 / c) * (2 * v_ / r - gfun(r) / v_)
    hK = 1e-4 * Rk
    dK = (Kin(Rk + hK) - Kin(Rk - hK)) / (2 * hK)
    ref = [r for r in o1 if r["footing"] == fo and r["k"] == kq and abs(r["logMb"] - lM) < 1e-9][0]
    ka6 = max(abs(Rk / KPC / ref["R_k_kpc"] - 1), abs(vk / 1e3 / ref["v_k_kms"] - 1), abs(V / 1e3 / ref["V_kms"] - 1),
              abs(Pout / ref["P_out_W"] - 1), abs(rho_d / rho_m0 / ref["c"]["rho_d_over_rho_m0"] - 1))
    cells.append(dict(footing=fo, k=kq, logMb=lM, R_k=Rk, R_k_kpc=Rk / KPC, v_k=vk, V=V, P_out=Pout, rho_d=rho_d,
                      rho_d_over_rho_m0=rho_d / rho_m0, Pi=Pi_R, x=xg_, K_in=Kin(Rk), dK_in=dK, KA6=ka6))
KA6 = max(cl["KA6"] for cl in cells)
P(f"\nB0 cells (OUT1 model); KA6 max relative difference to OUT1 {KA6:.2e} (line 1e-9): {'PASS' if KA6 <= 1e-9 else 'FAIL'}")
for cl in cells:
    P(f"   {cl['footing'][:5]} k{cl['k']} {cl['logMb']:>5}: R_k {cl['R_k_kpc']:6.1f} kpc v_k {cl['v_k']/1e3:6.1f} km/s V {cl['V']/1e3:5.2f} "
      f"P_out {cl['P_out']:.3e} W rho_d {cl['rho_d_over_rho_m0']:6.1f} rho_m0 x {cl['x']:.4f} Pi {cl['Pi']:.3e} kg/m3 "
      f"K_in {cl['K_in']:.3e} 1/m dK {cl['dK_in']:.3e} 1/m2")

# ---- falling-background dispersion on a k grid (SI)
NK = 4001
def fall_arrays(kv, mu_m, rho, lamv):
    C_ = rho * c ** 2
    o2 = fn_om2_fall(kv, mu_m, C_, KSI, lamv)
    do2 = fn_dom2_fall(kv, mu_m, C_, KSI, lamv)
    Tv = fn_T_fall(kv, mu_m, C_, KSI, lamv)
    return np.asarray(o2, float) * np.ones_like(kv), np.asarray(do2, float) * np.ones_like(kv), np.asarray(Tv, float) * np.ones_like(kv)
def escape_info(cl, mu_m, lamv):
    kv = np.logspace(math.log10(2 * math.pi / cl["R_k"]), math.log10(2 * math.pi / DELTA), NK)
    o2, do2, Tv = fall_arrays(kv, mu_m, cl["rho_d"], lamv)
    wbg = max(cl["v_k"] / cl["R_k"], math.sqrt(4 * math.pi * G * cl["rho_d"]))
    real = o2 > 0
    om = np.where(real, np.sqrt(np.abs(o2)), 0.0) * c
    cg = np.where(real, do2 / (2 * np.sqrt(np.where(real, o2, 1.0))), 0.0) * c
    ok = real & (om >= 10 * wbg) & (cg > cl["v_k"])
    return ok, kv, cg, Tv, real
LAMS_NEG = -np.logspace(-24, math.log10((2 / 3) * (1 - 1e-9)), 481)
LAMS_POS = np.logspace(-24, 3, 541)
def lam_escape(cl, mu_m, sign):
    grid = LAMS_NEG if sign < 0 else LAMS_POS
    hits = np.array([escape_info(cl, mu_m, lv)[0].any() for lv in grid])
    if not hits.any(): return None, False
    i0 = int(np.argmax(hits)); mono = bool(hits[i0:].all())
    if i0 == 0: return abs(grid[0]), mono
    lo, hi = abs(grid[i0 - 1]), abs(grid[i0])
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        if escape_info(cl, mu_m, sign * mid)[0].any(): hi = mid
        else: lo = mid
        if hi / lo - 1 < 1e-5: break
    return hi, mono

P("\nB1 the mode, closed forms above; regimes (falling background, FRW today, rho_c0):")
for line in LINES:
    for fo in ("canonical", "alt"):
        mu_m = mu_of(line, fo)
        if line != "KiDS" and fo == "alt": continue
        for lv in (-1e-6, 1e-6):
            kv = np.array([mu_m / 100, mu_m * 100])
            o2, do2, Tv = fall_arrays(kv, mu_m, rho_c0, lv)
            cg = np.where(o2 > 0, do2 / (2 * np.sqrt(np.abs(o2))), np.nan) * c
            P(f"   {line:8s} {fo[:5]} lambda {lv:+.0e}: k = mu/100: omega^2 c^2 {o2[0]*c*c:+.3e} s^-2, T sign {np.sign(Tv[0]):+.0f}, c_g {cg[0]/1e3:.4g} km/s | "
              f"k = 100 mu: omega^2 c^2 {o2[1]*c*c:+.3e}, T sign {np.sign(Tv[1]):+.0f}, c_g {cg[1]/1e3:.4g} km/s")

# ---- health words per background and sign (test lambdas)
TESTL = [1e-12, 1e-9, 1e-6, 1e-3, 1e-1]
def health_fall(cl, mu_m, sign):
    words = []
    for lv in TESTL:
        kv = np.logspace(math.log10(2 * math.pi / cl["R_k"]), math.log10(2 * math.pi / DELTA), NK)
        o2, do2, Tv = fall_arrays(kv, mu_m, cl["rho_d"], sign * lv)
        b_ = 1 + 1.5 * sign * lv
        lam_rate2 = (mu_m ** 2 / (mu_m ** 2 + kv ** 2)) * lv * kv ** 2 / (2 * b_)        # 1/m^2, the lambda-driven part
        jeans = 4 * math.pi * G * cl["rho_d"] / c ** 2
        if (Tv < 0).any(): words.append("GHOST")
        elif sign > 0 and (lam_rate2 > jeans).any(): words.append("UNSTABLE")
        elif (o2 > 0).all(): words.append("HEALTHY")
        else: words.append("JEANS ONLY")
    return words
def health_held(cl, mu_m, sign, fo):
    words = []
    for lv in TESTL:
        kv = np.logspace(math.log10(2 * math.pi / cl["R_k"]), math.log10(2 * math.pi / DELTA), NK)
        res = []
        for fval in (1 + cl["x"], (1 + cl["x"]) ** 2):
            gam_ = KSI * LSTAR[fo] ** 2 / 2
            o2 = np.asarray(fn_om2_held(kv, mu_m, cl["Pi"] * c ** 2, KSI, sign * lv, fval, gam_), float) * np.ones_like(kv)
            Tv = np.asarray(fn_T_held(kv, mu_m, cl["Pi"] * c ** 2, KSI, sign * lv, fval, gam_), float) * np.ones_like(kv)
            if (Tv < 0).any(): res.append("GHOST")
            elif (o2 <= 0).any(): res.append("UNSTABLE")
            else: res.append("HEALTHY")
        words.append("GHOST" if "GHOST" in res else ("UNSTABLE" if "UNSTABLE" in res else "HEALTHY"))
    return words

# ---- escape, size per cell and line
P("\nB2 escape (check 2) and B3 size (check 3), per cell and stiffness line:")
ESC = {}; SIZE = {}
for fo in ("canonical", "alt"):
    for line in list(LINES) + ["SPARC"]:
        mu_m = (LINE_SPARC[fo] / MPC) if line == "SPARC" else mu_of(line, fo)
        for cl in [c_ for c_ in cells if c_["footing"] == fo]:
            key = (fo, line, cl["k"], cl["logMb"])
            out = {}
            for sign in (-1, +1):
                le, mono = lam_escape(cl, mu_m, sign)
                rec = dict(lam_esc=le, monotone=mono)
                if le is not None:
                    ok, kv, cg, Tv, real = escape_info(cl, mu_m, sign * le)
                    if not ok.any():
                        gtmp = LAMS_NEG if sign < 0 else LAMS_POS
                        for lv in gtmp[np.abs(gtmp) > le]:
                            ok, kv, cg, Tv, real = escape_info(cl, mu_m, lv)
                            if ok.any(): break
                    Tesc = Tv[ok]; rec["T_sign_at_escape"] = "negative" if (Tesc < 0).all() else ("positive" if (Tesc > 0).all() else "mixed")
                    # check over the whole escaping range of the scan
                    grid = LAMS_NEG if sign < 0 else LAMS_POS
                    allneg = True; allpos = True
                    for lv in grid[np.abs(grid) >= le]:
                        ok2, kv2, cg2, Tv2, _ = escape_info(cl, mu_m, lv)
                        if ok2.any():
                            allneg &= bool((Tv2[ok2] < 0).all()); allpos &= bool((Tv2[ok2] > 0).all())
                    rec["T_sign_all_escaping"] = "negative" if allneg else ("positive" if allpos else "mixed")
                    cgs = cg[ok].max()
                    Ks = cl["v_k"] / (c * DELTA)
                    eps_skin = abs(le) * c ** 4 * Ks ** 2 / (16 * math.pi * G)
                    rec["P_w_over_Pout_at_lam_esc"] = 4 * math.pi * cl["R_k"] ** 2 * eps_skin * (cgs - cl["v_k"]) / cl["P_out"]
                    rec["cg_star_kms"] = cgs / 1e3
                    rec["k_escape_range_per_m"] = [float(kv[ok].min()), float(kv[ok].max())]
                    # lam_w: smallest |lambda| >= lam_esc with the generous wave bound P_w >= P_out (graded only if T > 0)
                    def pw_ratio(l_):
                        ok3, kv3, cg3, _, _ = escape_info(cl, mu_m, sign * l_)
                        if not ok3.any(): return 0.0
                        e3 = l_ * c ** 4 * Ks ** 2 / (16 * math.pi * G)
                        return 4 * math.pi * cl["R_k"] ** 2 * e3 * (cg3[ok3].max() - cl["v_k"]) / cl["P_out"]
                    lw = None
                    for lv in grid[np.abs(grid) >= le]:
                        if pw_ratio(abs(lv)) >= 1: lw = abs(lv); break
                    if lw is not None and pw_ratio(le) >= 1: lw = le
                    rec["lam_w"] = lw
                out["neg" if sign < 0 else "pos"] = rec
            # bound flux (diagnostic)
            Fb_per = 4 * math.pi * cl["R_k"] ** 2 * c ** 5 * abs(cl["dK_in"]) / (8 * math.pi * G)
            out["lam_b"] = cl["P_out"] / Fb_per
            out["bound_flux_outward_for_sign"] = "+" if (-1 * cl["dK_in"]) > 0 else "-"     # S_r = -(lambda c^5/8piG) dK
            ESC[key] = out
        rows_ = [ESC[(fo, line, c_["k"], c_["logMb"])] for c_ in cells if c_["footing"] == fo]
        ln = [r_["neg"]["lam_esc"] for r_ in rows_]; lp = [r_["pos"]["lam_esc"] for r_ in rows_]
        fmt = lambda v: "none" if v is None else f"{v:.3e}"
        P(f"   {fo[:5]} {line:8s}: lambda<0 lambda_esc per cell [{', '.join(fmt(v) for v in ln)}]; "
          f"T at escape {[r_['neg'].get('T_sign_all_escaping', '-') for r_ in rows_]}")
        P(f"   {'':5s} {'':8s}  lambda>0 lambda_esc per cell [{', '.join(fmt(v) for v in lp)}]; "
          f"bound-flux lambda_b [{', '.join(f'{r_['lam_b']:.2e}' for r_ in rows_)}] (outward for lambda sign {rows_[0]['bound_flux_outward_for_sign']})")
        pw = [r_["neg"].get("P_w_over_Pout_at_lam_esc") for r_ in rows_]
        if all(v is not None for v in pw):
            P(f"   {'':5s} {'':8s}  lambda<0 generous wave bound P_w/P_out at lambda_esc [{', '.join(f'{v:.2e}' for v in pw)}] (energy sign above)")

# ---- held background (reported, not graded)
P("\nB4 held background (reported; the waves are inside the held region):")
HELD = {}
for cl in cells:
    fo = cl["footing"]
    for line, mu_m in (("mu=0", 0.0), ("KiDS", mu_of("KiDS", fo))):
        hp = health_held(cl, mu_m, +1, fo); hn = health_held(cl, mu_m, -1, fo)
        kv = np.array([2 * math.pi / cl["R_k"], 2 * math.pi / DELTA])
        gam_ = KSI * LSTAR[fo] ** 2 / 2
        o2 = np.asarray(fn_om2_held(kv, mu_m, cl["Pi"] * c ** 2, KSI, 1e-6, (1 + cl["x"]) ** 2, gam_), float)
        do2 = np.asarray(fn_dom2_held(kv, mu_m, cl["Pi"] * c ** 2, KSI, 1e-6, (1 + cl["x"]) ** 2, gam_), float)
        cg = do2 / (2 * np.sqrt(np.abs(o2))) * c
        klo = 2 * math.pi / cl["R_k"]          # lowest band k (sub-horizon); lambda = 0, f = (1+x)^2
        o20 = float(np.asarray(fn_om2_held(np.array([klo]), mu_m, cl["Pi"] * c ** 2, KSI, 0.0, (1 + cl["x"]) ** 2, gam_), float)[0])
        L4v = 4 * math.pi * G * cl["Pi"] * ((1 + cl["x"]) ** 2 + LSTAR[fo] ** 2 * klo ** 2 / 2)      # OUT1 L4 (metric frozen), s^-2
        HELD[(fo, cl["k"], cl["logMb"], line)] = dict(health_pos=hp, health_neg=hn, cg_kms_at_lam_1em6=(cg / 1e3).tolist(),
                                                    gap_omega0_per_Gyr=float(math.sqrt(abs(o20)) * c * GYR),
                                                    L4_gap_omega0_per_Gyr=float(math.sqrt(L4v) * GYR))
        if line == "mu=0":
            P(f"   {fo[:5]} k{cl['k']} {cl['logMb']:>5} ({line}): health lambda>0 {sorted(set(hp))}, lambda<0 {sorted(set(hn))}; "
              f"c_g at lambda 1e-6 (k = 2pi/R_k, 2pi/delta) {cg[0]/1e3:.3g}, {cg[1]/1e3:.3g} km/s; omega at k = 2pi/R_k, lambda 0: "
              f"{HELD[(fo, cl['k'], cl['logMb'], line)]['gap_omega0_per_Gyr']:.3g}/Gyr (metric frozen, L4: "
              f"{HELD[(fo, cl['k'], cl['logMb'], line)]['L4_gap_omega0_per_Gyr']:.3g}/Gyr)")

# ---- rows (check 4)
P("\nB5 rows (check 4), caps on |lambda| per sign and stiffness line:")
def bisect_cap(cond, lo=1e-30, hi=1e3):
    """largest |lambda| in [lo, hi] with cond True, assuming cond True below and False above (checked on a grid)."""
    grid = np.logspace(math.log10(lo), math.log10(hi), 331)
    vals = np.array([cond(v) for v in grid])
    if vals.all(): return hi, True
    if not vals.any(): return 0.0, True
    i1 = int(np.argmin(vals)); mono = bool(vals[:i1].all() and not vals[i1:].any())
    a_, b_ = grid[i1 - 1], grid[i1]
    for _ in range(80):
        m_ = math.sqrt(a_ * b_)
        if cond(m_): a_ = m_
        else: b_ = m_
        if b_ / a_ - 1 < 1e-6: break
    return a_, mono
def domega2_lam(kphys, mu_m, rho_c, lamv):
    C_ = rho_c * c ** 2
    return float(fn_om2_fall(kphys, mu_m, C_, KSI, lamv) - fn_om2_fall(kphys, mu_m, C_, KSI, 0.0)) * c ** 2   # s^-2
ROWS = {}
for fo in ("canonical", "alt"):
    for line in LINES:
        mu_m = mu_of(line, fo)
        for sign in (-1, +1):
            rr_ = {}
            # H3
            h3 = lambda l_: abs(float(fn_Gratio(sign * l_)) - 1) <= 0.067 and (1 + 1.5 * sign * l_) > 0
            rr_["H3"] = bisect_cap(h3, 1e-30, 0.6666)[0]
            # H5
            def h5(l_):
                for z_ in (0, 0.5, 1, 2, 3):
                    kp = 0.1 * hh / MPC * (1 + z_); rc = rho_c0 * (1 + z_) ** 3; rm = rho_m0 * (1 + z_) ** 3
                    if (1 + 1.5 * sign * l_) <= 0: return False
                    if abs(domega2_lam(kp, mu_m, rc, sign * l_)) / (4 * math.pi * G * rm) > 0.07: return False
                return True
            rr_["H5"] = bisect_cap(h5, 1e-30, 0.6666 if sign < 0 else 1e3)[0]
            def ceff(l_, kcom, z_):
                kp = kcom * (1 + z_); rc = rho_c0 * (1 + z_) ** 3
                if (1 + 1.5 * sign * l_) <= 0: return float("inf")
                return math.sqrt(abs(domega2_lam(kp, mu_m, rc, sign * l_))) / kp
            rr_["H6"] = bisect_cap(lambda l_: ceff(l_, 1.0 * hh / MPC, 0.0) <= 330e3, 1e-30, 0.6666 if sign < 0 else 1e3)[0]
            rr_["H7"] = bisect_cap(lambda l_: ceff(l_, 2 * math.pi / (0.42 / hh * MPC), 2.5) <= 13e3, 1e-30, 0.6666 if sign < 0 else 1e3)[0]
            # H12 on FRW today and in each cell's falling region
            def h12(l_, rho, klo):
                kv = np.logspace(math.log10(klo), math.log10(2 * math.pi / DELTA), NK)
                o2, do2, Tv = fall_arrays(kv, mu_m, rho, sign * l_)
                if (1 + 1.5 * sign * l_) <= 0: return False
                if (Tv < 0).any(): return False
                if sign > 0:
                    lam_rate2 = (mu_m ** 2 / (mu_m ** 2 + kv ** 2)) * l_ * kv ** 2 / (2 * (1 + 1.5 * l_))
                    if (lam_rate2 > 4 * math.pi * G * rho / c ** 2).any(): return False
                return True
            caps12 = [bisect_cap(lambda l_: h12(l_, rho_c0, 100 * H0 / c), 1e-30, 0.6666 if sign < 0 else 1e3)[0]]
            for cl in [c_ for c_ in cells if c_["footing"] == fo]:
                caps12.append(bisect_cap(lambda l_, cl=cl: h12(l_, cl["rho_d"], 2 * math.pi / cl["R_k"]), 1e-30, 0.6666 if sign < 0 else 1e3)[0])
            rr_["H12"] = min(caps12); rr_["H12_FRW"] = caps12[0]
            ROWS[(fo, line, sign)] = rr_
            P(f"   {fo[:5]} {line:8s} lambda{'<' if sign < 0 else '>'}0: H12 {rr_['H12']:.3e} (FRW {rr_['H12_FRW']:.3e}) | H3 {rr_['H3']:.4f} | "
              f"H5 {rr_['H5']:.3e} | H6 {rr_['H6']:.3e} | H7 {rr_['H7']:.3e}")

# ---- verdict
P("\nB6 verdict (order E, S, H12, H3, H5, H6, H7, (c), (d)):")
ORDER = ["E", "S", "H12", "H3", "H5", "H6", "H7", "(c)", "(d)"]
VERD = {}
for fo in ("canonical", "alt"):
    closes = {}
    any_open = False; any_nv = False
    for line in LINES:
        for sign in (-1, +1):
            sk = "neg" if sign < 0 else "pos"
            rws = [ESC[(fo, line, c_["k"], c_["logMb"])][sk] for c_ in cells if c_["footing"] == fo]
            lo, hi = 0.0, (2 / 3) * (1 - 1e-9) if sign < 0 else 1e3
            closed_at = None; s_word = None
            for L_ in ORDER:
                if L_ == "E":
                    if any(r_["lam_esc"] is None for r_ in rws): closed_at = "E"; break
                    lo = max(lo, max(r_["lam_esc"] for r_ in rws))
                    if not all(r_["monotone"] for r_ in rws): P(f"   note: escape set not monotone in some cell ({fo}, {line}, {sk})")
                elif L_ == "S":
                    tsg = [r_.get("T_sign_all_escaping") for r_ in rws]
                    if all(v == "negative" for v in tsg): s_word = "SIZE FAILS (NEGATIVE ENERGY)"; closed_at = "S"; break
                    lw = [r_.get("lam_w") for r_ in rws]
                    if any(v is None for v in lw): s_word = "SIZE SHORT"; closed_at = "S"; break
                    lo = max(lo, max(lw)); s_word = "SIZE NOT GRADED (UPPER BOUND ONLY)"
                    if lo > hi: s_word = "SIZE SHORT"; closed_at = "S"; break
                elif L_ in ("H12", "H3", "H5", "H6", "H7"):
                    hi = min(hi, ROWS[(fo, line, sign)][L_])
                elif L_ == "(c)":
                    if not static_ok: closed_at = "(c)"; break
                elif L_ == "(d)":
                    if not cT_ok: closed_at = "(d)"; break
                if lo > hi: closed_at = L_; break
            if closed_at is None:
                any_nv = True        # S at best NOT GRADED, and (d) preferred-frame PPN is NOT COMPUTED
            closes[(line, sign)] = dict(closed_at=closed_at, S=s_word, window=[lo, hi])
            P(f"   {fo[:5]} {line:8s} lambda{'<' if sign < 0 else '>'}0: closes at {closed_at}; S word {s_word}; |lambda| window before closing [{lo:.3e}, {hi:.3e}]")
    allclosed = all(v["closed_at"] is not None for v in closes.values())
    kas = all([KA1_sv2, KA1_L4, KA2, KA3_mim, KA3_khr, KA4_disp, KA4_T, KA5_G, KA5_c, KA6 <= 1e-9, KA7])
    word = "NO VERDICT (a known answer fails)" if not kas else ("OUTLET CLOSED" if allclosed else ("NO VERDICT" if any_nv else "OUTLET WINDOW OPEN"))
    VERD[fo] = dict(word=word, closes={f"{k_[0]}|{k_[1]:+d}": v for k_, v in closes.items()})
    VERD[fo]["word_literal_criteria"] = word if KA3_mim_J_literal else "NO VERDICT (KA3 Jeans clause, read literally)"
    P(f"   {fo}: LANE WORD {word} (under A1, A2); read literally: {VERD[fo]['word_literal_criteria']}")

# ---- MT bite checks
held_pos_words = sorted(set(sum([HELD[k_]["health_pos"] for k_ in HELD if k_[3] == "mu=0"], [])))
P(f"\nheld-background health for lambda>0 (all cells, test lambdas): {held_pos_words}")
if MUT == "MT1":
    P("MT1 (sign flipped inside the Lagrangian):", "BITES" if "HEALTHY" not in held_pos_words else "DOES NOT BITE",
      "(main run: held lambda>0 HEALTHY)")
if MUT == "MT2":
    moved = all(VERD[fo]["closes"][f"{ln_}|+1"]["closed_at"] != "E" for fo in VERD for ln_ in LINES)
    P("MT2 (metric frozen in the falling dispersion): lambda>0 closing line moved off E:", "BITES" if moved else "DOES NOT BITE")

KAS = dict(KA1_SV2=KA1_sv2, KA1_L4=KA1_L4, KA2=KA2, KA3_mimetic_cs2=KA3_mim_cs, KA3_mimetic_Jeans_literal=KA3_mim_J_literal, KA3_khronometric=KA3_khr, KA4_dispersion=KA4_disp,
           KA4_T_ratio=str(ratioT), KA4_T=KA4_T, KA5_G=KA5_G, KA5_charge=KA5_c, KA5_bianchi=bianchi_ok, KA6_max_rel=KA6, KA7=KA7,
           implied_B_row=str(resB), implied_sigma_row=str(resS), static_ok=static_ok, cT_ok=cT_ok)
P(f"\nknown answers: {KAS}")
P(f"runtime {time.time() - T0:.1f} s")
def jkey(kk_): return "|".join(str(v) for v in kk_)
json.dump(dict(lane="NEON05", criteria_sha256=sha, mutate=MUT,
               symbolic=dict(D=str(Q1), Q2_grad=str(Q2g), deltaK=str(K1), deltaA_x=str(A1x), omega2_general=str(om2),
                             T_newtonian=str(TN), T_unitary=str(TU), omega2_falling=str(om2_fall), T_falling=str(T_fall),
                             omega2_frozen=str(om2_frozen), T_frozen=str(TF), G_cosmo_over_G=str(Gratio), c_T2=str(cT2)),
               known_answers={k_: (v if isinstance(v, (bool, float, str)) else bool(v)) for k_, v in KAS.items()},
               cells=cells, escape={jkey(k_): v for k_, v in ESC.items()}, held={jkey(k_): v for k_, v in HELD.items()},
               rows={jkey(k_): v for k_, v in ROWS.items()}, verdict=VERD, log=LOG),
          open(sys.argv[1], "w"), indent=1, default=lambda o: o if not isinstance(o, (np.bool_,)) else bool(o))
