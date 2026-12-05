#!/usr/bin/env python3
"""FMC4 derivations (sympy, from the action). POST HOC, information only.

D1  pure cuscuton on FRW: tau equation, rho_c, p_c, continuity, G_cos for quadratic V (KA-c1)
D2  pure cuscuton quadratic action on Minkowski: no pi_t^2 term (KA-c2)
D3  the law-clock equation at linear order about FRW (Newtonian gauge), cuscuton vs K(Q) (twin T1, FMC2 L1)
D4  dispersion relations (Minkowski, GR scalar sector from ADM, Newtonian gauge B = E = 0) for C1, C2, C3, T1, T2
D5  a source moving at w through the clock: A / d_x Phi, exact in omega = w k at linear order
Conventions: c = 1, K = 4 pi G, Mp2 = 1/(8 pi G) = 1/(2K). Plane-wave dependence on x only (3 spatial dims).
The law sector at quadratic order about a background with response chi = K dP/dA: sqrt(-g) chi Mp2 |A|^2
(Legendre: max_P [P.A - W] = J(A) = A^2/(2K) + O(A^3) at A -> 0, so chi = 1 on FRW).
"""
import json, sys, time
import sympy as sp

T0 = time.time()
out = {}
lines = []
def say(*a):
    s = " ".join(str(x) for x in a)
    print(s); lines.append(s)

t, x = sp.symbols('t x', real=True)
e = sp.Symbol('e')          # perturbation bookkeeping
Mp2, chi, Mc, beta, muK, K = sp.symbols('Mp2 chi M_c beta mu_K K', positive=True)
w_, k_, om = sp.symbols('w k omega', real=True)

def taylor(expr, n):
    """coefficient of e^n in expr (Taylor about e = 0)"""
    return sp.diff(expr, e, n).subs(e, 0) / sp.factorial(n)

def EL(L, f):
    """Euler-Lagrange expression of L for field f(t,x), derivatives up to second order"""
    ft, fx = sp.diff(f, t), sp.diff(f, x)
    ftt, ftx, fxx = sp.diff(f, t, 2), sp.diff(f, t, x), sp.diff(f, x, 2)
    syms = sp.symbols('F0 Ft Fx Ftt Ftx Fxx')
    rep = {ftt: syms[3], ftx: syms[4], fxx: syms[5]}
    Ls = L.subs(rep)
    Ls = Ls.subs({ft: syms[1], fx: syms[2]}).subs({f: syms[0]})
    back = {syms[0]: f, syms[1]: ft, syms[2]: fx, syms[3]: ftt, syms[4]: ftx, syms[5]: fxx}
    d = lambda s: sp.diff(Ls, s).subs(back)
    return (d(syms[0]) - sp.diff(d(syms[1]), t) - sp.diff(d(syms[2]), x)
            + sp.diff(d(syms[3]), t, 2) + sp.diff(d(syms[4]), t, x) + sp.diff(d(syms[5]), x, 2))

def clock_geometry(gdn, tau, coords):
    """Q, n_m, A_m, theta, |A|^2, sqrt(-g) for a clock tau on metric gdn (4x4)"""
    gup = gdn.inv()
    sg = sp.sqrt(-gdn.det())
    dtau = [sp.diff(tau, c) for c in coords]
    Q2 = -sum(gup[i, j] * dtau[i] * dtau[j] for i in range(4) for j in range(4))
    Q = sp.sqrt(Q2)
    ndn = [-dtau[i] / Q for i in range(4)]
    nup = [sum(gup[i, j] * ndn[j] for j in range(4)) for i in range(4)]
    lnQ = sp.log(Q)
    dl = [sp.diff(lnQ, c) for c in coords]
    ndl = sum(nup[i] * dl[i] for i in range(4))
    A = [-(dl[m] + ndn[m] * ndl) for m in range(4)]   # A_m = -h_m^n d_n lnQ
    A2 = sum(gup[i, j] * A[i] * A[j] for i in range(4) for j in range(4))
    theta = sum(sp.diff(sg * nup[i], coords[i]) for i in range(4)) / sg
    return dict(Q=Q, A=A, A2=A2, theta=theta, sg=sg, nup=nup)

coords = (t, x, sp.Symbol('y'), sp.Symbol('z'))

# ------------------------------------------------------------------ D1
say("== D1: pure cuscuton on FRW (law sector off) ==")
a = sp.Function('a')(t); N = sp.Function('N')(t); tau = sp.Function('tau')(t)
V = sp.Function('V')
L_frw = a**3 * N * (Mc * sp.diff(tau, t) / N - V(tau))
E_tau = sp.simplify(sp.euler_equations(L_frw, [tau], t)[0].lhs)
say("E_tau (N general):", E_tau)
rho_c = sp.simplify(-sp.diff(L_frw, N) / a**3)                       # energy density
p_c = sp.simplify(sp.diff(L_frw.subs(a**3, sp.Symbol('vol')), sp.Symbol('vol')) / N)   # pressure = dL/d(vol)/N
p_c = p_c.subs(sp.Symbol('vol'), a**3)
say("rho_c =", rho_c, " p_c =", p_c)
H = sp.diff(a, t) / a
# continuity on shell at N = 1: d rho/dt + 3H(rho + p) using tau eq 3 H Mc = -V'
cont = sp.diff(rho_c.subs(N, 1), t) + 3 * H * (rho_c + p_c).subs(N, 1)
Vp = sp.Subs(sp.Derivative(V(sp.Symbol('_s')), sp.Symbol('_s')), sp.Symbol('_s'), tau).doit()
cont_os = sp.simplify(cont.doit().subs(sp.Derivative(V(tau), tau), -3 * H * Mc))
cont_os = sp.simplify(cont_os.subs(sp.Subs(sp.Derivative(V(sp.Symbol('_xi_1')), sp.Symbol('_xi_1')), sp.Symbol('_xi_1'), tau), -3*H*Mc))
say("continuity residual on shell:", cont_os)
# tau equation at N=1 reads a^3 (3 H Mc + V'(tau)) = 0 ?
E1 = sp.simplify(E_tau.subs(N, 1).doit() / a**3)
say("E_tau / a^3 at N = 1:", E1)
ka_c1_tau = sp.simplify(E1.subs(sp.Subs(sp.Derivative(V(sp.Symbol('_xi_1')), sp.Symbol('_xi_1')), sp.Symbol('_xi_1'), tau), -3*H*Mc))
# quadratic V: tau = -3 Mc H / m^2, rho_c = V0 + m^2 tau^2/2 ; Friedmann H^2 = (2K/3)(rho_rest + rho_c)
m2, V0, Hs, rho_rest = sp.symbols('m2 V0 H rho_rest', positive=True)
tau_q = -3 * Mc * Hs / m2
rho_q = V0 + m2 * tau_q**2 / 2
eps_sym = 3 * K * Mc**2 / m2
fried = sp.Eq(Hs**2, sp.Rational(2, 3) * K * (rho_rest + rho_q))
Hsol = sp.solve(fried, Hs**2)
fr_check = sp.simplify(Hs**2 * (1 - eps_sym) - sp.Rational(2, 3) * K * (rho_rest + V0) - (Hs**2 - sp.Rational(2, 3)*K*(rho_rest + rho_q)))
say("quadratic V: H^2 (1 - eps) - (2K/3)(rho_rest + V0) minus Friedmann =", fr_check, " with eps = 3 K Mc^2 / m^2")
# rho + p = Mc Q-bar, Q-bar = tau-dot = 3 Mc |Hdot| / m^2  ->  K (rho+p)_c / |Hdot| = eps
Hdot = sp.Symbol('Hdotabs', positive=True)
ratio = sp.simplify(K * Mc * (3 * Mc * Hdot / m2) / Hdot)
say("K (rho_c + p_c) / |Hdot| =", ratio, " (= eps)")
out['D1'] = dict(E_tau=str(E1), rho_c=str(rho_c), p_c=str(p_c), continuity_residual=str(cont_os),
                 friedmann_residual=str(fr_check), stiffness_over_Hdot=str(ratio))
ok_D1 = (cont_os == 0) and (fr_check == 0) and (sp.simplify(ratio - eps_sym) == 0)
say("KA-c1:", "PASS" if ok_D1 else "FAIL")

# ------------------------------------------------------------------ geometry for D2-D5 (Minkowski or FRW, Newtonian gauge)
Phi = sp.Function('Phi')(t, x); Psi = sp.Function('Psi')(t, x); pi = sp.Function('pi')(t, x)
def newtonian_metric(scale):
    Nl = 1 + e * Phi
    hs = scale**2 * (1 - 2 * e * Psi)
    return sp.diag(-Nl**2, hs, hs, hs)

# ------------------------------------------------------------------ D2 (Minkowski, Q-bar = 1 label)
say("\n== D2: pure cuscuton quadratic action on Minkowski ==")
g_mink = newtonian_metric(1)
geo = clock_geometry(g_mink, t + e * pi, coords)
Lc = geo['sg'] * Mc * geo['Q']
Lc2 = sp.expand(taylor(Lc, 2))
pt, px = sp.diff(pi, t), sp.diff(pi, x)
coef_pt2 = sp.simplify(sp.diff(Lc2, pt, 2) / 2)
coef_px2 = sp.simplify(sp.diff(Lc2, px, 2) / 2)
say("cuscuton L2 =", sp.simplify(Lc2))
say("coefficient of pi_t^2:", coef_pt2, "; of pi_x^2:", coef_px2)
ok_D2 = (coef_pt2 == 0) and (sp.simplify(coef_px2 + Mc / 2) == 0)
say("KA-c2:", "PASS" if ok_D2 else "FAIL")
out['D2'] = dict(L2=str(sp.simplify(Lc2)), coef_pt2=str(coef_pt2), coef_px2=str(coef_px2))

# linear acceleration and theta (Minkowski) for reference
A1 = [sp.simplify(taylor(geo['A'][m], 1)) for m in range(2)]
th1 = sp.simplify(taylor(geo['theta'], 1))
say("A_x at first order:", A1[1], "; theta at first order:", th1)
ok_A = sp.simplify(A1[1] - sp.diff(Phi - sp.diff(pi, t), x)) == 0
say("check A_x = d_x(Phi - pi_t):", "PASS" if ok_A else "FAIL")

# ------------------------------------------------------------------ D3: law clock about FRW, label tau = t (Q-bar = 1)
say("\n== D3: the clock equation at linear order about FRW ==")
af = sp.Function('a')(t)
Mf = sp.Function('M')(t)          # (rho_c + p_c)(t) = M(tau) Q-bar with the label tau = t
Vf = sp.Function('V')
g_frw = newtonian_metric(af)
geoF = clock_geometry(g_frw, t + e * pi, coords)
tauF = t + e * pi
Lcus = geoF['sg'] * (Mf.subs(t, tauF) * geoF['Q'] - Vf(tauF))
Llaw = geoF['sg'] * chi * Mp2 * geoF['A2']
LKQ = geoF['sg'] * Mp2 * muK**2 * (geoF['Q'] - 1)**2
def lin_eq(Lfull, field):
    L2 = taylor(Lfull, 2)
    return sp.expand(EL(L2, field).subs(sp.sqrt(af**6), af**3))
E_law = lin_eq(Llaw, pi)
E_cus = lin_eq(Lcus, pi)
E_KQ = lin_eq(LKQ, pi)
# background relation V'(t) = -3 H M(t)  (from D1 with label tau = t)
Hf = sp.diff(af, t) / af
s_ = sp.Symbol('_s')
def bg(expr):
    expr = expr.doit()
    expr = expr.subs(sp.Subs(sp.Derivative(Vf(s_), s_), s_, t), -3 * Hf * Mf)
    expr = expr.replace(lambda q: isinstance(q, sp.Derivative) and q.expr == Vf(t) and q.variable_count == ((t, 1),),
                        lambda q: -3 * Hf * Mf)
    # V''(t) = d/dt(-3 H M)
    expr = expr.replace(lambda q: isinstance(q, sp.Derivative) and q.expr == Vf(t) and q.variable_count == ((t, 2),),
                        lambda q: sp.diff(-3 * Hf * Mf, t))
    return sp.simplify(expr.subs(sp.sqrt(af**6), af**3))
E_cus_bg = bg(E_cus)
say("law-sector part of E_pi (linear):", sp.simplify(E_law))
say("cuscuton part of E_pi (linear, on the background):", E_cus_bg)
say("K(Q) part of E_pi (linear, I0 = 0):", sp.simplify(E_KQ))
# Is the law part a total time derivative? E_law = d_t( X ) with X = 2 chi Mp2 a d_x^2 (Phi - pi_t) ?
Xlaw = 2 * chi * Mp2 * af * sp.diff(Phi - sp.diff(pi, t), x, 2)
r_law = sp.simplify(E_law - sp.diff(Xlaw, t))
r_law2 = sp.simplify(E_law + sp.diff(Xlaw, t))
say("E_law -/+ d_t[2 chi Mp2 a d_x^2(Phi - pi_t)] residuals:", r_law, "|", r_law2)
r_KQ = sp.simplify(E_KQ - sp.diff(2 * Mp2 * muK**2 * af**3 * 2 * (sp.diff(pi, t) - Phi), t) / 2)
r_KQb = sp.simplify(E_KQ + sp.diff(2 * Mp2 * muK**2 * af**3 * (sp.diff(pi, t) - Phi), t))
say("E_KQ + d_t[2 Mp2 mu_K^2 a^3 (pi_t - Phi)] residual:", r_KQb)
# the cuscuton's piece: compare with -a^3 M [ -(1/a^2) pi_xx - 3 H Phi - 3 Psi_t - 3 Hdot pi ] (linearised CMC condition)
cmc = -sp.diff(pi, x, 2) / af**2 - 3 * Hf * Phi - 3 * sp.diff(Psi, t) - 3 * sp.diff(Hf, t) * pi
for sgn in (1, -1):
    rr = sp.simplify(E_cus_bg - sgn * af**3 * Mf * cmc)
    say(f"E_cus - ({sgn}) a^3 M (delta theta - 3 Hdot pi) residual:", rr)
    if rr == 0:
        out['D3_cmc_sign'] = sgn
out['D3'] = dict(E_law=str(sp.simplify(E_law)), E_cus=str(E_cus_bg), E_KQ=str(sp.simplify(E_KQ)),
                 law_total_dt_residuals=[str(r_law), str(r_law2)], KQ_total_dt_residual=str(r_KQb))
# T1: with K(Q) the full linear clock equation is a total time derivative -> conserved charge (FMC2 L1)
T1_conserved = (r_KQb == 0) and (r_law == 0 or r_law2 == 0)
say("T1 (K(Q), I0 = 0): linear clock equation is d_t(charge) = 0:", "BITES (conservation reproduced)" if T1_conserved else "DOES NOT BITE")
say("cuscuton term has no time derivative on the charge: (zero charge stays zero) BROKEN" if 'D3_cmc_sign' in out else "cuscuton term not identified")

# ------------------------------------------------------------------ D4: dispersion relations (Minkowski) with GR from ADM
say("\n== D4: dispersion relations (Minkowski, Newtonian gauge) ==")
# GR: (Mp2) * N sqrt(h) [K_ij K^ij - K^2 + R3] / 1  (Einstein-Hilbert = Mp2/2 * sqrt(-g) R, ADM form: Mp2/2 N sqrt(h)[KK - K^2 + R3])
Nl = 1 + e * Phi
f3 = 1 - 2 * e * Psi
X3 = (x, sp.Symbol('y'), sp.Symbol('z'))
h3 = sp.diag(f3, f3, f3)
h3inv = h3.inv()
def christoffel3(h, hinv):
    G = [[[0]*3 for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            for k in range(3):
                G[i][j][k] = sum(hinv[i, l] * (sp.diff(h[l, j], X3[k]) + sp.diff(h[l, k], X3[j]) - sp.diff(h[j, k], X3[l]))
                                 for l in range(3)) / 2
    return G
G3 = christoffel3(h3, h3inv)
def ricci_scalar3():
    R = 0
    for i in range(3):
        for j in range(3):
            Rij = 0
            for k in range(3):
                Rij += sp.diff(G3[k][i][j], X3[k]) - sp.diff(G3[k][i][k], X3[j])
                for l in range(3):
                    Rij += G3[k][k][l] * G3[l][i][j] - G3[k][j][l] * G3[l][i][k]
            R += h3inv[i, j] * Rij
    return R
R3 = ricci_scalar3()
Kij = sp.Matrix(3, 3, lambda i, j: sp.diff(h3[i, j], t) / (2 * Nl))
Kup = h3inv * Kij * h3inv
KK = sum(Kij[i, j] * Kup[i, j] for i in range(3) for j in range(3))
Ktr = sum(h3inv[i, j] * Kij[i, j] for i in range(3) for j in range(3))
L_GR = Mp2 / 2 * Nl * sp.sqrt(h3.det()) * (KK - Ktr**2 + R3)
L_GR2 = sp.expand(taylor(L_GR, 2))
say("GR quadratic (Newtonian gauge, Minkowski):", sp.simplify(L_GR2))
rho0 = sp.Symbol('rho0')
src = sp.exp(sp.I * (k_ * x - om * t))
geoM = clock_geometry(g_mink, t + e * pi, coords)
L_lawM = geoM['sg'] * chi * Mp2 * geoM['A2']
lam = sp.Function('lam')(t, x)
L_cusM = geoM['sg'] * Mc * geoM['Q']
L_C2 = geoM['sg'] * e * lam * geoM['theta']
L_C3 = -beta / 2 * Mp2 * geoM['sg'] * geoM['theta']**2
L_KQM = geoM['sg'] * Mp2 * muK**2 * (geoM['Q'] - 1)**2
fields3 = [Phi, Psi, pi]
def disp(Ltot, fields, label, extra_src=None):
    L2 = sp.expand(taylor(Ltot, 2))
    eqs = [sp.expand(EL(L2, f)) for f in fields]
    amps = sp.symbols('u0:%d' % len(fields))
    sub = {}
    for f, u in zip(fields, amps):
        sub[f] = u * src
    M = sp.zeros(len(fields))
    for i, E in enumerate(eqs):
        Ei = sp.simplify(E.subs(sub).doit() / src)
        for j, u in enumerate(amps):
            M[i, j] = sp.diff(Ei, u)
    det = sp.factor(sp.simplify(M.det()))
    return M, det, eqs
results = {}
robj = {}
cases = {
    'GR only': (L_GR, [Phi, Psi]),
    'C1 cuscuton + law': (L_GR + L_lawM + L_cusM, fields3),
    'C2 CMC multiplier + law': (L_GR + L_lawM + L_C2, fields3 + [lam]),
    'C3 (div n)^2 + law': (L_GR + L_lawM + L_C3, fields3),
    'T1 K(Q) + law (I0 = 0)': (L_GR + L_lawM + L_KQM, fields3),
    'T2 wrong-sign cuscuton + law': (L_GR + L_lawM - L_cusM, fields3),
    'law alone on the clock': (L_GR + L_lawM, fields3),
}
for name, (Lt, flds) in cases.items():
    M, det, eqs = disp(Lt, flds, name)
    roots = sp.solve(sp.Eq(det, 0), om**2) if det.has(om) else []
    roots = [sp.factor(r) for r in roots]
    deg = sp.Poly(sp.expand(det), om).degree() // 2 if det.has(om) else 0
    say(f"[{name}] det = {det}")
    say(f"    omega^2 roots: {roots}; extra propagating modes (degree in omega^2): {deg}")
    results[name] = dict(det=str(det), roots=[str(r) for r in roots], n_modes=deg)
    robj[name] = roots
out['D4'] = results

# Krein-type sign of the extra mode: Schur complement of the constraint block, S(omega) = det / det(block without pi)
say("-- kinetic sign of the extra mode (Schur complement on the non-pi block) --")
kin = {}
for name, (Lt, flds) in cases.items():
    if name == 'GR only':
        continue
    M, det, eqs = disp(Lt, flds, name)
    S = None
    for dyn in (pi, Psi):
        ip = flds.index(dyn)
        keep = [i for i in range(len(flds)) if i != ip]
        Ablk = M.extract(keep, keep)
        dA = sp.simplify(Ablk.det())
        if dA != 0 and not dA.has(om):
            S = sp.simplify(det / dA)
            say(f"    dynamical field taken as {dyn.func}")
            break
    say(f"[{name}] det(constraint block) = {sp.factor(dA)}; S(omega) = {sp.factor(S) if S is not None else 'n/a'}")
    if S is not None and S.has(om):
        cS = sp.factor(sp.simplify(sp.diff(sp.expand(S), om, 2).subs(om, 0) / 2))
        say(f"    coefficient of omega^2 in S (positive = no ghost): {cS}")
        kin[name] = str(cS)
out['D4_kinetic'] = kin
# C1 sub-scale limit (Mc << Mp2 k^2): omega^2 -> K Mc (1 - chi)/chi with K = 1/(2 Mp2)
r = robj['C1 cuscuton + law'][0]
lim = sp.simplify(sp.limit(r, k_, sp.oo))
say("C1 omega^2 for k^2 >> Mc/Mp2:", lim, " = K Mc (1 - chi)/chi with K = 1/(2 Mp2):",
    sp.simplify(lim - Mc * (1 - chi) / (2 * Mp2 * chi)) == 0)
r2 = robj['T2 wrong-sign cuscuton + law'][0]
say("T2 omega^2 for k^2 >> Mc/Mp2:", sp.simplify(sp.limit(r2, k_, sp.oo)))
r3 = robj['C3 (div n)^2 + law'][0]
say("C3 beta -> oo:", sp.simplify(sp.limit(r3, beta, sp.oo)), " (C2's root)")
out['D4_limits'] = dict(C1=str(lim), T2=str(sp.simplify(sp.limit(r2, k_, sp.oo))), C3_beta_inf=str(sp.simplify(sp.limit(r3, beta, sp.oo))))

# kinetic coefficient of the C1 mode after integrating out Phi, Psi: from the root omega^2


# ------------------------------------------------------------------ D5: moving source
say("\n== D5: a source moving through the clock (C1), linear, Minkowski ==")
L_src = -rho0 * src * Phi * e**2      # source term at second order bookkeeping
Ltot = L_GR + L_lawM + L_cusM + L_src
L2 = sp.expand(taylor(Ltot, 2))
eqs = [sp.expand(EL(L2, f)) for f in fields3]
amps = sp.symbols('U0:3')
sub = {f: u * src for f, u in zip(fields3, amps)}
lin = [sp.simplify(E.subs(sub).doit() / src) for E in eqs]
sol = sp.solve(lin, amps, dict=True)[0]
PhiA, piA = sol[amps[0]], sol[amps[2]]
A_over_dPhi = sp.factor(sp.simplify((PhiA - (-sp.I * om) * piA) / PhiA))
A_over_gN = sp.factor(sp.simplify((PhiA + sp.I * om * piA) / (-rho0 / (2 * Mp2 * k_**2))))
say("A / d_x Phi =", A_over_dPhi)
say("A / g_N (g_N the Newtonian field of the source) =", A_over_gN)
static = sp.simplify(A_over_gN.subs(om, 0))
say("static limit A / g_N =", static, " (the law's linear response 1/(1 - chi))")
small_w = sp.series(A_over_gN / static, om, 0, 3).removeO()
sub_scale = sp.simplify(sp.limit(A_over_gN.subs(om, w_ * k_), k_, sp.oo))
say("A / g_N with omega = w k, for k^2 >> Mc/Mp2 (leading):", sub_scale)
approx = 1 / ((1 - chi) - chi * om**2 / (Mc / (2 * Mp2)))
dev = sp.simplify(sp.limit(((A_over_gN - approx) / approx).subs(Mc, sp.Symbol('m_') * k_**2), k_, sp.oo))
say("relative difference from 1/[(1 - chi) - chi omega^2/(K Mc)] as Mc/(Mp2 k^2) -> 0:", dev)
out['D5_approx_check'] = str(dev)
say("A(omega)/A(0) to order omega^2:", sp.simplify(small_w))
out['D5'] = dict(A_over_dPhi=str(A_over_dPhi), A_over_gN=str(A_over_gN), static=str(static),
                 small_omega=str(sp.simplify(small_w)))

# T2 check (FRW side): wrong sign gives eps < 0
out['T2_eps_sign'] = 'eps = 3 K M_c^2 / V\'\' with M_c -> -M_c: rho_c + p_c = M_c Q-bar < 0 for Q-bar > 0, so eps < 0'

out['checks'] = dict(KA_c1=bool(ok_D1), KA_c2=bool(ok_D2), A_linear=bool(ok_A), T1_bites=bool(T1_conserved))
out['runtime_s'] = round(time.time() - T0, 1)
say("\nchecks:", out['checks'], " runtime", out['runtime_s'], "s")
with open(sys.argv[1] if len(sys.argv) > 1 else 'fmc4_derive.json', 'w') as fh:
    json.dump(out, fh, indent=1)
