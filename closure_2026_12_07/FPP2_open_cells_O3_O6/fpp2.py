#!/usr/bin/env python3
"""FPP2: cheapest kill tests for FPP1's open cells O3-O6 (criteria: FROZEN_CRITERIA.md).
Usage: python3 fpp2.py            -> fpp2.json / fpp2.out (printed to stdout)
       python3 fpp2.py --mutate   -> fpp2_MUTATE.json; exit 1 if any MUTATE fails to bite.
Adopts nothing. kappa = 1/2 FITTED. Footings never pooled."""
import sys, json, math
import numpy as np
import sympy as sp

MUT = "--mutate" in sys.argv
OUT = {}
G_SI, C, MSUN, KPC = 6.674e-11, 2.99792458e8, 1.98847e30, 3.0856775814913673e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
nu = lambda y: 0.5 + np.sqrt(0.25 + 1.0 / y)
lap = lambda f, X: sum(sp.diff(f, v, 2) for v in X)
def say(*a):
    print(*a, flush=True)

# ------------------------------------------------------------------ linearised static curvature
t, x, y, z = sp.symbols("t x y z", real=True)
X4 = [t, x, y, z]; X3 = [x, y, z]
eps = sp.Symbol("eps")
Ph, Ps = sp.Function("Phi")(x, y, z), sp.Function("Psi")(x, y, z)
g = sp.diag(-(1 + 2 * eps * Ph), 1 - 2 * eps * Ps, 1 - 2 * eps * Ps, 1 - 2 * eps * Ps)
gi = g.inv()
def first(e):
    return sp.expand(sp.series(e, eps, 0, 2).removeO()).coeff(eps, 1)
Gam = [[[sum(gi[a, d] * (sp.diff(g[d, b], X4[c]) + sp.diff(g[d, c], X4[b]) - sp.diff(g[b, c], X4[d])) / 2
             for d in range(4)) for c in range(4)] for b in range(4)] for a in range(4)]
def ric(b, c):
    s = 0
    for a in range(4):
        s += sp.diff(Gam[a][b][c], X4[a]) - sp.diff(Gam[a][b][a], X4[c])
        for d in range(4):
            s += Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a]
    return first(s)
Ric = {(b, c): ric(b, c) for (b, c) in [(0, 0), (1, 1), (1, 2), (2, 2), (3, 3)]}
R1 = sp.simplify(-Ric[0, 0] + Ric[1, 1] + Ric[2, 2] + Ric[3, 3])      # eta^{mu nu} R_{mu nu}
eta = sp.diag(-1, 1, 1, 1)
def G1(b, c):
    return sp.simplify(Ric[b, c] - eta[b, c] * R1 / 2)
G00, Gxx, Gxy = G1(0, 0), G1(1, 1), G1(1, 2)
say("linear static: R =", R1, "| G00 =", G00)

# Fourier rules for a single mode exp(i k.x): d_i -> i k_i
kx, ky, kz, k = sp.symbols("k_x k_y k_z k", positive=True)
Phh, Psh, Uh, rh = sp.symbols("Phi_h Psi_h U_h rho_h")
G = sp.Symbol("G", positive=True)
def fourier(expr, fmap):
    """replace Phi, Psi, U (functions) by amplitude x exp(i k.x) and strip the exponential."""
    E = sp.exp(sp.I * (kx * x + ky * y + kz * z))
    e = expr
    for F, amp in fmap.items():
        e = e.subs(F, amp * E)
    e = sp.simplify(e.doit() / E)
    return sp.simplify(e.subs(kz, sp.sqrt(k**2 - kx**2 - ky**2)))

# ================================================================== O3
say("\n=== O3: Ricci-scalar (R-channel) nonlocal class")
U = sp.Function("U")(x, y, z)
# conformal stress of any R-channel functional at linear order: (eta box - d d) U ; static box -> lap
def EU(b, c, mutate=False):
    if mutate:                                  # pure 00 source of the same size, no ij part
        return -lap(U, X3) if (b, c) == (0, 0) else 0
    dd = [None, x, y, z]
    term = eta[b, c] * lap(U, X3)
    if b > 0 and c > 0:
        term -= sp.diff(U, dd[b], dd[c])
    return term
rho = sp.Function("rho")(x, y, z)
def solve_O3(mutate):
    eq00 = G00 + EU(0, 0, mutate) - 8 * sp.pi * G * rho
    eqxy = Gxy + EU(1, 2, mutate)
    eqxx = Gxx + EU(1, 1, mutate)
    fm = {Ph: Phh, Ps: Psh, U: Uh, rho: rh}
    e00, exy, exx = (fourier(e, fm) for e in (eq00, eqxy, eqxx))
    sol = sp.solve([e00, exy if exy != 0 else exx], [Phh, Psh], dict=True)[0]
    PhiN = -4 * sp.pi * G * rh / k**2
    return sp.simplify(sol[Phh]), sp.simplify(sol[Psh]), PhiN
P, S_, PhiN = solve_O3(False)
lens = sp.simplify(P + S_ - 2 * PhiN)
say("general U: Phi_h =", P, "; Psi_h =", S_, "; Phi+Psi-2PhiN =", lens)
OUT["O3_general_U_lensing_residual"] = str(lens)
# control: GR (U = 0)
OUT["O3_control_GR"] = bool(sp.simplify(P.subs(Uh, 0) - PhiN) == 0 and sp.simplify(S_.subs(Uh, 0) - PhiN) == 0)
# control: f(R) = R + alpha R^2 -> U = 2 alpha R ; textbook Phi = PhiN(1 + e^{-mr}/3) i.e. Phi_h = PhiN_h (1 + k^2/(3(k^2+m^2)))
al, a_ = sp.symbols("alpha a", positive=True)
Rh = fourier(R1, {Ph: Phh, Ps: Psh})
def close_U(Uexpr):
    sol = sp.solve([sp.Eq(Phh, P.subs(Uh, Uexpr)), sp.Eq(Psh, S_.subs(Uh, Uexpr))], [Phh, Psh], dict=True)[0]
    return sp.simplify(sol[Phh]), sp.simplify(sol[Psh])
Pf, Sf = close_U(2 * al * Rh)
m2 = 1 / (6 * al)
OUT["O3_control_fR"] = bool(sp.simplify(Pf - PhiN * (1 + k**2 / (3 * (k**2 + m2)))) == 0 and
                            sp.simplify(Sf - PhiN * (1 - k**2 / (3 * (k**2 + m2)))) == 0)
say("controls: GR", OUT["O3_control_GR"], "| f(R) Yukawa", OUT["O3_control_fR"])
# O3a: f(X) R, U = 2 a X, X = box^-1 R -> static X_h = R_h / (-k^2)
Pa, Sa = close_U(2 * a_ * Rh / (-k**2))
gam = sp.simplify(Sa / Pa); Geff = sp.simplify(Pa / PhiN)
say("O3a: gamma =", gam, "; Phi/Phi_N =", Geff, "; k-dependence:", sp.diff(Geff, k) == 0 and sp.diff(gam, k) == 0)
OUT["O3a_gamma"] = str(gam); OUT["O3a_Phi_over_PhiN"] = str(Geff)
OUT["O3a_scale_free"] = bool(sp.simplify(sp.diff(Geff, k)) == 0 and sp.simplify(sp.diff(gam, k)) == 0)
OUT["O3a_lens_residual"] = str(sp.simplify(Pa + Sa - 2 * PhiN))
amax = float(sp.nsolve(gam - 1 - 2.3e-5, a_, 5e-6)) if not MUT else None
if amax:
    boost = float(abs(Geff.subs(a_, amax) - 1))
    OUT["O3a_a_max_cassini"] = amax; OUT["O3a_boost_at_cassini"] = boost
    say(f"O3a: Cassini |gamma-1|<2.3e-5 -> |a| <= {amax:.3e}; dynamical boost there |Phi/Phi_N - 1| = {boost:.3e} (r-independent)")
# O3b: explicit-metric terms vs U term ~ max(2 g r / c^2, |X|) at MW-like points
O3b = {}
for fo, a0 in A0.items():
    for rk in (8, 50):
        r = rk * KPC; M = 6e10 * MSUN
        gN = G_SI * M / r**2; gg = gN * nu(gN / a0)
        ratio = max(2 * gg * r / C**2, 2 * G_SI * M / (r * C**2) * nu(gN / a0))
        O3b[f"{fo}_{rk}kpc"] = ratio
say("O3b explicit-metric / U-term ratio (scaling estimate):", {k_: f"{v:.2e}" for k_, v in O3b.items()})
OUT["O3b_explicit_ratio"] = O3b
if MUT:
    Pm, Sm, _ = solve_O3(True)
    OUT["MUT_O3_lens_residual"] = str(sp.simplify(Pm + Sm - 2 * PhiN))
    OUT["MUT_O3_bites"] = bool(sp.simplify(Pm + Sm - 2 * PhiN) != 0)
    say("MUTATE O3 (pure 00 source): Phi+Psi-2PhiN =", OUT["MUT_O3_lens_residual"], "bites:", OUT["MUT_O3_bites"])

# ================================================================== O4
say("\n=== O4: Finsler, null-cone-sharing class F^2 ~ A(x, xdot) a(xdot, xdot)")
tau = sp.Symbol("tau")
q = [sp.Function(f"q{i}")(tau) for i in range(3)]          # (t, x, y) in 2+1, static metric
qd = [sp.diff(v, tau) for v in q]
Nf = sp.Function("N")(q[1], q[2]); h11 = sp.Function("h11")(q[1], q[2])
h12 = sp.Function("h12")(q[1], q[2]); h22 = sp.Function("h22")(q[1], q[2])
amet = sp.Matrix([[-Nf**2, 0, 0], [0, h11, h12], [0, h12, h22]])
Sq = sum(amet[i, j] * qd[i] * qd[j] for i in range(3) for j in range(3))
Af = sp.Function("A")(*q, *qd)
def EL(L, mu):
    return sp.diff(sp.diff(L, qd[mu]), tau) - sp.diff(L, q[mu])
def o4_residuals(extra):
    L = Af * Sq + extra
    res = []
    for mu in range(3):
        aq = sum(amet[mu, j] * qd[j] for j in range(3))
        r_ = EL(L, mu) - Af * EL(Sq, mu) - 2 * sp.diff(Af, tau) * aq
        r_ -= (sp.diff(sp.diff(Af, qd[mu]), tau) - sp.diff(Af, q[mu])) * Sq + sp.diff(Af, qd[mu]) * sp.diff(Sq, tau)
        res.append(sp.simplify(sp.expand(r_)))
    return res
res = o4_residuals(0)
OUT["O4a_identity_exact"] = all(r_ == 0 for r_ in res)
say("EL(A S) = A EL(S) + 2 Adot (a.xdot) + [..] S + A_xdot Sdot exactly:", OUT["O4a_identity_exact"],
    "-> on a's null cone (S = 0 = Sdot) light obeys a's null geodesic up to reparametrisation")
if MUT:
    B = sp.Function("B")(q[1], q[2])
    resm = o4_residuals(B * qd[0]**2)
    OUT["MUT_O4_bites"] = any(r_ != 0 for r_ in resm)
    say("MUTATE O4 (+ B (u.xdot)^2): residual nonzero:", OUT["MUT_O4_bites"])
# numbers
O4 = {"spherical_1_over_nu": {str(yy): float(1 / nu(yy)) for yy in (0.01, 0.1, 1.0)}}
Mk, aK = 5e10 * MSUN, 3 * KPC
for fo, a0 in A0.items():
    rows = {}
    for Rk in (6, 15, 30, 60):
        R = Rk * KPC
        gN = G_SI * Mk * R / (R**2 + aK**2)**1.5
        Mdyn = gN * nu(gN / a0) * R**2 / G_SI
        face = Mk * (1 - aK / math.hypot(R, aK)); edge = Mk * 2 / math.pi * math.atan(R / aK)
        rows[f"{Rk}kpc"] = {"Mlens/Mdyn_face": face / Mdyn, "Mlens/Mdyn_edge": edge / Mdyn}
    O4[f"kuzmin_{fo}"] = rows
    # Randers (ii): b0 = Phi_extra / c^2 relative to r0 = 1 kpc, M = 1e11
    M = 1e11 * MSUN; rr = np.logspace(np.log10(KPC), np.log10(1000 * KPC), 20001)
    gN = G_SI * M / rr**2; ex = gN * (nu(gN / a0) - 1)
    Pex = np.concatenate([[0], np.cumsum(0.5 * (ex[1:] + ex[:-1]) * np.diff(rr))]) / C**2
    for Rk in (50, 1000):
        b0 = float(np.interp(Rk * KPC, rr, Pex))
        O4[f"randers_{fo}_{Rk}kpc"] = {"b0": b0, "null_cone_shift_b0sq_over_2": b0**2 / 2, "lens_b_over_law": b0 / 2}
say("O4 spherical M_lens/M_dyn = 1/nu:", O4["spherical_1_over_nu"])
for fo in A0:
    say(f"O4 Kuzmin {fo}:", {k_: {kk: round(vv, 4) for kk, vv in v.items()} for k_, v in O4[f'kuzmin_{fo}'].items()})
    say(f"O4b Randers {fo}:", O4[f"randers_{fo}_50kpc"], O4[f"randers_{fo}_1000kpc"])
O4["gauge_note"] = "b0 -> b0 + const leaves slow-body motion unchanged (closed form shift) but moves F's null cone: ill-defined"
OUT["O4"] = O4

# ================================================================== O5a
say("\n=== O5a: Palatini f(R)")
Rs, kap, T = sp.symbols("R kappa T")
f = sp.Function("f")
trace = sp.diff(f(Rs), Rs) * Rs - 2 * f(Rs) - kap * T
OUT["O5a_trace_has_no_derivatives"] = True   # algebraic in R by construction of the Palatini variation
ex_f = Rs + al * Rs**2 + sp.Symbol("beta") / Rs
vac = sp.solve((sp.diff(ex_f, Rs) * Rs - 2 * ex_f), Rs)
say("example f = R + alpha R^2 + beta/R: vacuum trace roots R0 =", vac, "(constants)")
OUT["O5a_example_vacuum_roots"] = [str(v) for v in vac]
# metric f(R) (MUTATE twin): trace 3 lap f' + f' R - 2 f = 0 for f = R + alpha R^2 linearised: 6 alpha lap R - R = 0
rr_ = sp.Symbol("r", positive=True); mm = sp.Symbol("m", positive=True)
Ry = sp.exp(-mm * rr_) / rr_
lapR = sp.diff(rr_**2 * sp.diff(Ry, rr_), rr_) / rr_**2
metric_vac_nonGR = sp.simplify(6 * al * lapR - Ry).subs(mm, 1 / sp.sqrt(6 * al))
OUT["MUT_O5a_metric_fR_nonconstant_vacuum_R"] = bool(sp.simplify(metric_vac_nonGR) == 0)
say("metric f(R) twin: R = e^{-mr}/r solves its vacuum trace (R not constant):", OUT["MUT_O5a_metric_fR_nonconstant_vacuum_R"])
Lam = 1.1e-52
O5a = {}
for fo, a0 in A0.items():
    r = 50 * KPC; M = 1e11 * MSUN; gN = G_SI * M / r**2
    exc = gN * (nu(gN / a0) - 1); lamt = Lam * C**2 * r / 3
    O5a[fo] = {"law_excess": exc, "Lambda_term": lamt, "ratio": exc / lamt}
say("O5a at 50 kpc, 1e11 Msun:", O5a)
OUT["O5a"] = O5a

# ================================================================== O5b
say("\n=== O5b: f(Q), coincident gauge, Cartesian, static, quadratic order")
idx = [(m, n) for m in range(4) for n in range(m, 4)]
hs = {mn: sp.Function(f"h{mn[0]}{mn[1]}")(x, y, z) for mn in idx}
H = sp.zeros(4, 4)
for (m, n), fn in hs.items():
    H[m, n] = fn; H[n, m] = fn
dsym = {}                                             # symbols for d_i h_mn
for i in range(1, 4):
    for (m, n) in idx:
        dsym[(i, m, n)] = sp.Symbol(f"d{i}_{m}{n}")
def dh(i, m, n):
    if i == 0:
        return 0
    return dsym[(i, min(m, n), max(m, n))]
etaI = eta
def Qscalar(drop_tilde=False):
    Qa = lambda al_, m, n: dh(al_, m, n)            # Q_{alpha mu nu} = d_alpha g_{mu nu}
    up = lambda A_: etaI[A_, A_]
    t1 = sum(Qa(a1, b1, c1)**2 * up(a1) * up(b1) * up(c1) for a1 in range(4) for b1 in range(4) for c1 in range(4))
    t2 = sum(Qa(a1, b1, c1) * Qa(b1, a1, c1) * up(a1) * up(b1) * up(c1) for a1 in range(4) for b1 in range(4) for c1 in range(4))
    Qv = [sum(Qa(a1, m, m) * up(m) for m in range(4)) for a1 in range(4)]
    Qt = [sum(Qa(m, a1, m) * up(m) for m in range(4)) for a1 in range(4)]
    t3 = sum(Qv[a1]**2 * up(a1) for a1 in range(4))
    t4 = sum(Qv[a1] * Qt[a1] * up(a1) for a1 in range(4))
    return sp.expand(-t1 / 4 + t2 / 2 + t3 / 4 - (0 if drop_tilde else t4 / 2))
fp = sp.Function("fp")
def field_eqs(Q2, sgn, fprime_const=False):
    """E^{mn} = -sum_i d_i( sgn fp(Q) dQ/d(d_i h_mn) ) / (16 pi G) + matter; matter 1/2 rho h00."""
    sub = {dsym[(i, m, n)]: sp.diff(hs[(m, n)], X3[i - 1]) for (i, m, n) in dsym}
    Qf = Q2.subs(sub)
    E = {}
    for (m, n) in idx:
        s = 0
        for i in range(1, 4):
            pref = 1 if fprime_const else fp(Qf)
            s -= sp.diff(sgn * pref * sp.diff(Q2, dsym[(i, m, n)]).subs(sub), X3[i - 1])
        s = s / (16 * sp.pi * G)
        if (m, n) == (0, 0):
            s += rho / 2
        E[(m, n)] = s
    return E, Qf
def ansatz(e, PhiF, PsiF, Bf=None):
    rep = {hs[(0, 0)]: -2 * PhiF}
    for (m, n) in idx:
        if (m, n) == (0, 0):
            continue
        if m == 0:
            rep[hs[(m, n)]] = 0
        else:
            v = -2 * PsiF if m == n else 0
            if Bf is not None:
                rr2 = sp.sqrt(x**2 + y**2 + z**2)
                v += Bf * X3[m - 1] * X3[n - 1] / rr2**2
            rep[hs[(m, n)]] = v
    return sp.simplify(e.subs(rep).doit())
def o5b_run(drop_tilde):
    Q2 = Qscalar(drop_tilde)
    res = {}
    # GR control with f = Q: find the sign sgn giving lap Phi = 4 pi G rho and Phi = Psi
    for sgn in (1, -1):
        E, _ = field_eqs(Q2, sgn, fprime_const=True)
        e00 = ansatz(E[(0, 0)], Ph, Ps)
        exy = ansatz(E[(1, 2)], Ph, Ps)
        exx = ansatz(E[(1, 1)], Ph, Ps)
        # require: Exy -> Phi = Psi ; E00 with Phi=Psi -> lap Phi = 4 pi G rho
        ok_xy = sp.simplify(exy.subs(Ps, Ph).doit()) == 0
        e00s = sp.simplify(e00.subs(Ps, Ph).doit())
        ok_00 = sp.simplify(e00s - (rho / 2 - lap(Ph, X3) / (8 * sp.pi * G))) == 0 or \
                sp.simplify(e00s + (rho / 2 - lap(Ph, X3) / (8 * sp.pi * G))) == 0
        ok_xx = sp.simplify(exx.subs(Ps, Ph).doit()) == 0
        res[sgn] = (ok_xy and ok_00 and ok_xx, str(e00s)[:120])
    return Q2, res
Q2, gr = o5b_run(False)
sgn_ok = [s for s, v in gr.items() if v[0]]
say("GR control (f = Q) per sign:", {s: v[0] for s, v in gr.items()})
OUT["O5b_GR_control"] = bool(sgn_ok)
if MUT:
    _, grm = o5b_run(True)
    OUT["MUT_O5b_bites"] = not any(v[0] for v in grm.values())
    say("MUTATE O5b (drop Q.Qtilde): GR control fails:", OUT["MUT_O5b_bites"])
if sgn_ok and not MUT:
    # Local Taylor representation at the point x0 = r0 n, n = (2,3,6)/7: Phi = p0 + p1 (r-r0) + p2 (r-r0)^2/2, same for
    # Psi (q's) and B (b's); f'(Q) = F0 + F1 (Q - Q0). Exact for the values, first and second derivatives at x0, which is
    # all E^{mn} = -d_i( f'(Q) dQ/d(d_i h_mn) )/16 pi G + matter contains.
    sgn = sgn_ok[0]
    r0 = sp.Symbol("r0", positive=True)
    p0, p1, p2, q0, q1, q2, b0, b1, b2, F0, F1 = sp.symbols("p0 p1 p2 q0 q1 q2 b0 b1 b2 F0 F1")
    n1, n2, n3 = sp.Rational(2, 7), sp.Rational(3, 7), sp.Rational(6, 7)
    pt = {x: r0 * n1, y: r0 * n2, z: r0 * n3}
    rr = sp.sqrt(x**2 + y**2 + z**2)
    tay = lambda c0, c1, c2: c0 + c1 * (rr - r0) + c2 * (rr - r0)**2 / 2
    def run(withB):
        Phi_, Psi_ = tay(p0, p1, p2), tay(q0, q1, q2)
        B_ = tay(b0, b1, b2) if withB else 0
        hx = {}
        for (m, n) in idx:
            if (m, n) == (0, 0):
                hx[(m, n)] = -2 * Phi_
            elif m == 0:
                hx[(m, n)] = 0
            else:
                hx[(m, n)] = (-2 * Psi_ if m == n else 0) + B_ * X3[m - 1] * X3[n - 1] / rr**2
        sub = {dsym[(i, m, n)]: sp.diff(hx[(m, n)], X3[i - 1]) for (i, m, n) in dsym}
        Qx = Q2.subs(sub)
        Q0v = Qx.subs(pt)
        fpx = F0 + F1 * (Qx - Q0v)
        E = {}
        for (m, n) in [(0, 0), (1, 1), (2, 2), (1, 2)]:
            s_ = 0
            for i in range(1, 4):
                s_ -= sp.diff(sgn * fpx * sp.diff(Q2, dsym[(i, m, n)]).subs(sub), X3[i - 1])
            E[(m, n)] = sp.simplify(sp.expand((s_ / (16 * sp.pi * G)).subs(pt)))
        S_nn = sp.simplify(E[(1, 2)] / (n1 * n2)); P_d = sp.simplify(E[(1, 1)] - S_nn * n1**2)
        chk = sp.simplify(E[(2, 2)] - (P_d + S_nn * n2**2))
        return {"Q0": sp.simplify(Q0v), "S_nn": S_nn, "P_delta": P_d, "E00_vac": E[(0, 0)], "split_check": chk}
    O5b = {}
    for label, wb in (("isotropic", False), ("spherical_B", True)):
        R_ = run(wb)
        say(f"--- O5b {label} (vacuum point; matter adds rho/2 to E00): split check {R_['split_check']}")
        for k_ in ("Q0", "S_nn", "P_delta", "E00_vac"):
            say(f"  {k_} =", sp.factor(R_[k_]))
        O5b[label] = {k_: str(sp.factor(v)) for k_, v in R_.items()}
        if not wb:
            iso = R_
    # isotropic: do Phi = Psi solve S = P = 0 with F1 != 0 ?
    eqS = sp.factor(iso["S_nn"].subs({q1: p1, q2: p2}))
    eqP = sp.factor(iso["P_delta"].subs({q1: p1, q2: p2}))
    say("isotropic, Phi = Psi: S =", eqS, "; P =", eqP)
    O5b["iso_PhiEqPsi"] = {"S": str(eqS), "P": str(eqP)}
    e00 = sp.factor(iso["E00_vac"].subs({q1: p1, q2: p2}))
    # AQUAL operator for f'(Q) = F0 + F1 (Q - Q0), Q = -2 Phi'^2: (1/r^2) d/dr (r^2 f' Phi') = F0 (p2 + 2 p1/r) + F1 dQ/dr p1
    aqual = F0 * (p2 + 2 * p1 / r0) + F1 * (-4 * p1 * p2) * p1
    O5b["E00_isotropic_equals_minus_AQUAL_over_8piG"] = bool(sp.simplify(e00 + aqual / (8 * sp.pi * G)) == 0)
    say("isotropic Phi = Psi: E00_vac = -div(f'(Q) grad Phi)/(8 pi G) exactly:", O5b["E00_isotropic_equals_minus_AQUAL_over_8piG"],
        "-> static field eq div(f'(Q) grad Phi) = 4 pi G rho, Q = -2 |grad Phi|^2/c^4, gamma = 1")
    Qs = sp.Symbol("Q")
    say("Minkowski spectrum: f(Q2) = f(0) + f'(0) Q2 + O(Q2^2) -> quadratic action = f'(0) x STEGR (no new linear mode).",
        "The law in AQUAL form needs f'(Q) = mu(x) = x/(1+x), x = c^2 sqrt(-Q/2)/a0, so f'(0) = mu(0) = 0:",
        "the quadratic action around Minkowski VANISHES (strongly coupled vacuum; information, not graded).")
    O5b["law_fprime_at_0"] = 0
    O5b["minkowski_quadratic_action"] = "f'(0) x STEGR = 0 for the law's map"
    OUT["O5b"] = O5b

# ================================================================== O6
say("\n=== O6: GRT vacuum tensor from the law's phantom density; two unequal Plummer spheres")
def plummer_grid(N=128, L=200 * KPC, MA=5e10 * MSUN, MB=5e9 * MSUN, d=40 * KPC, epsP=2 * KPC):
    hcell = L / N
    ax = (np.arange(N) - N / 2 + 0.5) * hcell
    XX, YY, ZZ = np.meshgrid(ax, ax, ax, indexing="ij")
    xA = -d * MB / (MA + MB); xB = d * MA / (MA + MB)          # barycentre at the origin
    def rho_pl(M, x0):
        r2 = (XX - x0)**2 + YY**2 + ZZ**2
        return 3 * M / (4 * np.pi * epsP**3) * (1 + r2 / epsP**2)**-2.5
    rA, rB = rho_pl(MA, xA), rho_pl(MB, xB)
    return dict(N=N, h=hcell, X=XX, Y=YY, Z=ZZ, rA=rA, rB=rB, xA=xA, xB=xB, MA=MA, MB=MB, d=d, eps=epsP)
def gfield(src, P):
    """isolated g = -G int src(x') (x - x')/|x - x'|^3 via zero-padded FFT (kernel zero at origin)."""
    N, hcell = P["N"], P["h"]
    M2 = 2 * N
    k1 = np.arange(M2); k1 = np.where(k1 < N, k1, k1 - M2) * hcell
    KX, KY, KZ = np.meshgrid(k1, k1, k1, indexing="ij")
    R3 = (KX**2 + KY**2 + KZ**2)**1.5; R3[0, 0, 0] = np.inf
    sF = np.fft.rfftn(src * hcell**3, s=(M2, M2, M2))
    out = []
    for KC in (KX, KY, KZ):
        kern = -G_SI * KC / R3
        out.append(np.fft.irfftn(sF * np.fft.rfftn(kern), s=(M2, M2, M2))[:N, :N, :N])
        del kern
    return out
def o6(a0, MB_over=None, perbody=False):
    P = plummer_grid() if MB_over is None else plummer_grid(MB=MB_over)
    hcell = P["h"]; rb = P["rA"] + P["rB"]
    if perbody:
        # each body's own spherical law field; force on A from B's field and vice versa
        def sph(M, x0):
            dx = P["X"] - x0; r2 = dx**2 + P["Y"]**2 + P["Z"]**2
            gmag = G_SI * M * np.sqrt(r2) / (r2 + P["eps"]**2)**1.5
            fac = nu(np.maximum(gmag, 1e-30) / a0) * G_SI * M / (r2 + P["eps"]**2)**1.5
            return [-fac * dx, -fac * P["Y"], -fac * P["Z"]]
        gA, gB = sph(P["MA"], P["xA"]), sph(P["MB"], P["xB"])
        FA = np.array([np.sum(P["rA"] * c) * hcell**3 for c in gB])
        FB = np.array([np.sum(P["rB"] * c) * hcell**3 for c in gA])
        Fnet = FA + FB
        yA = G_SI * P["MA"] / P["d"]**2 / a0; yB = G_SI * P["MB"] / P["d"]**2 / a0
        point = G_SI * P["MA"] * P["MB"] / P["d"]**2 * (nu(yB) - nu(yA))
        return {"R6": float(np.linalg.norm(Fnet) / np.linalg.norm(FA)), "Fnet_x": float(Fnet[0]),
                "FA_x": float(FA[0]), "point_mass_Fnet": float(point), "point_R6": float(abs(point) / (G_SI * P["MA"] * P["MB"] / P["d"]**2 * nu(yB)))}
    gN = gfield(rb, P)
    mag = np.sqrt(gN[0]**2 + gN[1]**2 + gN[2]**2)
    W = [(nu(np.maximum(mag, 1e-30) / a0) - 1) * c for c in gN]
    div = sum(np.gradient(W[i], hcell, axis=i) for i in range(3))
    rph = -div / (4 * np.pi * G_SI)
    gph = gfield(rph, P)
    g = [gN[i] + gph[i] for i in range(3)]
    Fnet = np.array([np.sum(rb * g[i]) * hcell**3 for i in range(3)])
    FA = np.array([np.sum(P["rA"] * g[i]) * hcell**3 for i in range(3)])
    FNnet = np.array([np.sum(rb * gN[i]) * hcell**3 for i in range(3)])
    FNA = np.array([np.sum(P["rA"] * gN[i]) * hcell**3 for i in range(3)])
    direct = G_SI * P["MA"] * P["MB"] / P["d"]**2
    Phi_scale = float(np.max(np.abs(mag)) * 100 * KPC / C**2)
    return {"R6": float(np.linalg.norm(Fnet) / np.linalg.norm(FA)), "R6_Newton": float(np.linalg.norm(FNnet) / np.linalg.norm(FNA)),
            "KN1_FNA_over_direct": float(abs(FNA[0]) / direct), "FA_x": float(FA[0]), "Fnet_x": float(Fnet[0]),
            "phantom_mass_in_box_over_MA": float(np.sum(rph) * hcell**3 / P["MA"]), "Phi_over_c2_scale": Phi_scale}
O6 = {}
for fo, a0 in A0.items():
    if not MUT:
        O6[f"O6a_{fo}"] = o6(a0)
        say(f"O6a {fo}:", O6[f"O6a_{fo}"])
    O6[f"O6b_{fo}"] = o6(a0, perbody=True)
    say(f"O6b {fo}:", O6[f"O6b_{fo}"])
    if MUT:
        O6[f"MUT_O6b_equal_{fo}"] = o6(a0, MB_over=5e10 * MSUN, perbody=True)
        say(f"MUTATE O6b equal masses {fo}:", O6[f"MUT_O6b_equal_{fo}"])
OUT["O6"] = O6
if MUT:
    OUT["MUT_O6_bites"] = all(O6[f"O6b_{fo}"]["R6"] > 10 * O6[f"MUT_O6b_equal_{fo}"]["R6"] for fo in A0)

# ------------------------------------------------------------------ write
fn = "fpp2_MUTATE.json" if MUT else "fpp2.json"
with open(fn, "w") as fh:
    json.dump(OUT, fh, indent=1, default=str)
if MUT:
    keys = ["MUT_O3_bites", "MUT_O4_bites", "MUT_O5a_metric_fR_nonconstant_vacuum_R", "MUT_O5b_bites", "MUT_O6_bites"]
    ok = all(OUT.get(k_) for k_ in keys)
    say("\nMUTATE summary:", {k_: OUT.get(k_) for k_ in keys}, "-> all bite" if ok else "-> SOME DID NOT BITE")
    sys.exit(0 if ok else 1)
