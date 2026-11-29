#!/usr/bin/env python3
"""SLP1 symbolic derivations (criteria sha256 581a66a1...).
T1 rest lemma, T4 vorticity key, T2 quadratic Lagrangian of (delta tau, zeta) with a generic key f(gamma),
KA1 (boosted dust sound at f1 = f2 = 0), KA2 (c_s^2 = (Q0-1)/Q0 at v0 -> 0).
1+1 dimensions, signature (-,+), c = 1, overall 1/K divided out. u = (cosh eta, sinh eta), eta = eta0 + zeta.
Writes slp1_derive.out / .json; slp1_numbers.py imports build_H() from here.
"""
import json, sys
import sympy as sp

OUT = {}
log = []
def p(*a):
    s = " ".join(str(x) for x in a); print(s); log.append(s)

t, x = sp.symbols('t x', real=True)
Q0 = sp.symbols('Q0', positive=True)
E0, En = sp.symbols('E0 En', positive=True)   # exp(eta0), exp(etan)
ch = lambda E: (E + 1/E)/2
sh = lambda E: (E - 1/E)/2
f0, f1, f2 = sp.symbols('f0 f1 f2', real=True)
C, c123 = sp.symbols('C c123', positive=True)
eps = sp.symbols('epsilon')
pt, px, z, zt, zx = sp.symbols('phi_t phi_x zeta zeta_t zeta_x', real=True)


def lagrangian_second_order(mt1=False):
    """L/K to second order in (phi, zeta) around tau = Q0 (cosh etan t - sinh etan x), eta = eta0."""
    tt = Q0*ch(En) + eps*pt          # tau_t
    tx = -Q0*sh(En) + eps*px         # tau_x
    Q = sp.sqrt(tt**2 - tx**2)
    cz, sz = (sp.Integer(1), sp.Integer(0)) if mt1 else (sp.cosh(eps*z), sp.sinh(eps*z))
    cu = ch(E0)*cz + sh(E0)*sz       # cosh(eta0 + zeta)
    su = sh(E0)*cz + ch(E0)*sz
    gam = (cu*tt + su*tx)/Q          # -u.n
    gbar = ch(E0)*ch(En) - sh(E0)*sh(En)
    dg = gam - gbar
    fser = f0 + f1*dg + f2*dg**2/2
    Ld = fser*(Q - 1)**2/2
    ud = ch(E0)*zt + sh(E0)*zx
    sd = sh(E0)*zt + ch(E0)*zx
    Lu = eps**2*(C*ud**2 - c123*sd**2)/4
    L = (Ld + Lu).subs(eps, 1)
    vars_ = [pt, px, z, zt, zx]
    zero = {v_: 0 for v_ in vars_}
    L1 = sp.factor(sum(sp.diff(L, v_).subs(zero)*v_ for v_ in vars_))
    H = sp.Matrix(5, 5, lambda i, j: sp.factor(sp.diff(L, vars_[i], vars_[j]).subs(zero)))
    return L1, H


def build_H(mt1=False):
    L1, H = lagrangian_second_order(mt1)
    return L1, H, [pt, px, z, zt, zx]


def main(mutate=False):
    p("SLP1 derive", "MUTATE" if mutate else "")
    # ---------------- T1 -----------------
    a, b = sp.symbols('a b', real=True)
    ua = sp.Matrix([sp.cosh(a), sp.sinh(a)]); ub = sp.Matrix([sp.cosh(b), sp.sinh(b)])
    eta_m = sp.diag(-1, 1)
    g_rel = sp.simplify(-(ua.T*eta_m*ub)[0])
    T1a = sp.simplify(g_rel - sp.cosh(a - b)) == 0
    p("T1(a) gamma_rel(u(a), n(b)) =", g_rel, "= cosh(a-b) >= 1, = 1 iff a = b:", T1a)
    # 3+1 small relative velocity: gamma - 1 second order
    dv = sp.symbols('dv1:4', real=True); w = sp.symbols('w1:4', real=True)
    s_ = sp.symbols('s')
    def four(vv):
        v2 = sum(vi**2 for vi in vv); G = 1/sp.sqrt(1 - v2)
        return [G] + [G*vi for vi in vv]
    U = four([s_*wi for wi in w]); N = four([s_*(wi + di) for wi, di in zip(w, dv)])
    gr = -(-U[0]*N[0] + sum(U[i]*N[i] for i in range(1, 4)))
    ser = sp.series(gr, s_, 0, 3).removeO()
    T1b_lin = sp.simplify(ser.coeff(s_, 1)) == 0
    T1b_quad = sp.simplify(ser.coeff(s_, 2) - sum(d**2 for d in dv)/2) == 0
    p("T1(b) on FRW u = n; around it gamma - 1 has no linear term:", T1b_lin, "; quadratic term = |dv|^2/2:", T1b_quad)
    # static: both proportional to the Killing vector -> equal unit vectors
    N0 = sp.symbols('N0', positive=True)
    xi = sp.Matrix([1/N0, 0])        # unit static observer in diag(-N0^2, 1)
    gm = sp.diag(-N0**2, 1)
    T1c = sp.simplify(-(xi.T*gm*xi)[0] - 1) == 0
    p("T1(c) static: u = n = Killing/|Killing| gives gamma_rel = 1:", T1c)
    OUT['T1'] = dict(a=bool(T1a), b_linear_zero=bool(T1b_lin), b_quadratic=bool(T1b_quad), c=bool(T1c))

    # ---------------- T4 -----------------
    T_, X, Y, Z = sp.symbols('T X Y Z', real=True)
    co = [T_, X, Y, Z]
    eta4 = sp.diag(-1, 1, 1, 1)
    tau4 = T_ + sp.Rational(1, 7)*X**2*T_ + sp.Rational(2, 11)*X*Y + sp.Rational(1, 5)*Z**3 - sp.Rational(3, 13)*T_**2*Y
    dtau = [sp.diff(tau4, c_) for c_ in co]
    Q4 = sp.sqrt(-sum(eta4[i, i]*dtau[i]**2 for i in range(4)))
    nl = [-d/Q4 for d in dtau]                       # n_m
    nu = [eta4[i, i]*nl[i] for i in range(4)]        # n^m
    h = [[eta4[i, j] + nl[i]*nl[j] for j in range(4)] for i in range(4)]   # h_mn (lower)
    hm = [[sum(eta4[i, k]*h[k][j] for k in range(4)) for j in range(4)] for i in range(4)]  # h^i_j
    curl = [[(sp.diff(nl[j], co[i]) - sp.diff(nl[i], co[j]))/2 for j in range(4)] for i in range(4)]
    pt0 = {T_: sp.Rational(3, 10), X: sp.Rational(-1, 4), Y: sp.Rational(2, 5), Z: sp.Rational(1, 3)}
    hmN = [[sp.N(hm[i][j].subs(pt0), 50) for j in range(4)] for i in range(4)]
    cuN = [[sp.N(curl[i][j].subs(pt0), 50) for j in range(4)] for i in range(4)]
    om_n = max(abs(float(sum(hmN[c_][aa]*hmN[d_][bb]*cuN[c_][d_] for c_ in range(4) for d_ in range(4))))
               for aa in range(4) for bb in range(4))
    p("T4 omega[n] max component at a generic point (polynomial tau):", om_n)
    # spherical u: u_m = (-A(t,r), B(t,r) x_i/r), normalised; projected curl
    r = sp.sqrt(X**2 + Y**2 + Z**2)
    Bf = sp.exp(-r)*T_/3 + r**2/9          # any radial profile
    vel = [Bf*X/r, Bf*Y/r, Bf*Z/r]
    G = 1/sp.sqrt(1 - sum(v_**2 for v_ in vel))
    ul = [-G] + [G*v_ for v_ in vel]
    huu = [[eta4[i, j] + ul[i]*ul[j] for j in range(4)] for i in range(4)]
    hmu = [[sum(eta4[i, k]*huu[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    curlu = [[(sp.diff(ul[j], co[i]) - sp.diff(ul[i], co[j]))/2 for j in range(4)] for i in range(4)]
    pt1 = {T_: sp.Rational(1, 2), X: sp.Rational(1, 3), Y: sp.Rational(-1, 5), Z: sp.Rational(2, 7)}
    hmN = [[sp.N(hmu[i][j].subs(pt1), 50) for j in range(4)] for i in range(4)]
    cuN = [[sp.N(curlu[i][j].subs(pt1), 50) for j in range(4)] for i in range(4)]
    om_u = max(abs(float(sum(hmN[c_][aa]*hmN[d_][bb]*cuN[c_][d_] for c_ in range(4) for d_ in range(4))))
               for aa in range(4) for bb in range(4))
    p("T4 omega[u] max component, spherically symmetric u:", om_u)
    OUT['T4'] = dict(omega_n=om_n, omega_u_spherical=om_u,
                     word=("VORTICITY KEY INERT IN SPHERICAL INFALL" if om_n < 1e-30 and om_u < 1e-30 else "NOT INERT"))
    p("T4 word:", OUT['T4']['word'])

    # ---------------- T2 -----------------
    L1, H, vars_ = build_H()
    p("T2 first-order (tadpole) part L1 =", L1)
    zeta_tad = sp.simplify(sp.diff(L1, z))
    p("T2 tadpole on zeta (the key's drag on the frame, /K):", zeta_tad)
    OUT['T2_tadpole'] = str(zeta_tad)
    Hs = H
    OUT['T2_H'] = [[str(Hs[i, j]) for j in range(5)] for i in range(5)]
    # frame rest (eta0 = 0), dust at v0 = tanh(etan): kinetic matrix of (phi_t, zeta_t)
    Kfr = sp.Matrix([[Hs[0, 0], Hs[0, 3]], [Hs[3, 0], Hs[3, 3]]]).subs(E0, 1).applyfunc(sp.factor)
    p("T2 G0 kinetic matrix, frame rest frame:", Kfr)
    Kdu = sp.Matrix([[Hs[0, 0], Hs[0, 3]], [Hs[3, 0], Hs[3, 3]]]).subs(En, 1).applyfunc(sp.factor)
    p("T2 G0 kinetic matrix, dust rest frame:", Kdu)
    OUT['G0_frame_rest'] = [[str(Kfr[i, j]) for j in range(2)] for i in range(2)]
    OUT['G0_dust_rest'] = [[str(Kdu[i, j]) for j in range(2)] for i in range(2)]

    # KA1: f1 = f2 = 0, frame rest; dust branch omega = k (v0 +- cs)/(1 +- v0 cs)
    om, k = sp.symbols('omega k', real=True)
    qq = sp.symbols('q', positive=True)
    D = sp.Matrix([[-sp.I*om, 0], [sp.I*k, 0], [0, 1], [0, -sp.I*om], [0, sp.I*k]])
    M = (D.H*Hs*D)
    sub0 = {f1: 0, f2: 0, E0: 1}
    M0 = M.subs(sub0).subs(Q0, 1 + qq).applyfunc(sp.factor)
    off = sp.simplify(M0[0, 1])
    v0, cs = sp.symbols('v0 c_s', positive=True)
    dust = sp.factor(M0[0, 0].subs(En, sp.sqrt((1 + v0)/(1 - v0))))
    cs2 = qq/(1 + qq)
    roots = [k*(v0 + sp.sqrt(cs2))/(1 + v0*sp.sqrt(cs2)), k*(v0 - sp.sqrt(cs2))/(1 - v0*sp.sqrt(cs2))]
    res = [sp.simplify(dust.subs(om, r_)) for r_ in roots]
    frame = sp.simplify(M0[1, 1])
    fr_ok = sp.simplify(frame.subs(om, k*sp.sqrt(c123/C))) == 0
    KA1 = (off == 0) and all(r_ == 0 for r_ in res) and fr_ok
    if mutate:
        pass
    p("KA1 (f1 = f2 = 0): mixing", off, "; dust residuals", res, "; frame omega^2 = c123/C k^2:", fr_ok, "->", "PASS" if KA1 else "FAIL")
    # KA2: v0 -> 0 dust sound speed
    dust0 = sp.factor(M0[0, 0].subs(En, 1))
    sol = sp.solve(sp.Eq(dust0, 0), om)
    cs_found = [sp.simplify((s_/k)**2) for s_ in sol]
    KA2 = all(sp.simplify(c_ - cs2) == 0 for c_ in cs_found) and len(cs_found) > 0
    p("KA2 (v0 -> 0): omega^2/k^2 =", cs_found, "vs (Q0-1)/Q0 ->", "PASS" if KA2 else "FAIL")
    OUT['KA1'] = bool(KA1); OUT['KA2'] = bool(KA2)

    # analytic: frame-rest kinetic entry for phi and the static (v0 = 0) frame mass term
    mass_zeta_static = sp.factor(Hs[2, 2].subs({E0: 1, En: 1}))
    p("T2 zeta mass entry H_zz at v0 = 0 (L2 = H_zz zeta^2/2; stable needs H_zz <= 0):", mass_zeta_static)
    Hzz_v = sp.factor(Hs[2, 2].subs(E0, 1))
    p("T2 zeta mass entry H_zz, frame rest, dust at rapidity etan:", Hzz_v)
    OUT['H_zz_static'] = str(mass_zeta_static); OUT['H_zz'] = str(Hzz_v)
    json.dump(OUT, open('slp1_derive.json', 'w'), indent=1)
    open('slp1_derive.out', 'w').write("\n".join(log) + "\n")


if __name__ == '__main__':
    main(mutate='--mutate' in sys.argv)
