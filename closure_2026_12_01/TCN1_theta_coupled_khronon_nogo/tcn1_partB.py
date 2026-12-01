"""TCN1 Q2: quadratic action of R + alpha a^2 - (beta/2) theta^2 + K(Q) on Minkowski, from the covariant expressions.

Scalar perturbations depending on (t, x); metric g00 = -(1+2 e Phi), g0x = e B_x, gxx = 1 - 2 e Psi + 2 e E_xx,
gyy = gzz = 1 - 2 e Psi; khronon tau = (1 + d) t + e pi (d = Qbar - 1, used only for the dust gradient term).
sqrt(-g) R is replaced by the Landau-Lifshitz Gamma-Gamma Lagrangian (differs by a total derivative).
Everything truncated at e^2. Output: omega^2 in Newtonian gauge (B = E = 0) and unitary gauge (pi = 0, E = 0).
"""
import json
import sympy as sp

t, x = sp.symbols('t x', real=True)
e, d = sp.symbols('epsilon delta')
al, be, K2 = sp.symbols('alpha beta K_2', positive=True)
k, w2 = sp.symbols('k omega2')
w = sp.Symbol('omega')
Phi, B, Psi, E, pi = [sp.Function(n)(t, x) for n in ('Phi', 'B', 'Psi', 'E', 'pi')]
X = [t, x, sp.Symbol('y'), sp.Symbol('z')]


def tr(ex, n=2):
    ex = sp.expand(ex)
    return sum(ex.coeff(e, i) * e**i for i in range(n + 1))


def run(theta_metric_term=True, Kfun=None, dust=False):
    h = sp.zeros(4, 4)
    h[0, 0] = -2 * Phi
    h[0, 1] = h[1, 0] = sp.diff(B, x)
    h[1, 1] = -2 * Psi + 2 * sp.diff(E, x, 2)
    h[2, 2] = h[3, 3] = -2 * Psi
    eta = sp.diag(-1, 1, 1, 1)
    g = eta + e * h
    hu = eta * h * eta
    gi = eta - e * hu + e**2 * hu * h * eta
    gi = gi.applyfunc(tr)
    sqrtg = tr(sp.sqrt(-g.det()).series(e, 0, 3).removeO())
    Gam = [[[tr(sum(gi[a, l] * (sp.diff(g[l, m], X[n]) + sp.diff(g[l, n], X[m]) - sp.diff(g[m, n], X[l]))
                    for l in range(4)) / 2) for n in range(4)] for m in range(4)] for a in range(4)]
    LL = 0
    for i in range(4):
        for kk in range(4):
            if gi[i, kk] == 0:
                continue
            s = 0
            for m in range(4):
                for l in range(4):
                    s += Gam[m][i][l] * Gam[l][kk][m] - Gam[l][i][kk] * Gam[m][l][m]
            LL += gi[i, kk] * s
    LGR = tr(sqrtg * tr(LL))
    tau = (1 + d) * t + e * pi
    dtau = [sp.diff(tau, X[m]) for m in range(4)]
    Q2 = tr(-sum(gi[m, n] * dtau[m] * dtau[n] for m in range(4) for n in range(4)))
    Q = sp.sqrt(Q2)
    Qs = tr(sp.series(Q, e, 0, 3).removeO())
    Qinv = tr(sp.series(1 / Q, e, 0, 3).removeO())
    ul = [tr(-dtau[m] * Qinv) for m in range(4)]
    uu = [tr(sum(gi[m, n] * ul[n] for n in range(4))) for m in range(4)]
    Du = [[tr(sp.diff(ul[n], X[m]) - sum(Gam[l][m][n] * ul[l] for l in range(4))) for n in range(4)] for m in range(4)]
    acc = [tr(sum(uu[m] * Du[m][n] for m in range(4))) for n in range(4)]
    a2 = tr(sum(gi[m, n] * acc[m] * acc[n] for m in range(4) for n in range(4)))
    if theta_metric_term:
        theta = tr(sum(sp.diff(sqrtg * uu[m], X[m]) for m in range(4)) * tr(sp.series(1 / sp.sqrt(-g.det()), e, 0, 3).removeO()))
    else:  # TW2: delta theta without the metric volume change (only the pi gradient)
        theta = -e * sp.diff(pi, x, 2) * (1 + 0 * d)
    Kq = K2 * (Qs - 1)**2 if Kfun is None else Kfun(Qs)
    L = tr(sqrtg * (al * a2 - be / 2 * tr(theta**2) + Kq))
    L = LGR + L
    L2 = sp.expand(L).coeff(e, 2)
    if not dust:
        L2 = L2.subs(d, 0)
    else:
        L2 = sp.expand(sp.series(L2, d, 0, 2).removeO())
    return sp.simplify(L2), Qs, theta


def omega2(L2, fields):
    eqs = sp.euler_equations(L2, fields, [t, x])
    A = sp.symbols('A0:%d' % len(fields))
    ph = sp.exp(sp.I * (k * x - w * t))
    sub = {f: A[i] * ph for i, f in enumerate(fields)}
    M = sp.zeros(len(fields), len(fields))
    for i, eq in enumerate(eqs):
        ex = sp.expand(sp.simplify(eq.lhs.subs(sub).doit() / ph))
        for j in range(len(fields)):
            M[i, j] = sp.simplify(ex.coeff(A[j]))
    det = sp.factor(sp.simplify(M.det()))
    sols = sp.solve(det, w)
    sq = []
    for s_ in sols:
        v = sp.factor(sp.simplify(s_**2))
        if not any(sp.simplify(v - u) == 0 for u in sq):
            sq.append(v)
    return det, sq




def newtonian_L2_with_dust():
    """Newtonian-gauge L2 (B = E = 0) plus the dust gradient term -K_2 c_s2 (pi_x)^2 (coefficient checked in main)."""
    L2_, _, _ = run()
    cs2_ = sp.Symbol('c_s2', positive=True)
    return L2_.subs({B: 0, E: 0}).doit() - K2 * cs2_ * sp.Derivative(pi, x)**2


def main():
    out = {}
    L2, Qs, theta = run()
    th1 = sp.expand(theta).coeff(e, 1)
    out['Q_first_order'] = str(sp.expand(Qs).coeff(e, 1).subs(d, 0))
    out['delta_theta_first_order'] = str(th1.subs(d, 0))
    # Newtonian gauge
    LN = L2.subs({B: 0, E: 0}).doit()
    detN, solN = omega2(LN, [Phi, Psi, pi])
    out['newtonian_det'] = str(detN)
    out['newtonian_omega2'] = [str(s) for s in solN]
    # unitary gauge
    LU = L2.subs({pi: 0, E: 0}).doit()
    detU, solU = omega2(LU, [Phi, B, Psi])
    out['unitary_omega2'] = [str(s) for s in solU]
    corr = be * k**2 * ((2 - al) * k**2 - K2) / ((4 + 3 * be) * (al * k**2 + K2))
    neon = be * k**2 * ((2 - al) * k**2 - K2) / ((4 - 3 * be) * (al * k**2 + K2))
    nz = [s for s in solN if s != 0]
    nzU = [s for s in solU if s != 0]
    out['KA_B3_gauges_agree'] = bool(len(nz) == len(nzU) and all(sp.simplify(a - b) == 0 for a, b in zip(nz, nzU)))
    out['corrected_matches_newtonian'] = bool(any(sp.simplify(s - corr) == 0 for s in nz))
    out['neon_matches_newtonian'] = bool(any(sp.simplify(s - neon) == 0 for s in nz))
    bps = (be / 2) / (3 * be / 2 + 2) * (2 / al - 1) * k**2
    out['KA_B1_K2_0_equals_BPS_5_7'] = bool(any(sp.simplify(s.subs(K2, 0) - bps) == 0 for s in nz))
    # TW1 decoupling Phi = Psi = 0
    LD = L2.subs({B: 0, E: 0, Phi: 0, Psi: 0}).doit()
    _, solD = omega2(LD, [pi])
    out['TW1_decoupling_omega2'] = [str(s) for s in solD]
    # TW2 delta theta without -3 Psidot
    L2b, _, _ = run(theta_metric_term=False)
    _, solT2 = omega2(L2b.subs({B: 0, E: 0}).doit(), [Phi, Psi, pi])
    out['TW2_omega2'] = [str(s) for s in solT2]
    out['TW2_equals_neon'] = bool(any(sp.simplify(s - neon) == 0 for s in solT2))
    # TW3 K_2 flipped
    out['TW3_omega2'] = [str(sp.factor(s.subs(K2, -K2))) for s in nz]
    # dust gradient term: L2 with Qbar = 1 + delta, linear in delta, gradient piece of pi
    L2d, _, _ = run(dust=True)
    lin = sp.expand(L2d).coeff(d, 1)
    grad = sp.expand(lin).coeff(sp.Derivative(pi, x)**2)
    out['dust_term_coeff_of_pi_x^2_per_delta'] = str(sp.simplify(grad))
    # full Newtonian gauge with the dust gradient term -K2 cs2 (pi_x)^2 (cs2 = delta at leading order)
    cs2 = sp.Symbol('c_s2', positive=True)
    LNd = LN + grad.subs(d, 1) * cs2 * sp.Derivative(pi, x)**2  # grad already per unit delta
    _, solNd = omega2(LNd, [Phi, Psi, pi])
    out['newtonian_omega2_with_dust_gradient'] = [str(s) for s in solNd]
    # KA-B2 GR + dust: alpha = 0, beta = 0, small cs2
    gr = [s for s in solNd if s != 0]
    ka2 = [sp.series(s.subs({al: 0, be: 0}), cs2, 0, 2).removeO() for s in gr]
    out['KA_B2_GRdust_leading_cs2'] = [str(sp.factor(sp.expand(s))) for s in ka2]
    # beta = 0, alpha = 2 (v3s structure)
    v3 = [sp.factor(sp.simplify(s.subs({al: 2, be: 0}))) for s in gr]
    out['Q4_beta0_alpha2_omega2'] = [str(s) for s in v3]
    # FRW background dust normalisation: L = N a^3 K(Q), Q = Tdot/N; rho_bracket = -(d/dN)(N K)|_{N=1} = Q K' - K
    N, Qb, Tdot = sp.symbols('N Qbar Tdot', positive=True)
    Kf = K2 * (Tdot / N - 1)**2
    rho = sp.simplify(-sp.diff(N * Kf, N).subs(N, 1).subs(Tdot, Qb))
    out['dust_rho_bracket_QKp_minus_K'] = str(sp.factor(rho))
    Kq = K2 * (Qb - 1)**2
    out['dust_cs2_Kp_over_QKpp'] = str(sp.simplify(sp.diff(Kq, Qb) / (Qb * sp.diff(Kq, Qb, 2))))
    print(json.dumps(out, indent=1))
    json.dump(out, open('tcn1_partB.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
