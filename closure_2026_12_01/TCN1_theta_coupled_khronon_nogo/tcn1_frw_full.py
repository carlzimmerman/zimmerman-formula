"""TCN1 Q3c (full FRW, Newtonian gauge): quadratic action of R + alpha a^2 - (beta/2) theta^2 + K(Q) - 2 Lambda on a
flat FRW background a(t), khronon tau = T(t) + e pi, K = K2 (Q - 1)^2. Euler-Lagrange equations for a cos(kx) mode.
Writes the symbolic EL system to tcn1_frw_full_sym.json (srepr) for the integrator tcn1_frw_full_run.py.
"""
import json
import sympy as sp

t, x = sp.symbols('t x', real=True)
e = sp.Symbol('epsilon')
al, be, K2, k, Lam = sp.symbols('alpha beta K_2 k Lambda', positive=True)
A = sp.Function('a')(t)
T = sp.Function('T')(t)
Phi, Psi, pi = [sp.Function(n)(t, x) for n in ('Phi', 'Psi', 'pi')]
X = [t, x, sp.Symbol('y'), sp.Symbol('z')]


def tr(ex, n=2):
    ex = sp.expand(ex)
    return sum(ex.coeff(e, i) * e**i for i in range(n + 1))


g = sp.diag(-(1 + 2 * e * Phi), A**2 * (1 - 2 * e * Psi), A**2 * (1 - 2 * e * Psi), A**2 * (1 - 2 * e * Psi))
gi = sp.diag(*[tr(sp.series(1 / g[i, i], e, 0, 3).removeO()) for i in range(4)])
sqrtg = tr(sp.series(sp.sqrt(-g.det()), e, 0, 3).removeO())
isqrtg = tr(sp.series(1 / sp.sqrt(-g.det()), e, 0, 3).removeO())
Gam = [[[tr(sum(gi[a, l] * (sp.diff(g[l, m], X[n]) + sp.diff(g[l, n], X[m]) - sp.diff(g[m, n], X[l]))
                for l in range(4)) / 2) for n in range(4)] for m in range(4)] for a in range(4)]
LL = 0
for i in range(4):
    s_ = 0
    for m in range(4):
        for l in range(4):
            s_ += Gam[m][i][l] * Gam[l][i][m] - Gam[l][i][i] * Gam[m][l][m]
    LL += gi[i, i] * s_
LGR = tr(sqrtg * tr(LL))
tau = T + e * pi
dtau = [sp.diff(tau, X[m]) for m in range(4)]
Q2 = tr(-sum(gi[m, m] * dtau[m]**2 for m in range(4)))
Qs = tr(sp.series(sp.sqrt(Q2), e, 0, 3).removeO())
Qinv = tr(sp.series(1 / sp.sqrt(Q2), e, 0, 3).removeO())
ul = [tr(-dtau[m] * Qinv) for m in range(4)]
uu = [tr(gi[m, m] * ul[m]) for m in range(4)]
Du = [[tr(sp.diff(ul[n], X[m]) - sum(Gam[l][m][n] * ul[l] for l in range(4))) for n in range(4)] for m in range(4)]
acc = [tr(sum(uu[m] * Du[m][n] for m in range(4))) for n in range(4)]
a2 = tr(sum(gi[m, m] * acc[m]**2 for m in range(4)))
theta = tr(sum(sp.diff(sqrtg * uu[m], X[m]) for m in range(4)) * isqrtg)
L = LGR + tr(sqrtg * (al * a2 - be / 2 * tr(theta**2) + K2 * (Qs - 1)**2 - 2 * Lam))
L0 = sp.simplify(sp.expand(L).coeff(e, 0))
L1 = sp.expand(L).coeff(e, 1)
L2 = sp.expand(L).coeff(e, 2)
p, s, q = [sp.Function(n)(t) for n in ('p', 's', 'q')]
c = sp.cos(k * x)
L2m = sp.expand(L2.subs({Phi: p * c, Psi: s * c, pi: q * c}).doit())
L2m = sp.expand(sp.integrate(L2m, (x, 0, 2 * sp.pi / k)) * k / sp.pi)
EL = [sp.expand(ee.lhs) for ee in sp.euler_equations(L2m, [p, s, q], t)]
# background: minisuperspace from L0 with lapse N
N = sp.Function('N')(t)
info = {'L0': str(L0)}
for i, ee in enumerate(EL):
    print('EL', i, 'has p2dot', ee.has(sp.Derivative(p, (t, 2))), 'pdot', ee.has(sp.Derivative(p, t)),
          'q2dot', ee.has(sp.Derivative(q, (t, 2))), 's2dot', ee.has(sp.Derivative(s, (t, 2))))
print('L0 =', L0)

# ---- background substitution: a' = a H, a'' = a (Hd + H^2), T' = 1 + dl, T'' = dl' = -3 H dl, T''' = -3 Hd dl + 9 H^2 dl
H, Hd, dl, aa = sp.symbols('H Hdot delta a_s', real=True)
bg = {}


def bgsub(ex):
    ex = ex.subs({sp.Derivative(T, (t, 3)): -3 * Hd * dl + 9 * H**2 * dl,
                  sp.Derivative(T, (t, 2)): -3 * H * dl,
                  sp.Derivative(A, (t, 3)): sp.Symbol('Hdd') * aa + 3 * aa * H * Hd + aa * H**3,
                  sp.Derivative(A, (t, 2)): aa * (Hd + H**2)})
    ex = ex.subs({sp.Derivative(T, t): 1 + dl, sp.Derivative(A, t): aa * H}).subs(A, aa)
    return sp.expand(ex)


# check: the e^1 part is a total derivative on shell -> its EL equations vanish on the background
L1m = sp.expand(sp.integrate(sp.expand(L1.subs({Phi: p, Psi: s, pi: q}).doit()), (x, 0, 1)))
EL1 = [bgsub(sp.expand(ee.lhs)) for ee in sp.euler_equations(L1m, [p, s, q], t)]
fried = sp.Eq((6 + 9 * be / 2) * H**2, K2 * ((1 + dl)**2 - 1) + 2 * Lam)
Lam_sol = sp.solve(fried, Lam)[0]
Hd_sol = -3 * K2 * (1 + dl) * dl / (6 + 9 * be / 2)
tad = [sp.simplify(ee.subs(Lam, Lam_sol).subs(Hd, Hd_sol)) for ee in EL1]
print('tadpoles on shell (must be 0):', tad)

# ---- numeric quadratic form (Phi, Psi, Psidot, pi, pidot) on shell, for the integrator
import json
import numpy as np
from scipy.integrate import solve_ivp
P0, S0, S1, Q0, Q1 = sp.symbols('P0 S0 S1 Q0 Q1')
Lb = bgsub(L2m)
Lb = sp.expand(Lb.subs([(sp.Derivative(p, t), sp.Symbol('P1')), (sp.Derivative(s, t), S1), (sp.Derivative(q, t), Q1),
                        (p, P0), (s, S0), (q, Q0)]).subs(Lam, Lam_sol).subs(sp.Abs(aa), aa))
Lb = sp.expand(Lb.replace(sp.Abs, lambda z_: z_))  # a > 0, Qbar = 1 + delta > 0
assert not Lb.has(sp.Symbol('P1')) and not Lb.has(Hd) and not Lb.has(sp.Abs)
V = [P0, S0, S1, Q0, Q1]
Mf = [[None] * 5 for _ in range(5)]
for i in range(5):
    for j in range(5):
        cij = Lb.coeff(V[i], 2) if i == j else Lb.coeff(V[i]).coeff(V[j]) / 2
        cij = cij.subs({v: 0 for v in V})
        Mf[i][j] = sp.lambdify((aa, H, dl, al, be, K2, k), cij, 'numpy')
out = {'tadpoles_on_shell': [str(x_) for x_ in tad]}

# ---- analytic reduction (chain-rule time derivatives; no finite differences)
Ms = sp.Matrix(5, 5, lambda i, j: (Lb.coeff(V[i], 2) if i == j else Lb.coeff(V[i]).coeff(V[j]) / 2).subs({v: 0 for v in V}))
Hd_on = -3 * K2 * (1 + dl) * dl / (6 + 9 * be / 2)


def ddt(ex):
    return sp.diff(ex, aa) * aa * H + sp.diff(ex, H) * Hd_on + sp.diff(ex, dl) * (-3 * H * dl)


M4s = Ms[1:, 1:] - Ms[1:, 0] * Ms[0, 1:] / Ms[0, 0]
r_s = M4s[1, 3] / M4s[1, 1]
rd_s = ddt(r_s)
J = sp.Matrix([[1, 0, -r_s, 0], [0, 1, -rd_s, -r_s], [0, 0, 1, 0], [0, 0, 0, 1]])
Mp = J.T * M4s * J
c1s, c2s = 2 * Mp[0, 3], 2 * Mp[2, 3]
m = Mp[:3, :3]
m = m + sp.Matrix([[0, 0, -ddt(c1s) / 2], [0, 0, -c1s / 2], [-ddt(c1s) / 2, -c1s / 2, -ddt(c2s) / 2]])
m2 = m[:2, :2] - m[:2, 2] * m[2, :2] / m[2, 2]
A_s, B_s, C_s = m2[1, 1], 2 * m2[0, 1], m2[0, 0]
fr_s = -ddt(A_s) / A_s
w2_s = (2 * C_s - ddt(B_s)) / (2 * A_s)
degen_s = Mp[3, 3] / (M4s[1, 1] * r_s**2)
num = sp.lambdify((aa, H, dl, al, be, K2, k), [fr_s, w2_s, A_s, degen_s], 'numpy', cse=True)


class Model:
    def __init__(s_, alpha, beta, K, d0, OL=0.685):
        s_.al, s_.be, s_.K, s_.d0 = alpha, beta, K, d0
        s_.L2 = 1.5 * (4 + 3 * beta) * OL  # 2 Lambda, H0 = 1

    def bg(s_, lna):
        a_ = np.exp(lna)
        d_ = s_.d0 / a_**3
        H_ = np.sqrt((s_.K * d_ * (2 + d_) + s_.L2) / (1.5 * (4 + 3 * s_.be)))
        return a_, H_, d_

    def ode_coeffs(s_, lna, kk):
        a_, H_, d_ = s_.bg(lna)
        fr, w2n, A_, dg = num(a_, H_, d_, s_.al, s_.be, s_.K, kk)
        return float(fr), float(w2n), H_, float(A_), (abs(float(dg)), 0.0)


def rk4(f, l0, l1, Y0, dmax=2e-3, rate=None, stop=None):
    """fixed-ceiling RK4 in ln a; step <= dmax and <= 0.05/rate(Y) (rate in units of H per ln a)."""
    l, Y = l0, np.array(Y0, float)
    while l < l1 - 1e-14:
        d = min(dmax, l1 - l)
        if rate is not None:
            d = min(d, 0.05 / max(rate(l, Y), 1e-30))
        k1 = f(l, Y); k2 = f(l + d / 2, Y + d / 2 * k1); k3 = f(l + d / 2, Y + d / 2 * k2); k4 = f(l + d, Y + d * k3)
        Y = Y + d / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        l += d
        if stop is not None and stop(Y):
            break
    return l, Y


def run(model, kk, z_start=1100.0, cap=200.0):
    """Riccati y = zetadot/zeta, N = ln zeta; for growing (tachyonic) modes."""
    l0 = -np.log(1 + z_start)
    info = {'worst': [0.0, 0.0], 'A': set()}

    def f(lna, Y):
        fr, w2n, H_, A_, dg = model.ode_coeffs(lna, kk)
        info['A'].add(float(np.sign(A_)))
        info['worst'] = [max(info['worst'][0], dg[0]), max(info['worst'][1], dg[1])]
        y = Y[0]
        return np.array([(w2n + fr * y - y * y) / H_, y / H_])

    def rate(lna, Y):
        _, H_, _ = model.bg(lna)
        fr, w2n, H_, A_, dg = model.ode_coeffs(lna, kk)
        return (abs(Y[0]) + np.sqrt(abs(w2n)) + abs(fr)) / H_

    l, Y = rk4(f, l0, 0.0, [0.0, 0.0], rate=rate, stop=lambda Y: Y[1] > cap)
    return {'N': float(Y[1]), 'z_reached': float(np.exp(-l) - 1), 'A_signs': sorted(info['A']),
            'degeneracy_residual_max': info['worst']}


def run_linear(model, kk, z_start=1100.0):
    """direct (zeta, zetadot); for stable or slowly growing modes. Returns zeta at listed z (zeta(1100) = 1)."""
    l0 = -np.log(1 + z_start)

    def f(lna, Y):
        fr, w2n, H_, A_, dg = model.ode_coeffs(lna, kk)
        return np.array([Y[1] / H_, (w2n * Y[0] + fr * Y[1]) / H_])

    def rate(lna, Y):
        fr, w2n, H_, A_, dg = model.ode_coeffs(lna, kk)
        return (np.sqrt(abs(w2n)) + abs(fr)) / H_

    outz = {}
    l, Y = l0, np.array([1.0, 0.0])
    for zz in (100, 10, 3):  # beta = 0: A crosses zero between z ~ 1.7 and 0 (singular point of this reduction)
        l, Y = rk4(f, l, -np.log(1 + zz), Y, rate=rate)
        outz[f'zeta(z={zz})'] = float(Y[0])
    return outz


if __name__ == '__main__':
    c_ = 299792458.0
    H0s = 67.4e3 / 3.0856776e22
    r2 = {f: (a0 / (c_ * H0s))**2 for f, a0 in (('canonical', 9.3603e-11), ('alt', 1.1312e-10))}
    ai = 1 / 1101.0
    d0 = 1e-5 * ai**3  # c_dust^2 = delta/(1+delta) ~ 1e-5 at z = 1100 (PROVISIONAL)
    kunit = 2997.92458
    res = {'note': 'full FRW Newtonian gauge, dust = all matter (Omega_m 0.315), Lambda (0.685), no radiation; '
                   'zeta = Psi + r(t) pi is the kinetic direction after Phi is eliminated (pi is then algebraic)'}

    def Kof(b):
        return 1.5 * (4 + 3 * b) * 0.315 / (d0 * (2 + d0))

    for f in ('canonical', 'alt'):
        for lab, b in (('floor', r2[f] / 27), ('L3K1', 4 / 9 * r2[f])):
            m = Model(2.0, b, Kof(b), d0)
            for kh in (0.1, 1.0, 10.0):
                res[f'{f}|{lab}|alpha2|k={kh}'] = run(m, kh * kunit)
                print(f, lab, kh, res[f'{f}|{lab}|alpha2|k={kh}'], flush=True)
    for lab, alpha in (('beta0_alpha2_v3s', 2.0), ('GRdust_alpha0_beta0', 0.0)):
        m = Model(alpha, 0.0, Kof(0.0), d0)
        for kh in (0.1, 1.0, 10.0):
            res[f'{lab}|k={kh}'] = run_linear(m, kh * kunit)
            print(lab, kh, res[f'{lab}|k={kh}'], flush=True)
    out['runs'] = res
    json.dump(out, open('tcn1_frw_full.json', 'w'), indent=1)
