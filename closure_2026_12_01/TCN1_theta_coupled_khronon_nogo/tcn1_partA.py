"""TCN1 Q1: Part A beta floor. Symbolic steps (sympy) and C[mu] numerics."""
import json
import numpy as np
import sympy as sp
from scipy.integrate import quad

s, th, a, be, x, eps = sp.symbols('s theta a beta x epsilon', positive=True)
f = sp.Function('f')
out = {}
# Pi_theta of L_f = -(beta/2) theta^2 f(a/theta)
Lf = -be / 2 * th**2 * f(a / th)
Pi = sp.simplify(sp.diff(Lf, th).subs(a, s * th).doit())
g = f(s) - s * sp.diff(f(s), s) / 2
out['Pi_theta_minus_(-beta theta g)'] = str(sp.simplify(Pi + be * th * g))
# flux of L_f in a (the static weak field: L = 2 a^2 (cancels GR's Newtonian term at alpha_a=2) + L_f); the
# Newtonian flux of GR alone in these units is 4 a (L_GR,static = -2|grad Phi|^2 ... coefficient check below)
dLda = sp.simplify(sp.diff(Lf, a).subs(a, s * th).doit())
# mu is the ratio of the f-flux to the GR Newtonian flux 4 a = 4 s theta (Newtonian-gauge static L2: 2k^2Psi^2 - 4k^2 Phi Psi
# with Psi = Phi gives -2 k^2 Phi^2 -> flux magnitude 4 a); sign: the f-flux must have the GR sign
mu = sp.simplify(-dLda / (4 * s * th))
out['mu_from_flux'] = str(mu)
out['mu_minus_(beta/8) fprime/s'] = str(sp.simplify(mu - be / 8 * sp.diff(f(s), s) / s))
out['mu0_from_fpp0'] = 'mu(0) = lim beta f\'(s)/(8 s) = beta f\'\'(0)/8, so mu(0) = 0 <=> f\'\'(0) = 0'
# single-valuedness: 1/g = 1 + (4 eps^2/beta) I(x), s = eps x g, eps = a0/(3 c H)
I = sp.Function('I')
gx = 1 / (1 + 4 * eps**2 / be * I(x))
sx = eps * x * gx
dsdx = sp.simplify(sp.diff(sx, x).subs(sp.Derivative(I(x), x), x**2 * sp.Symbol('mup')))
out['ds_dx'] = str(sp.factor(dsdx))
# check of 1/g ODE: dg/dx = -(4 s^2/beta) mu'(x) with s = eps x g  <=> d(1/g)/dx = (4 eps^2/beta) x^2 mu'
G = sp.Function('G')(x)
mup = sp.Function('mup')(x)
lhs = sp.diff(1 / G, x).subs(sp.Derivative(G, x), -(4 * (eps * x * G)**2 / be) * mup)
out['dinvg_check'] = str(sp.simplify(lhs - 4 * eps**2 / be * x**2 * mup))
# mu_ext
X = sp.symbols('X', positive=True)
h_low = sp.simplify(X**3 * 1 - X**3 / 3)
I_hi = sp.Rational(1, 24) + sp.integrate(sp.Symbol('t')**2 / (4 * sp.Symbol('t')**2), (sp.Symbol('t'), sp.Rational(1, 2), X))
h_hi = sp.simplify(X**3 / (4 * X**2) - I_hi)
out['mu_ext_h_low'] = str(h_low)
out['mu_ext_h_high'] = str(h_hi)
out['KA_A1_mu_ext_C'] = str(sp.Max(h_low.subs(X, sp.Rational(1, 2)), h_hi))


def w_l3(y):
    return (1 + np.sqrt(1 + 4 * y**3)) / 2


mus = {
    'standard x/sqrt(1+x^2)': (lambda y: y / np.sqrt(1 + y * y), lambda y: (1 + y * y)**-1.5),
    'simple x/(1+x)': (lambda y: y / (1 + y), lambda y: (1 + y)**-2),
}


def mu_l3(y):
    return y / w_l3(y)**(2 / 3)


def dmu_l3(y):
    hh = 1e-6 * max(y, 1e-3)
    return (mu_l3(y + hh) - mu_l3(y - hh)) / (2 * hh)


mus['L3 x/w^(2/3)'] = (mu_l3, dmu_l3)


def Cnum(m, dm):
    xs = np.concatenate([np.linspace(1e-4, 10, 4000), np.logspace(1, 4, 600)[1:]])
    hs, Iacc, prev = [], 0.0, 0.0
    for xv in xs:
        Iacc += quad(lambda t: t * t * dm(t), prev, xv, limit=200)[0]
        prev = xv
        hs.append(xv**3 * dm(xv) - Iacc)
    hs = np.array(hs)
    i = int(np.argmax(hs))
    # concavity: second difference of mu on the grid
    mm = np.array([m(v) for v in xs[:4000]])
    conc = bool(np.all(np.diff(mm, 2) <= 1e-12))
    return float(hs[i]), float(xs[i]), float(hs[-1]), conc


Cs = {}
for n, (m, dm) in mus.items():
    C, xm, hend, conc = Cnum(m, dm)
    Cs[n] = C
    out['C[' + n + ']'] = {'C': C, 'x_at_sup': xm, 'h(1e4)': hend, 'concave_on_grid': conc}
c = 299792458.0
H0 = 67.4e3 / 3.0856776e22
for foot, a0 in (('canonical', 9.3603e-11), ('alt', 1.1312e-10)):
    r2 = (a0 / (c * H0))**2
    out['footing_' + foot] = {
        '(a0/cH0)^2': r2,
        'beta_floor (C=1/12)': 4 / 9 * r2 / 12,
        'beta_floor = r2/27': r2 / 27,
        'beta_L3 (C=1)': 4 / 9 * r2,
        'beta_L3 via numeric C': 4 / 9 * r2 * Cs['L3 x/w^(2/3)'],
        'beta_standard': 4 / 9 * r2 * Cs['standard x/sqrt(1+x^2)'],
        'beta_simple': 4 / 9 * r2 * Cs['simple x/(1+x)'],
    }
print(json.dumps(out, indent=1))
json.dump(out, open('tcn1_partA.json', 'w'), indent=1)
