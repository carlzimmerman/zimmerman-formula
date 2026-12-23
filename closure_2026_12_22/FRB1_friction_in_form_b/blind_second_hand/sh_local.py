"""Second hand, FRB1: plane waves round one point of the galaxy. Known answers S1 (kernel) and S4 by sympy."""
import numpy as np
import sympy as sp
from scipy.special import erf
from sh_galaxy import Galaxy, G, GYR

print('SYMBOLIC')
x, a0, w, rho, k, dc, lam = sp.symbols('x a0 omega rho k delta_c lam', positive=True)
Kr, Kt = sp.diff(x / (1 + x), x), 1 / (1 + x)          # d/dg of g/(1+g/a0) and g/(1+g/a0)/g
gN = a0 * x ** 2 / (1 + x)
print(' K_r = 1/(1+x)^2:', sp.simplify(Kr - 1 / (1 + x) ** 2) == 0, '  K_t = 1/(1+x)')


def answer(K, om2):
    """solve the three linear equations for one plane wave with cluster source dc (4 pi G rho_c)."""
    q, xi, ph = sp.symbols('q xi ph')
    R4 = sp.Symbol('Q0', positive=True)                # 4 pi G rho_e
    s = sp.solve([q + k ** 2 * K * xi, -k ** 2 * ph - q - dc, -om2 * q + R4 * k ** 2 * (ph - xi)], [q, xi, ph], dict=True)[0]
    return sp.simplify(s[q]), R4


qa, R4 = answer(Kt, w ** 2)
M = 1 / Kt
print(' q = dc/(M-1) / (1 - w^2/w0^2), w0^2 = 4 pi G rho_e (M-1):',
      sp.simplify(qa - dc / (M - 1) / (1 - w ** 2 / (R4 * (M - 1)))) == 0)
q0r, _ = answer(Kr, 0)
q0t, _ = answer(Kt, 0)
print(' S1 along the pull: (dc+q)/dc = dg/dgN :', sp.simplify((dc + q0r) / dc - 1 / (sp.diff(gN, x) / a0)) == 0)
print(' S1 across the pull: (dc+q)/dc = g/gN  :', sp.simplify((dc + q0t) / dc - a0 * x / gN) == 0)
# S3: the stiff clock, mu_K -> infinity, holds Xi at zero: the charge must then be free cold matter under Newton.
# (The plan wrote "K = 0" for the clock switched off. That is wrong: K = 0 leaves no charge at all. See BLIND_RESULT.)
mu = sp.Symbol('mu_K', positive=True)
qmu, _ = answer(Kt + mu ** 2 / k ** 2, w ** 2)
print(' S3 clock\'s push gone (mu_K -> infinity): q = -Q0 dc/(w^2 + Q0), growth at rate sqrt(4 pi G rho):',
      sp.simplify(sp.limit(qmu, mu, sp.oo) + R4 * dc / (w ** 2 + R4)) == 0)
# S4: force on the cluster from Im part; delta function on w = k V c -> closed form
kk, V, W0, km = sp.symbols('k V W0 k_max', positive=True)
c0 = W0 / (kk * V)
integrand = (1 / (2 * sp.pi) ** 2) * kk ** 2 * 2 * c0 * kk * sp.pi / (2 * W0 * kk * V) / kk ** 2
F = sp.integrate(sp.simplify(integrand), (kk, W0 / V, km))
print(' S4 drag / (4 pi G M^2 * 4 pi G rho) =', sp.simplify(F), ' -> 4 pi G^2 M^2 rho ln(k_max V/w0)/V^2:',
      sp.simplify(sp.expand_log(F * 4 * sp.pi * V ** 2 - sp.log(km * V / W0), force=True)) == 0)
print()


def Bfun(X):
    return erf(X) - 2 * X * np.exp(-X * X) / np.sqrt(np.pi)


def instep(gal, r, kmin, kmax, nth=1200, nph=360):
    """charge's in-step pull potential at the cluster over its static value; V along y, pull along x."""
    x = gal.x(r)
    Q = gal.q_e(r)
    V = gal.V(r)
    cy = (np.arange(nth) + 0.5) / nth                  # cos angle to V, uniform measure
    ph = (np.arange(nph) + 0.5) * np.pi / nph
    C, P = np.meshgrid(cy, ph, indexing='ij')
    cx2 = (1 - C * C) * np.cos(P) ** 2
    Mm = 1 / ((1 - cx2) / (1 + x) + cx2 / (1 + x) ** 2)
    w0 = np.sqrt(Q * (Mm - 1))
    kc = w0 / (V * C)
    L = lambda k: 0.5 * kc * np.log(np.abs((kc + k) / (kc - k)))
    return float(np.sum((L(kmax) - L(kmin)) / (Mm - 1)) / np.sum((kmax - kmin) / (Mm - 1)))


for foot in ('canonical', 'alt'):
    print('FOOTING', foot)
    print(' gal r/Re   r    V    x=g/a0  w0t/Om w0r/Om  wst/Om  T_t(Gyr) T_orb  one-wave(t) one-wave(r)  in-step(r..10pc) in-step(r..r/4)')
    for name in ('A', 'C', 'B'):
        g = Galaxy(name, foot)
        for f in (0.5, 1.0, 2.0):
            r = f * g.Re
            x_ = float(g.x(r)); V_ = float(g.V(r)); Om = V_ / r
            Q = float(g.q_e(r))
            wt, wr = np.sqrt(Q * x_), np.sqrt(Q * x_ * (2 + x_))
            wst = np.sqrt(4 * np.pi * G * float(g.rho_b(r)))
            one = lambda w: 1 / (1 - Om ** 2 / w ** 2)
            print(f'  {name}  {f:3.1f} {r:5.2f} {V_:5.1f} {x_:7.4f}  {wt/Om:5.3f}  {wr/Om:5.3f}   {wst/Om:5.3f}   {2*np.pi/wt*GYR:6.2f}  {2*np.pi/Om*GYR:5.2f}'
                  f'   {one(wt):7.3f}    {one(wr):7.3f}       {instep(g, r, 1/r, 100.0):7.4f}        {instep(g, r, 1/r, 4/r):7.4f}')
    print()
    print(' straight line at local density: drag of the charge at rest over drag of a cold halo with random speeds')
    print(' gal r/Re  rho_e   sigma  X=V/(1.414 s)  B(X)  Mc     lnL charge  lnL halo  ratio  t_fric charge  t_fric halo (Gyr)')
    for name in ('A', 'C', 'B'):
        g = Galaxy(name, foot)
        for f in (0.5, 1.0, 2.0):
            r = f * g.Re
            V_ = float(g.V(r)); s = float(g.sigma(r)); X = V_ / np.sqrt(2) / s
            Q = float(g.q_e(r)); x_ = float(g.x(r))
            wbar = np.sqrt(Q * x_ * np.sqrt(2 + x_))
            for Mc in (1e5, 1e6):
                bmin = max(G * Mc / V_ ** 2, 0.005)
                Lc = np.log(1 / bmin / max(1 / r, wbar / V_))
                Lh = np.log(r / bmin)
                base = G * Q * Mc / V_ ** 2            # acceleration per lnLambda
                print(f'  {name}  {f:3.1f} {Q/(4*np.pi*G):9.2e} {s:5.1f}   {X:5.2f}      {Bfun(X):5.3f}  {Mc:.0e}   {Lc:5.2f}      {Lh:5.2f}    {Lc/Lh/Bfun(X):5.2f}   {V_/(base*Lc)*GYR:8.2f}     {V_/(base*Lh*Bfun(X))*GYR:8.2f}')
    print()
