"""Blind step: static equations, linear kinetic form, FLRW eta equation (sympy); two-fluid growth. Own code, SI."""
import sympy as s, numpy as np
from scipy.integrate import solve_ivp, quad
k, W, lam, rb, rc, G4 = s.symbols('k W lambda rho_b rho_c G4', positive=True)
Phi, Psi, eta, phi = s.symbols('Phi Psi eta phi')
# Fourier mode, static, units 1/(8 pi G); G4 = 4 pi G so the source is 2*G4*rho
L = k**2*(Psi**2 - 2*Phi*Psi + 2*Phi*eta - eta**2 - 2*eta*phi + W*phi**2) - 2*G4*(rb*Phi + rc*(Phi - eta))
so = s.solve([s.diff(L, x) for x in (Phi, Psi, eta, phi)], [Phi, Psi, eta, phi], dict=True)[0]
print('phi', s.factor(so[phi])); print('eta', s.factor(so[eta]))
print('Phi', s.factor(so[Phi]), ' Psi-Phi', s.simplify(so[Psi] - so[Phi]))
print('cold feels Phi-eta', s.factor(so[Phi] - so[eta]))
z, zd, B2, a_ = s.symbols('zeta zetadot lapB a')
K = -6*zd**2 + 4*zd*B2 - lam*(3*zd - B2)**2
K = s.factor(K.subs(B2, s.solve(s.diff(K, B2), B2)[0])); print('kinetic (no matter)', K)
V = 2*k**2*z**2 + 4*a_*k**2*(z + eta) - 2*k**2*eta**2 - 4*k**2*eta*phi + 2*W*k**2*phi**2
e = s.solve(s.diff(V, a_), eta)[0]; V = V.subs(eta, e)
V = s.factor(V.subs(phi, s.solve(s.diff(V, phi), phi)[0]))
print('potential', V, ' omega2', s.factor(-V/z**2/(K/zd**2)))
N, x, R0 = s.symbols('N etabar R0', positive=True)
print('FLRW: d/d(etabar) of -R0 N exp(-etabar) =', s.diff(-R0*N*s.exp(-x), x), '; zero only if R0 = 0')
# growth
Mpc = 3.0857e22; H0 = 67.4e3/Mpc; Om = .315; fb = .156; fc = 1 - fb
E = lambda a: np.sqrt(Om*a**-3 + 1 - Om)
D0 = lambda a: E(a)*quad(lambda x: (x*E(x))**-3, 0, a)[0]
kk = np.logspace(-4, 2, 3000); q = kk/(Om*.674**2)
T = np.log(1 + 2.34*q)/(2.34*q)*(1 + 3.89*q + (16.1*q)**2 + (5.46*q)**3 + (6.71*q)**4)**-.25
P = kk**.965*T**2
tz = lambda f, x: np.sum(.5*(f[1:] + f[:-1])*np.diff(x))
w = lambda x: 3*(np.sin(x) - x*np.cos(x))/x**3
P = P*.81**2/(tz(P*kk**2*w(kk*8/.674)**2, kk)/2/np.pi**2)
g0 = 1.5*Om*H0**2*np.sqrt(tz(P, kk)/2/np.pi**2)*Mpc
print('rms Newtonian web field today %.2e m/s2' % g0)
nu = lambda y: .5 + np.sqrt(.25 + 1/y)
def Wm(y):
    h = 1e-4*y
    return (2*(nu(y) - 1) + ((y + h)*nu(y + h) - (y - h)*nu(y - h))/2/h - 1)/3
def run(A0, R, k, outs, hp=None):
    def f(l, Y):
        a = np.exp(l); dc, vc, db, vb = Y; Oa = Om*a**-3/E(a)**2; fr = 2 - 1.5*Oa
        S = 1.5*Oa*(fc*dc + fb*db); X = 0
        if A0:
            y = fb*g0*D0(a)/D0(1)/a**2/A0
            X = 1.5*Oa*fb*Wm(y)*db*(hp(k*R/a) if hp else np.exp(-(k*R/a)**2))
        return [vc, S - fr*vc, vb, S + X - fr*vb]
    return solve_ivp(f, [np.log(1/1000), 0], [1e-3, 1e-3, 0, 0], t_eval=np.log(outs), rtol=1e-7, atol=1e-10, method='LSODA').y
O = [1/4, 1/3, 1]
m = lambda y: fc*y[0] + fb*y[2]
b = run(None, 0, 1, O)
for nm, A0 in (('canonical', 9.3603e-11), ('alt', 1.1312e-10)):
    print(nm, 'W today %.1f, f_b W %.2f' % (Wm(fb*g0/A0), fb*Wm(fb*g0/A0)))
    for R in (0, .1, .3, 1., 3.):
        for k_ in (.05, .2, 3.):
            o = run(A0, R, k_, O)
            print(f'  cut length {R:4} Mpc proper, k={k_}/Mpc: matter ratio z3 z2 z0', np.round(m(o)/m(b), 3), ' gas ratio', np.round(o[2]/b[2], 3))
print('Law kept only INSIDE a reach R (proper): two shapes')
SH = {'Yukawa x2/(1+x2)': lambda x: x*x/(1 + x*x), 'Gauss 1-exp(-x2/2)': lambda x: 1 - np.exp(-x*x/2)}
for nm, A0 in (('canonical', 9.3603e-11), ('alt', 1.1312e-10)):
    for sn, h in SH.items():
        for R in (.1, .3, 1., 3.):
            for k_ in (.05, .2, 1., 3.):
                o = run(A0, R, k_, O, h)
                print(f'  {nm} {sn} R={R} k={k_}: matter ratio z3 z2 z0', np.round(m(o)/m(b), 3), ' gas ratio', np.round(o[2]/b[2], 3))
