"""P04: the small calculations behind the rows. One thread, a few seconds, no input files."""
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, minimize_scalar
from scipy.special import iv

# T080: Landau-Levich film, H''' = (H-1)/H^3, coefficient of h = A * R * Ca^(2/3)
def ll(eps):
    def f(s, y): return [y[1], y[2], (y[0]-1)/y[0]**3]
    r = solve_ivp(f, [0, 200], [1+eps, eps, eps], rtol=1e-11, atol=1e-13,
                  events=[ev], method='DOP853')
    return r.y[2, -1]
def ev(s, y): return y[0]-1e6
ev.terminal = True
c = ll(1e-7)
print('T080 final curvature H\'\'(inf) = %.4f ; film constant 3^(2/3) H\'\' = %.4f' % (c, 3**(2/3)*c))

# T081: Rayleigh speed over shear speed
def ray(nu):
    eta = (1-2*nu)/(2*(1-nu))
    g = lambda z: z**3-8*z*z+(24-16*eta)*z-16*(1-eta)
    return brentq(g, 1e-9, 1-1e-12)**.5
for nu in (-1+1e-9, -.5, 0, .25, .5): print('T081 Poisson ratio %5.2f  Rayleigh/shear speed %.4f' % (nu, ray(nu)))

# T084: mode-I moving crack tip (Yoffe/Freund angular functions), plane strain
def tip(v, nu, th):
    """stresses times sqrt(2 pi r)/K; v in shear speeds, modulus mu = 1"""
    ad = np.sqrt(1-v*v*(1-2*nu)/(2*(1-nu))); as_ = np.sqrt(1-v*v)
    D = 4*ad*as_-(1+as_**2)**2
    z = lambda a: np.cos(th)+1j*a*np.sin(th)
    A = lambda a: z(a)**-.5
    d, s = A(ad), A(as_)
    q = 1+as_**2
    sxx = (q*(1+2*ad**2-as_**2)*d.real-4*ad*as_*s.real)/D
    syy = (-q*q*d.real+4*ad*as_*s.real)/D
    sxy = 2*ad*q*(-d.imag+s.imag)/D   # sign fixed by z^-1/2 = r^-1/2 exp(-i th/2); static check below
    hoop = sxx*np.sin(th)**2+syy*np.cos(th)**2-2*sxy*np.sin(th)*np.cos(th)
    U = (sxx**2+syy**2+2*sxy**2-nu*(sxx+syy)**2)/4
    return hoop, U
t = np.linspace(.01, 3.0, 5)
print('T084 static limit, worst difference from cos^3(th/2): %.1e' % abs(tip(.003, .25, t)[0]-np.cos(t/2)**3).max())
TH = np.linspace(0, 3.1, 6201)
for nu in (0., .25, .4):
    def off(v): return TH[np.argmax(tip(v, nu, TH)[0])]
    lo, hi = .3, ray(nu)-.002
    for _ in range(40):
        m = (lo+hi)/2
        lo, hi = (m, hi) if off(m) < .05 else (lo, m)
    h, U = tip(hi, nu, TH); i = np.argmax(h)
    aver = np.sum((U[1:]+U[:-1])/2)*(TH[1]-TH[0])/TH[-1]
    print('T084 nu %.2f  turning speed %.3f shear speeds, angle %.0f deg; hoop^2/(mu U) there %.3f, with U averaged round the tip %.3f'
          % (nu, hi, np.degrees(TH[i]), h[i]**2/U[i], h[i]**2/aver))

# T087: medium with stress x/(1+x), x = stretch - 1, stretched alike in 3 directions
ten = lambda l: (l-1)/l**3
m = minimize_scalar(lambda l: -ten(l), bounds=(1.01, 5), method='bounded')
en = 3*(m.x-1-np.log(m.x))/m.x**3
print('T087 peak at stretch %.4f, tension %.5f (4/27 = %.5f), energy density there %.5f, pressure/energy = %.3f' % (m.x, ten(m.x), 4/27, en, -ten(m.x)/en))

# T093: steady bundle, u = exp(H t), weight 3 u^-4 du, share left 1/u
I = lambda f: quad(lambda u: 3*u**-4*f(u), 1, np.inf)[0]
one = I(lambda u: (u-1)/u); vir = I(lambda u: (u-1)/u*u)/3; e = I(lambda u: .5*(u-1)**2/u)
lost = quad(lambda u: 3*u**-4*.5*(u-1)**2/u**2*u, 1, np.inf)[0]   # per unit H
print('T093 mean pull per fibre %.5f; tension, all directions %.5f; stored energy %.5f; energy of breaking per unit H %.5f; 3*tension-3*stored-lost = %.1e; waste as dust %.5f, sum of energies %.5f'
      % (one, vir, e, lost, 3*vir-3*e-lost, lost/3, e+lost/3))
print('T093 other reading, stretch itself as x: %.5f (3 ln2 - 3/2 = %.5f)' % (I(lambda u: u/(1+u)), 3*np.log(2)-1.5))

# T095: Rayleigh dispersion, w^2 = (gamma/rho R^3) k(1-k^2) I1/I0
g = lambda k: k*(1-k*k)*iv(1, k)/iv(0, k)
m = minimize_scalar(lambda k: -g(k), bounds=(.1, .99), method='bounded')
print('T095 fastest mode k R = %.4f, w^2 = %.5f, w = %.5f, 2/w^2 = %.3f' % (m.x, g(m.x), g(m.x)**.5, 2/g(m.x)))

# T078: tensile stress of threads of fixed tension, 15/4 G (<uu>-1/3): small-strain check and cap
x, w = np.polynomial.legendre.leggauss(40)
S = lambda e: 15/4*np.sum(w/2*((np.exp(2*e)*x*x-np.exp(-e)*(1-x*x)/2)/np.sqrt(np.exp(2*e)*x*x+np.exp(-e)*(1-x*x))))/np.sum(w/2*np.sqrt(np.exp(2*e)*x*x+np.exp(-e)*(1-x*x)))
print('T078 step stretch: stress/(3 strain) at 0.001 = %.4f ; stress/G at strain 1, 2, 4: %.3f %.3f %.3f (cap 3.75)' % (S(.001)/.003, S(1), S(2), S(4)))

# T082: linear mode with rate G(t) = a^-3 (conserved charge, inverse-square push, growing space), noise T=1
def X(C0, s=6., G0=.3):
    G = lambda t: G0*np.exp(-3*t)
    C = solve_ivp(lambda t, y: [-2*G(t)*y[0]+2*G(t)], [0, s], [C0], rtol=1e-10, atol=1e-13).y[0, -1]
    return 1/(2-C)      # X = R/(dC/ds) = G/( -G C + 2 G )
print('T082 late response/fluctuation ratio X for starting fluctuation 0, 0.5, 1, 1.5: ' + ' '.join('%.3f' % X(c) for c in (0, .5, 1, 1.5)))
