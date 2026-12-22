"""Law solver. Spherical solution plus linear l=2 perturbation (angular form sin^2 theta cos 2phi, line of sight = polar axis).
Lengths in the round half-light radius Rc, masses in M; one parameter eta = G M/(Rc^2 a0). Density per unit projected ellipticity."""
import numpy as np
from scipy.linalg import solve_banded
from scipy.special import gammaincinv, gamma
from scipy.interpolate import PchipInterpolator
N = 1600; s = np.linspace(np.log(1e-4), np.log(1e6), N); x = np.exp(s); ds = s[1]-s[0]
U = np.linspace(0, 1, 400)[:, None]
cum = lambda f: np.concatenate([[0], np.cumsum((f[1:]+f[:-1])/2)*ds])
d = lambda f: np.gradient(f, ds, edge_order=2)
def grid(n): global N, s, x, ds; N = n; s = np.linspace(np.log(1e-4), np.log(1e6), N); x = np.exp(s); ds = s[1]-s[0]
def abel(mdS):                                        # rho from -dSigma/dR
    u = U*12.; return np.trapz(mdS(x*np.cosh(u)), u[:, 0], axis=0)/np.pi
def sersic(n):
    b = gammaincinv(2*n, .5); S0 = 1/(2*np.pi*n*gamma(2*n)*b**(-2*n))
    return lambda R: S0*np.exp(-b*R**(1/n))*b/n*R**(1/n-1)
def light(kind, out=1.0, gas=0., gl=2.):
    """rho0, rho2 (per eps) for total mass 1 (stars) + gas"""
    if callable(kind): r0 = abel(kind)
    else: r0 = abel(sersic(kind))
    r0 = r0/(4*np.pi*cum(r0*x**3)[-1])
    if gas > 0:
        g = abel(lambda R: sersic(1)(R/gl)/gl**3); g = g/(4*np.pi*cum(g*x**3)[-1]); r0 = r0+gas*g
    r2 = -d(r0)
    r2 = r2*np.where(x > 2, out, 1.)
    return r0, r2
nu = lambda y: .5+np.sqrt(.25+1/y)
def dlnu(y): q = np.sqrt(.25+1/y); return -1/(2*y*q)/(.5+q)
def solve(r0, r2, eta, law, ext=0., mut=None):
    """total (visible + extra) density per unit: round and l=2 parts"""
    m = 4*np.pi*cum(r0*x**3)+4*np.pi*r0[0]*x[0]**3/3; gN = m/x**2; y = eta*gN
    if ext: ye = ext**2/(1+ext); yt = np.sqrt(y*y+ye*ye); w = y*y/yt**2
    else: yt = y; w = 1.
    n4 = nu(yt); n = dlnu(yt)*w
    if mut == 'slope': n = 0*n
    if law == 'Q' or ext == 0: g = n4*gN
    rt0 = r0+d((n4-1)*m)/(4*np.pi*x**3)
    if law == 'A' and ext:                            # mu(sqrt(X^2+e^2)) X = y
        X = n4*y
        for _ in range(200): X = .5*X+.5*y/(lambda q: q/(1+q))(np.sqrt(X*X+ext**2))
        rt0 = d(X/eta*x**2)/(4*np.pi*x**3)
    if law == 'Q':
        a = cum(r2*x**5); b = cum(r2); b = b[-1]-b
        sg = -1 if mut == 'sign' else 1
        ph = -4*np.pi/5*(a/x**3+x**2*b); dp = -4*np.pi/5*(-3*a/x**4+2*x*b)
        extra = (d(x**2*(n4*(1+n)-1)*dp)/x-sg*6*(n4-1)*ph)/x**2
        return rt0, r2+extra/(4*np.pi)
    X = n4*y if not ext else X
    q = np.sqrt(X*X+ext**2) if ext else X
    mu = q/(1+q); sl = (1/(1+q))*(X*X/q**2 if ext else 1.)
    if mut == 'slope': sl = 0*sl
    P = x*mu*(1+sl); h = .5*(P[1:]+P[:-1])/ds**2; ab = np.zeros((3, N)); rhs = 4*np.pi*r2*x**3
    ab[1, 1:-1] = -(h[1:]+h[:-1])-6*x[1:-1]*mu[1:-1]; ab[0, 2:] = h[1:]; ab[2, :-2] = h[:-1]
    ab[1, 0] = -1/ds-1; ab[0, 1] = 1/ds-1; rhs[0] = 0          # psi ~ x^2 inside
    k = -3. if ext else -np.sqrt(3.); ab[1, -1] = 1/ds-k/2; ab[2, -2] = -1/ds-k/2; rhs[-1] = 0
    ps = solve_banded((1, 1), ab, rhs)
    # Laplacian on the same three-point grid
    hx = .5*(x[1:]+x[:-1])/ds**2; L = np.zeros(N)
    L[1:-1] = hx[1:]*(ps[2:]-ps[1:-1])-hx[:-1]*(ps[1:-1]-ps[:-2])-6*x[1:-1]*ps[1:-1]
    return rt0, L/x**3/(4*np.pi)
def project(r0, r2, R):
    """Sigma0, DeltaSigma, A = 6 I3 - S2 at radii R"""
    u = U*14.; ch = np.cosh(u)
    i0 = PchipInterpolator(s, r0*x**2); i2 = PchipInterpolator(s, r2*x**2)
    g = np.linspace(np.log(3e-3), np.log(max(R)*1.01), 420); rr = np.exp(g)
    a = np.minimum(g+np.log(ch), s[-1])
    S0 = 2*np.trapz(i0(a)/ch, u[:, 0], axis=0)/rr; S2 = 2*np.trapz(i2(a)/ch**3, u[:, 0], axis=0)/rr
    dg = g[1]-g[0]; c = lambda f: np.concatenate([[0], np.cumsum((f[1:]+f[:-1])/2)*dg])
    Sb = 2*(c(S0*rr**2)+S0[0]*rr[0]**2/2)/rr**2; I3 = (c(S2*rr**4)+S2[0]*rr[0]**4/4)/rr**4
    f = lambda v: np.interp(np.log(R), g, v*rr**2)/R**2
    return f(S0), f(Sb-S0), 6*f(I3)-f(S2), f(S2)
