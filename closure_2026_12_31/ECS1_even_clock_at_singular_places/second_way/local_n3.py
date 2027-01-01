"""n=3: the region round p is self-similar (t-ts0 ~ r^3, R ~ r^3).  Phase plane (q=del/R, chi), sigma as in arc.c:
   dq/ds = th - q(1-v th),  dchi/ds = (F_R+3v^2)/(2v) - 2 th.
w param: R=w^2 c^(2/3) r^3, v=1/(beta w), q=(2/3)beta(1-w^3)/w^2, F_R=(3/beta^2) w/(w^3+2), beta=c^(1/3)/sqrt(F0), xi=-2beta^3."""
import numpy as np
from scipy.optimize import brentq
def fn(beta):
    v = lambda w: 1/(beta*w); q = lambda w: (2/3)*beta*(1-w**3)/w**2; FR = lambda w: (3/beta**2)*w/(w**3+2)
    return v, q, FR
def roots(beta):
    u = (-3+np.sqrt(13))/2; wf = u**(1/3)
    h = lambda w: 0.75*(1+w**3)/(w*w*(1-w**3))-beta**2
    out = {}
    if h(wf) < 0:
        out['P1'] = brentq(h, wf, 1-1e-15, xtol=1e-15); out['P2'] = brentq(h, 1e-6, wf, xtol=1e-15)
    wr = (3*np.sqrt(3)-5)**(1/3); g = lambda w: (w**3+2)/(2*w*(1-w**3))-beta
    if g(wr) < 0:
        out['N1'] = brentq(g, wr, 1-1e-15, xtol=1e-15); out['N2'] = brentq(g, 1e-6, wr, xtol=1e-15)
    return out
def jac(beta, w0):
    v, q, FR = fn(beta)
    def rhs(w, chi):
        th = np.tanh(chi); vv = v(w)
        return np.array([th-q(w)*(1-vv*th), (FR(w)+3*vv*vv)/(2*vv)-2*th])
    dq = lambda w: -(2/3)*beta*(2/w**3+1)
    th0 = (FR(w0)+3*v(w0)**2)/(4*v(w0)); chi0 = np.arctanh(th0)
    h = 1e-6
    J = np.zeros((2, 2))
    J[:, 0] = (rhs(w0+h, chi0)-rhs(w0-h, chi0))/(2*h)/dq(w0)
    J[:, 1] = (rhs(w0, chi0+h)-rhs(w0, chi0-h))/(2*h)
    lam = np.linalg.eigvals(J)
    dl = 1-v(w0)*th0
    return lam, lam/dl, th0, rhs(w0, chi0)
def report(b):
    beta = np.sqrt(b)/32**(1/3)
    v, q, FR = fn(beta); o = roots(beta)
    print('b=%g beta=%.6f xi=%.5f'%(b, beta, -2*beta**3))
    for k in ('P1', 'P2'):
        if k in o:
            lam, mu, th0, chk = jac(beta, o[k])
            print('  zero-K cone %s: w^3=%.9f  2m/R=%.9f  (closed (4/3)(1-u)/(1+u)=%.9f)  del/R=%.6f tanh(chi)=%.6f  exponents in lnR: %s  residual %.1e'%(k, o[k]**3, v(o[k])**2, 4/3*(1-o[k]**3)/(1+o[k]**3), q(o[k]), th0, np.sort(mu.real), np.abs(chk).max()))
    for k in ('N1', 'N2'):
        if k in o:
            w = o[k]; vv = v(w)
            # stability of the ray inside the set of rays: d(dq)/dlnR
            h = 1e-7; f = lambda w: 1-q(w)*(1-v(w)); dq = -(2/3)*beta*(2/w**3+1)
            lam = (f(w+h)-f(w-h))/(2*h)/dq/(1-vv)
            print('  light ray %s: w^3=%.9f v=%.9f 2m/R=%.9f del/R=%.6f  neighbour rays go as R^%.4f; R^2 n(R) of a hugging slice goes as R^-%.6f'%(k, w**3, vv, vv*vv, q(w), lam, FR(w)/(2*(1-vv)**2)))
if __name__ == '__main__':
    for b in (31.34, 40., 56., 100., 300., 1000.): report(b)
