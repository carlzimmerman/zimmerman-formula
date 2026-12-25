"""Pack P20: the numbers behind the rows that algebra alone did not finish. One thread, a few seconds."""
import os
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ[v] = '1'
import numpy as np
from math import pi, sqrt, log, exp, sinh, cosh, atan, erf
from scipy.optimize import brentq, minimize_scalar
from scipy.special import spherical_jn
from scipy.linalg import eigh
np.seterr(all='ignore')
QK = sqrt(8*pi/3)

print('T476 best coprime-factor margin for x/(s^2-1), time in 1/H; x = scaling of output against input')
for x in (0.1, 1.0, 10.0):
    A = np.array([[0, 1.], [1, 0]]); B = np.array([[0], [1.]]); C = np.array([[x, 0]])
    def care(A, B, Q):
        n = len(A); M = np.block([[A, -B@B.T], [-Q, -A.T]]); w, V = np.linalg.eig(M)
        S = V[:, w.real < 0]; return np.real(S[n:]@np.linalg.inv(S[:n]))
    X = care(A, B, C.T@C); Z = care(A.T, C.T, B@B.T)
    g2 = 1 + max(np.linalg.eigvals(X@Z).real); L = (1-g2)*np.eye(2) + X@Z
    F = -B.T@X; M = L.T@(A+B@F) + g2*Z@C.T@C
    k0 = -(B.T@X@np.linalg.solve(M, g2*Z@C.T))[0, 0]
    print(f'  x={x:5.1f} margin={1/sqrt(g2):.5f} regulator stiffness={X[0,1]:.5f} (1+sqrt(1+x^2)={1+sqrt(1+x*x):.5f}) controller static stiffness/H^2={k0*x:.5f} rate/H={sqrt(abs(k0*x)):.5f} kappa={QK*sqrt(abs(k0*x)):.4f}')

print('T477 turning point of the Fair loss with least worst-case variance, Gaussian readings of width 1, outlier share eps')
t = np.linspace(-10, 10, 20001); dt = t[1]-t[0]; ph = np.exp(-t*t/2)/sqrt(2*pi)
def worst(c, e):
    psi = t/(1+abs(t)/c); dpsi = 1/(1+abs(t)/c)**2
    return ((1-e)*np.sum(psi**2*ph)*dt + e*c*c)/((1-e)*np.sum(dpsi*ph)*dt)**2
for e in (0.001, 0.01, 0.05, 0.1, 0.3):
    c = exp(minimize_scalar(lambda u: worst(exp(u), e), bounds=(-6, 4), method='bounded', options={'xatol': 1e-8}).x)
    print(f'  eps={e:5.3f} turning point={c:.4f} widths')

print('T479 greedy search on a 1/r^3 network')
y = (np.arange(400000)+.5)/400000
print(f'  drift of ln(distance) per hop times ln n: integral={np.mean(-np.log(y)*y*y/(1-y*y)):.6f}  pi^2/8-1={pi**2/8-1:.6f}')
v = pi**2/8-1; f = lambda u: exp(u) - u*u/v
r1, r2 = brentq(f, .3, 1.5), brentq(f, 3, 6)
print(f'  n = ln(n)^2/v : n={exp(r1):.4f} and n={exp(r2):.4f}; kappa={QK*exp(r1):.4f}, {QK*exp(r2):.3f}')

print('T482 r\'\' = H^2 r - a0 sgn(r(t-tau)), units a0=1, tau=1, H=0.05: successive turning points')
h = 1e-3; n = int(1/h); r, vel = 0.1, 0.0; hist = [r]*(n+1); peaks = []
for i in range(60000):
    a = 0.0025*r - np.sign(hist[-(n+1)]); vn = vel+h*a
    if vel*vn < 0: peaks.append(abs(r))
    vel = vn; r += h*vel; hist.append(r)
    if abs(r) > 1e4: break
print('  ' + ' '.join(f'{p:.2f}' for p in peaks[:12]), ' no steady size' if peaks and peaks[-1] > 3*peaks[0] else '')

print('T483 longitudinal fields in a ball of radius R with wavenumbers below K: RK where the best share inside is one half')
gx, gw = np.polynomial.legendre.leggauss(60); u = (gx+1)/2; w = gw/2
def best(c, l):
    rr = u; J = lambda m: spherical_jn(m, c*np.outer(u, rr)) if m >= 0 else 0*np.outer(u, rr)
    W = w*rr**2
    M = (l*(J(l-1)*W)@J(l-1).T + (l+1)*(J(l+1)*W)@J(l+1).T)/(2*l+1)*(2/pi)*c**3
    s = np.sqrt(w)*u; return np.linalg.eigvalsh(M*np.outer(s, s))[-1]
for l in (0, 1, 2, 3):
    c = brentq(lambda c: best(c, l)-.5, .5, 9); print(f'  l={l} RK={c:.5f}  kappa: K=2 pi a0/c^2 -> {QK*c/(2*pi):.4f}   K=a0/c^2 -> {QK*c:.4f}')

print('T484 full thrust then full brake, return in 1/H')
t1 = np.arcsinh(sinh(1)/2); x0 = 1+cosh(1)-sqrt(4+sinh(1)**2); u_ = 1/x0
x1 = u_+(1-u_)*cosh(t1); v1 = (1-u_)*sinh(t1); T = 1-t1
print(f'  a0/(H^2 r0)={u_:.5f}; end point {-u_+(x1+u_)*cosh(T)+v1*sinh(T):.1e}, end speed {(x1+u_)*sinh(T)+v1*cosh(T):.1e}')

print('T491 friction 3H, delay 1/H: k where the linear loop s(s+3)+k exp(-s) loses stability')
o = brentq(lambda o: atan(o/3)+o-pi/2, .1, 2); k = o*sqrt(o*o+9)
print(f'  omega={o:.5f} k={k:.5f}; if k=(a0/cH)^2, kappa={QK*sqrt(k):.4f}')

print('T492 slowest loss from the ball |D|<1, generator theta*Laplace - grad(w).grad, w=-ln(1-D)-D, wall at the cap')
N = 1500; hh = 1/N; rf = np.arange(N+1)*hh; rc = (np.arange(N)+.5)*hh
for th in (0.5, 1.0, 1.5, 2.0, 5.0, 100.0):
    lw = lambda r: r*r*np.exp((np.log(np.maximum(1-r, 1e-300))+r)/th)
    kf = lw(rf); m = lw(rc)
    d = (kf[:-1]+kf[1:])/hh**2; d[-1] = (kf[-2] + 2*lw(np.array([1-hh/4]))[0])/hh**2
    if th <= 1: d[-1] = kf[-2]/hh**2
    A_ = np.diag(d)-np.diag(kf[1:-1]/hh**2, 1)-np.diag(kf[1:-1]/hh**2, -1); q = 1/np.sqrt(m)
    from scipy.linalg import eigh_tridiagonal
    lam = eigh_tridiagonal(d*q*q, -kf[1:-1]/hh**2*q[:-1]*q[1:], select='i', select_range=(0, 0))[0][0]
    print(f'  theta={th:6.1f} lambda/theta={abs(lam):.3f}' + ('  (wall never reached)' if th <= 1 else ''))
print(f'  no drift: pi^2={pi**2:.3f}')

print('T496 k^2 exp(-k^2) >= 0 everywhere; its transform ~ (3/2 - r^2/4) exp(-r^2/4)')
kk = np.linspace(1e-4, 12, 40001)
for r_ in (1., 2.4, 2.5, 5.): print(f'  r={r_} transform={np.sum(kk**4*np.exp(-kk**2)*np.sinc(kk*r_/pi))*(kk[1]-kk[0]):+.5f}')

print('T500 largest loop gain (2/3) x^2/(1+E)^2 inside the horizon x<=1: ', max((2/3)*x*x/(1+E)**2 for x in np.linspace(0, 1, 101) for E in np.logspace(-4, 4, 81)))
