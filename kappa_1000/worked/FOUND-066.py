"""FOUND-066: averaging the push's law over cells, with a uniform tide. python3 -B FOUND-066.py
Units: energy a0^2/(4 pi G), flux D = 4 pi G P/a0, pull E = g/a0."""
import numpy as np
from scipy.optimize import minimize
from scipy.integrate import quad
w = lambda D: -np.log1p(-np.abs(D)) - np.abs(D)
ws = lambda E: E - np.log1p(E)
print("A. The tide in a round cell. Clump m in the middle, tide T: D(r) = m/r^2 + T r/3 (three dimensions). Zero push at the edge R:")
print("   E(D) = 0 only at D = 0, so T = -3m/R^3 = -(4 pi G/a0) x mean calm density, whatever W and a0 are.")
for m, R in ((.01, .5), (.05, 1.), (.2, 3.)):
    for nm, Ef in (("law", lambda D: D/(1-abs(D))), ("linear", lambda D: D), ("cubic", lambda D: D+D**3)):
        lo, hi = -3*m/R**3-.9/R, 0.
        for _ in range(80):
            T = (lo+hi)/2; lo, hi = (T, hi) if Ef(m/R**2+T*R/3) < 0 else (lo, T)
        print(f"   m = {m:4.2f}, R = {R:3.1f}, {nm:6s}: T = {T:9.5f}, -3m/R^3 = {-3*m/R**3:9.5f}")
print("   Other reading, mean stress of the push zero: its trace 3w - 2ED at D = .01 .1 .5 .9:", *(f"{3*w(D)-2*D*D/(1-D):.4f}" for D in (.01, .1, .5, .9)), "- never zero but at D = 0")
print("   A tide left over inside a lattice of cells: flux T x over N cells of size 1, one dimension, T = 0.05; mean energy per length:")
print("  ", *(f"N = {N}: {quad(lambda x: w(.05*x), -N/2, N/2)[0]/N:.4f};" for N in (1, 4, 16, 32, 39)), "no rest state beyond N = 40. No average exists.")
print("\nB. One dimension, exact: the charge fixes the flux, so W_next(D) = mean of W(D + p), p even on [-d/2, d/2] (sheets on an even background).")
print("   Repeat, with d a fixed share del = 0.2 of the largest flux allowed, and rescale that largest flux to 1: factor B = 1 - del/2 each time.")
x = np.linspace(-1, 1, 4001); gl, gw = np.polynomial.legendre.leggauss(24)
def step(f, de):
    B = 1-de/2; return sum(.5*q*np.interp(B*x+de/2*z, x, f) for z, q in zip(gl, gw))
for c0 in (0., .3):
    f = w(np.clip(x, -.9999999, .9999999))+c0
    print(f"   constant added at the start {c0}:")
    for n in range(0, 41):
        if n in (0, 1, 2, 5, 10, 20, 40):
            i = abs(x) <= .5; X = np.vstack([np.ones(i.sum()), x[i]**2, abs(x[i])**3]).T; c = np.linalg.lstsq(X, f[i], rcond=None)[0]
            print(f"     step {n:2d}: W = {c[0]:7.4f} + {c[1]:9.3e} D^2 + {c[2]:10.3e} |D|^3;  constant/(D^2 term) = {c[0]/c[1]:10.3e}")
        f = step(f, .2)
print("   Shapes D^n + lower come back times B^n: the constant never shrinks, D^2 shrinks by B^2, and the |D|^3 that makes the galaxy law fades against D^2.")
for d in (.05, .2, .5, 1.):
    k = -d/(3*(4-d)); B = 1-d/2; X = .37; m = sum(.5*q*(B*X+d/2*z)**2 for z, q in zip(gl, gw))+k
    print(f"   del = {d:4.2f}: the shape D^2 {k:+.4f} comes back times B^2 (check {m/(X*X+k)-B*B:.1e}); its constant is negative and follows del.")
print("\nC. Two dimensions, the full cell problem: div D(E0 + grad y) = clump - mean, periodic, solved by its minimum principle")
def cell(n, amp, E0, r=.12):
    q = (np.arange(n)+.5)/n-.5; xx, yy = np.meshgrid(q, q, indexing="ij"); rho = np.exp(-(xx**2+yy**2)/(2*r*r)); rho = amp*(rho/rho.mean()-1)
    k = np.fft.fftfreq(n)*2*np.pi; lap = (4*np.sin(k/2)**2)[:, None]+(4*np.sin(k/2)**2)[None, :]; lap[0, 0] = 1; S = 1/(n*np.sqrt(lap)); S[0, 0] = 0
    P = lambda z: np.fft.ifft2(np.fft.fft2(z)*S).real      # y = P z, to speed the search
    dif = lambda y, ax, sg: sg*(np.roll(y, -sg, ax)-y)*n          # forward (+1) or backward (-1) slope; all four pairs averaged keep the mirror symmetry
    adj = lambda u, ax, sg: sg*(np.roll(u, sg, ax)-u)*n
    four = [(i, j) for i in (1, -1) for j in (1, -1)]
    def J(z):
        y = P(z.reshape(n, n)); G = rho.copy(); val = (rho*y).sum()
        for i, j in four:
            a, b = dif(y, 0, i)+E0, dif(y, 1, j); e = np.hypot(a, b); val += ws(e).sum()/4; G += (adj(a/(1+e), 0, i)+adj(b/(1+e), 1, j))/4
        return val, P(G).ravel()
    s = minimize(J, np.zeros(n*n), jac=True, method="L-BFGS-B", options=dict(maxiter=3000, maxfun=4000, ftol=1e-15, gtol=1e-9, maxcor=20))
    y = P(s.x.reshape(n, n)); Dm = wm = mx = 0
    for i, j in four:
        a, b = dif(y, 0, i)+E0, dif(y, 1, j); e = np.hypot(a, b); Dm += (a/(1+e)).mean()/4; wm += w(e/(1+e)).mean()/4; mx = max(mx, (e/(1+e)).max())
    return Dm, wm, mx, E0*Dm-J(s.x)[0]/n**2
print("   strength = mean calm density x cell size x 4 pi G/a0.  1 - D/E must fall like E in the galaxy law.")
Es = (.003, .01, .03, .1, .3)
for amp in (0., .3, 1., 1.5):
    R = [cell(64, amp, E) for E in Es]
    print(f"   strength {amp:3.1f}: 1 - D/E at E = .003 .01 .03 .1 .3:", *(f"{1-r[0]/E:.4f}" for r, E in zip(R, Es)), f"| W(E=.003) = {R[0][1]:.5f}, two ways differ {abs(R[0][1]-R[0][3]):.0e}, largest flux {R[0][2]:.3f}")
r1, r2 = cell(64, 1., .01), cell(96, 1., .01); print(f"   finer grid, strength 1, E = .01: {1-r1[0]/.01:.4f} -> {1-r2[0]/.01:.4f}; energy {r1[1]:.5f} -> {r2[1]:.5f}")
a, b = cell(64, 1., .08), cell(64, 1., .12); print(f"   check dW/dD = E on the averaged law at E = 0.1: {(b[1]-a[1])/(b[0]-a[0]):.5f}")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
