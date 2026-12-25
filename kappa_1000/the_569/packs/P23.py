"""Numbers for pack P23 (T554, T558, T559, T561, T565, T566, T573). One thread, fixed seeds."""
import os
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ[v] = '1'
import math
import numpy as np

# T554: tail exponent of a speed-blind touch in which a bit takes over the share q of the speed difference
def f554(s, q): return 1 - q**s - (1 - q)**s - s*q*(1 - q)
print('T554 residual of the exponent equation at s=2 and s=3 for q=0.05,0.15,0.4:', ['%.1e %.1e' % (abs(f554(2, q)), abs(f554(3, q))) for q in (.05, .15, .4)], ' at s=2.5, 4, q=0.15: %.4f %.4f' % (f554(2.5, .15), f554(4, .15)))

# T558: sign gauge theory on a 4d lattice at its self-dual coupling, started ordered and disordered
def gauge(L, hot, sweeps, skip, seed):
    r = np.random.default_rng(seed); b = 0.5*math.log(1 + math.sqrt(2))
    U = r.choice([-1, 1], size=(4,) + (L,)*4) if hot else np.ones((4,) + (L,)*4, int)
    par = np.indices((L,)*4).sum(0) % 2; S = lambda A, d, m: np.roll(A, -d, m)
    out = []
    for t in range(sweeps):
        for m in range(4):
            for p in (0, 1):
                st = 0
                for n in range(4):
                    if n == m: continue
                    st = st + U[n]*S(U[m], 1, n)*S(U[n], 1, m)
                    D = S(U[n], -1, n)
                    st = st + D*S(U[m], -1, n)*S(D, 1, m)
                up = r.random((L,)*4) < 1/(1 + np.exp(-2*b*st))
                U[m] = np.where(par == p, np.where(up, 1, -1), U[m])
        if t >= skip:
            out.append(np.mean([np.mean(U[m]*S(U[n], 1, m)*S(U[m], 1, n)*U[n]) for m in range(4) for n in range(m)]))
    return np.mean(out)
c, h = gauge(8, False, 400, 100, 1), gauge(8, True, 400, 100, 2)
w0 = -math.log(1 - .07) - .07
print('T558 mean face, ordered %.4f, disordered %.4f, half sum %.4f (duality: %.4f), step %.4f' % (c, h, (c + h)/2, 1/math.sqrt(2), c - h))
for nm, mean in (('cost 1-face', 1 - 1/math.sqrt(2)), ('face itself', 1/math.sqrt(2))):
    s = w0*mean/(c - h); print('     W at load 0.07 in a0^2/(4 pi G): %.6f; %s: s = %.6f, kappa = %.2f' % (w0, nm, s, math.sqrt(4*math.pi/s)))

# T559: first sign-changing tone of the p-Laplacian on the unit three-sphere, f depending on one angle, zero at the equator
def tone(p, n=20000):
    # sin^2 |f'|^(p-2) f' = -Q;  Q' = lam sin^2 f^(p-1), f(0)=1, f(pi/2)=0: iterate the inverse operator
    x = (np.arange(n) + .5)*(math.pi/2)/n; dx = x[1] - x[0]; f = np.cos(x); w = np.sin(x)**2
    for _ in range(200):
        Q = np.cumsum(w*f**(p - 1))*dx
        fp = (Q/np.sin(x + dx/2)**2)**(1/(p - 1))
        g = (np.cumsum(fp[::-1])[::-1])*dx - fp*dx/2*0
        lam = (f.max()/g.max())**(p - 1); f = g/g.max()
    return lam
print('T559 tone at p=2: %.4f (exact 3); at p=3: %.4f, its cube root %.4f' % (tone(2.), tone(3.), tone(3.)**(1/3)))

# T561: Watson's integral and the lowest energy of a wave field on a cubic lattice
W = math.sqrt(6)/(32*math.pi**3)*math.gamma(1/24)*math.gamma(5/24)*math.gamma(7/24)*math.gamma(11/24)/6
k = (np.arange(200) + .5)*math.pi/200; q = 4*np.sin(k/2)**2
eps = .5*np.mean(np.sqrt(q[:, None, None] + q[None, :, None] + q[None, None, :]))
print('T561 lattice potential at its own place %.6f; lowest energy per cell %.5f hbar c/cell; kappa = 4 pi/(W sqrt(eps)) = %.3f for a bit of Planck mass' % (W, eps, 4*math.pi/(W*math.sqrt(eps))))

# T565: ratio of the two leading terms of the averaged lattice sum, n compact fluxes
zeta = lambda s: sum(j**-s for j in range(1, 2000)) + 1999.5**(1 - s)/(s - 1)
print('T565 ratio for n=3..10:', ['%.4f' % (math.sqrt(math.pi)*math.gamma(n/2 - .5)*zeta(n - 1)/(math.gamma(n/2)*zeta(n))) for n in range(3, 11)])

# T566: first level value of the hemisphere of the unit three-sphere, by differences
u = lambda a: (a - math.sin(a)*math.cos(a))/math.sin(a)**2
a, d = math.pi/2, 1e-4
print('T566 slope over value at the edge %.6f (4/pi = %.6f)' % ((u(a + d) - u(a - d))/(2*d)/u(a), 4/math.pi))
b = 1.0; print('     equation residual at angle 1: %.1e' % abs((u(b+d)-2*u(b)+u(b-d))/d**2 + 2/math.tan(b)*(u(b+d)-u(b-d))/(2*d) - 2*u(b)/math.sin(b)**2))

# T573: least constant for the rest of the push energy cut at fourth order
D = np.linspace(-3, 3, 600001); print('T573 least value of D^3/3+D^4/4: %.6f at D = %.4f; for D >= 0: %.1f' % ((D**3/3 + D**4/4).min(), D[(D**3/3 + D**4/4).argmin()], (D[D >= 0]**3/3 + D[D >= 0]**4/4).min()))
