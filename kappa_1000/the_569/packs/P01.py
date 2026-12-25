"""Checks behind pack P01. One thread, no input, same output each run."""
import math
import numpy as np
pi, sqrt, log = math.pi, math.sqrt, math.log
S0 = "S = a0^2/(4 pi G)"

print("T002 Berger sphere, weights (1,1,mu): curvatures by Milnor's formula")
def berger(mu):
    # [e1,e2]=l3 e3 etc. in an orthonormal frame of su(2) with metric diag(1,1,mu)
    l = (1/sqrt(mu), 1/sqrt(mu), sqrt(mu)); m = [sum(l)/2 - a for a in l]
    K = lambda i, j, k: l[k]*m[k] - m[i]*m[j]
    return K(0, 1, 2), K(0, 2, 1), K(1, 2, 0)
for mu in (1.0, 4/3, 2.0): print("  mu=%.4f" % mu, ["%.4f" % k for k in berger(mu)])

print("T004 holographic speeds in 3+1 dimensions, f = 1 - z^4")
z = np.linspace(1.0001, 4, 400001)
vE = sqrt(np.max((z**4 - 1)/z**6)); vB = sqrt(4/(2*3))
print("  v_E=%.5f v_B=%.5f ratio=%.5f 3^(-1/4)=%.5f" % (vE, vB, vE/vB, 3**-0.25))

print("T007 growth rate under observation every tau, over the free rate: ln cosh(y)/y")
for y in (0.1, 1, 3, 10, 100): print("  y=%g  %.5f" % (y, log(math.cosh(y))/y))

print("T010 hexagonal cell: mean square over inradius squared")
n = 2000; g = (np.arange(n) + 0.5)/n*2.4 - 1.2; X, Y = np.meshgrid(g, g)
hexa = np.ones_like(X, bool)
for k in range(3): hexa &= abs(X*math.cos(k*pi/3) + Y*math.sin(k*pi/3)) <= 1
print("  %.4f against 5/9 = %.4f" % ((X**2 + Y**2)[hexa].mean(), 5/9))

# (cosines written through half angles, to keep the digits at large S)
print("T013 one-axis twisting: best twist angle times S^(2/3); 12^(1/6)=%.4f" % 12**(1/6))
for S in (1e2, 1e4, 1e6, 1e8):
    mu = np.linspace(0.3, 3.5, 200001)*S**(-2/3)
    A = -np.expm1((2*S-2)*np.log1p(-2*np.sin(mu/2)**2)); B = 4*np.sin(mu/2)*np.exp((2*S-2)*np.log1p(-2*np.sin(mu/4)**2))
    V = 1 + 0.5*(S-0.5)*(-B*B/(A + np.sqrt(A*A + B*B)))
    print("  S=%g  %.4f" % (S, mu[np.argmin(V)]*S**(2/3)))

print("T015 thermodynamic uncertainty with the W of the setting, T and volume cancel: s = 2 D^2/(3 H tau)")
Ht = sqrt(8*pi/3)
for D in (0.5, 1.0): print("  D=%.1f  s=%.5f  kappa=%.4f" % (D, 2*D*D/(3*Ht), sqrt(4*pi/(2*D*D/(3*Ht)))))

print("T020 vacuum-like part of the average push stress, W - (2/3) P W', in units of", S0)
for D in (0.01, 0.1, 0.5, 0.9, 0.99): print("  D=%.2f  %.6f" % (D, -math.log1p(-D) - D - (2/3)*D*D/(1-D)))
D = np.linspace(1e-3, 0.9999, 100000); print("  largest value anywhere: %.3g" % np.max(-np.log1p(-D) - D - (2/3)*D*D/(1-D)))

print("T025 two-spin energy teleportation: best energy out over energy in")
I = np.eye(2); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
for k in (0.5, 1, 3, 10, 100):
    H = np.kron(sz, I) + np.kron(I, sz) + 2*k*np.kron(sx, sx)
    w, v = np.linalg.eigh(H); E0 = w[0]; gs = v[:, 0]
    proj = {a: np.kron((I + a*sx)/2, I) for a in (1, -1)}
    e = lambda f: sum((u.conj() @ H @ u).real for u in f) - E0
    EA = e([proj[a] @ gs for a in proj])
    def after(t): return e([np.kron(I, math.cos(t)*I - 1j*a*math.sin(t)*sy) @ proj[a] @ gs for a in proj])
    EB = EA - min(after(t) for t in np.linspace(-pi/2, pi/2, 20001))
    y = k*k; print("  k/h=%g  %.5f   closed form %.5f" % (k, EB/EA, sqrt((1+2*y)**2 + y) - (1+2*y)))
