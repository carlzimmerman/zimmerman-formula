"""CHANCE-037: May's stability bound for calm charges coupled by the linearised law."""
import numpy as np
from scipy.sparse.linalg import eigsh
print("1. Slope of the push in physical units, dh/d(4 pi G P), at small flux (threshold left out)")
for a0 in (9.36e-11, 1.131e-10, 9.36e-10):
    y = 1e-6*9.36e-11; h = a0*(y/a0)/(1-y/a0)
    print(f"   a0 = {a0:.3e}: slope = {h/y:.5f}")
print("   gravity between calm bits has slope -1: the sum is zero at linear order. With the threshold: push slope 0.")
print("2. Coupling matrix (gravity's or the push's, up to sign) of N equal charges at random places in a ball, one density.")


def mat(x):
    N = len(x); d = x[:, None]-x[None]; r2 = (d**2).sum(-1); np.fill_diagonal(r2, 1.)
    T = (3*d[..., :, None]*d[..., None, :]/r2[..., None, None]-np.eye(3))/r2[..., None, None]**1.5
    i = np.arange(N); T[i, i] = 0; B = -T; B[i, i] = T.sum(1)
    np.fill_diagonal(r2, 9e9)
    return B.transpose(0, 2, 1, 3).reshape(3*N, 3*N), np.sqrt(r2.min())


print("   Unit 4 pi G rho/3 (G m = 1, ball radius N^(1/3)); medians of 15 draws")
print("     N    top eigenvalue    4/r_min^3   forecast 4N/(2 ln 2)   semicircle edge")
for N in (50, 100, 200, 400):
    a = []; b = []; sc = []; chk = True
    for k in range(15):
        rng = np.random.default_rng(1000*N+k); v = rng.normal(size=(N, 3))
        x = v/np.linalg.norm(v, axis=1)[:, None]*(N*rng.random(N))[:, None]**(1/3)
        A, rm = mat(x)
        a.append(eigsh(A, k=1, which="LA", v0=np.ones(3*N)+0.1*np.sin(np.arange(3*N)), return_eigenvectors=False)[0])
        b.append(4/rm**3)
        if k == 0:
            chk = abs(np.linalg.eigvalsh(A)[-1]/a[0]-1) < 1e-8
        sc.append(2*A[~np.eye(3*N, dtype=bool)].std()*np.sqrt(3*N))
    print(f"   {N:4d}   {np.median(a):12.0f}   {np.median(b):10.0f}   {4*N/(2*np.log(2)):18.0f}   {np.median(sc):15.0f}     full solver agrees: {bool(chk)}")
print("3. While space expands at constant H_L, coupling over H_L^2 falls as rho_c/(2 rho_L), rho_c ~ 1/a^3:")
for a in (1, 2, 4, 10):
    print(f"   a={a:3d}: {0.5*0.3/a**3:.2e}   (start rho_c/rho_L = 0.3 for illustration)")
print("4. Choice that would do it: rate a0/c per partner, sqrt(n) a0/c = 3 H_L (or 2 sqrt(n) for a symmetric web)")
S = np.sqrt(8*np.pi/3); q = 0.5/S
print(f"   kappa = 1/2 needs n = {(3/q)**2:.0f} (random) or {(1.5/q)**2:.0f} (symmetric)")
n = 12; u, v = 3/np.sqrt(n)*S, 1.5/np.sqrt(n)*S
print(f"   n = {n}: kappa = {u:.3f} or {v:.3f} canonical, {u/1.21:.3f} or {v/1.21:.3f} alt")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
