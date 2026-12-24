"""OPT-061: gap of a network with z neighbours, kappa for every whole z. python3 -B OPT-061.py"""
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
C = (8*np.pi/3)**.5
gap = lambda z: z - 2*(z-1)**.5
rng = np.random.default_rng(1)
ones = np.ones

print("A. Is the bound right? gap of the endless tree, against the gap of a random network of 4000 cells")
for z in (3, 4, 6, 8, 12):
    n = 4000; M = sp.csr_matrix((n, n))
    for _ in range(z//2):  # neighbours along random rings, and one random pairing if z is odd
        p = rng.permutation(n); M = M + sp.csr_matrix((ones(n), (p, np.roll(p, 1))), shape=(n, n))
    M = M + M.T
    if z % 2:
        p = rng.permutation(n); q = np.empty(n, int); q[p[::2]] = p[1::2]; q[p[1::2]] = p[::2]
        M = M + sp.csr_matrix((ones(n), (np.arange(n), q)), shape=(n, n))
    top = np.sort(eigsh(M, k=2, which='LA', return_eigenvectors=False))
    print(f"   z = {z:2d}: z - 2 sqrt(z-1) = {gap(z):.4f} = (sqrt(z-1)-1)^2 = {((z-1)**.5-1)**2:.4f};  random network {z-top[0]:.4f}")

print("\nB. kappa for every whole z. R1 = the row (gap x a0/c = H). R2 = the twin row MATH-032 (gap x H = a0/c).")
print("   R3 = as R1, but a0/c is the rate of leaving a cell, shared over z ways (gap/z). R4 = as R1 against volume stretching 3H.")
print("     z     gap   a0/(cH) R1  kappa R1  kappa R2  kappa R3  kappa R4")
for z in list(range(3, 25)) + [30]:
    g = gap(z); print(f"    {z:2d} {g:7.4f}    {1/g:7.4f}   {C/g:8.3f}  {C*g:8.3f}  {C*z/g:8.3f}  {3*C/g:8.3f}")
for nme, f in (("R1", lambda z: C/gap(z)), ("R2", lambda z: C*gap(z)), ("R3", lambda z: C*z/gap(z)), ("R4", lambda z: 3*C/gap(z))):
    print(f"   {nme}: z with kappa inside 0.29 to 0.83:", [z for z in range(3, 400) if .29 <= f(z) <= .83] or "none")
print("   z = 2 is a chain: gap 0. A mean z need not be whole: random (Voronoi) cells 15.535 ->", round(C/gap(15.535), 3), "; foam cells about 13.4 ->", round(C/gap(13.4), 3))
print("   Tree of a space whose cells split when lengths grow b times, z = 1 + b^3: b = 2 ->", round(C/gap(9), 3), "; b = e ->", round(C/gap(1+np.e**3), 3), "; b = 3 ->", round(C/gap(28), 3))

print("\nC. Cells that fill flat space: smallest rate on a box of L cells a side (formula, and by eigenvalues at L = 12)")
nb = {"cubes z=6": [(1,0,0),(0,1,0),(0,0,1)], "close packing z=12": [(1,0,0),(0,1,0),(0,0,1),(1,-1,0),(0,1,-1),(1,0,-1)],
      "Kelvin cells z=14": [(1,0,0),(0,1,0),(0,0,1),(1,1,1),(1,1,0),(0,1,1),(1,0,1)]}
def flat(v, L):
    k = 2*np.pi*np.arange(L)/L; kx, ky, kz = np.meshgrid(k, k, k, indexing='ij')
    return np.sort(sum(2-2*np.cos(a*kx+b*ky+c*kz) for a, b, c in v).ravel())[1]
for name, v in nb.items():
    L = 12; n = L**3; idx = np.arange(n).reshape(L, L, L); M = sp.csr_matrix((n, n))
    for s in v: M = M + sp.csr_matrix((ones(n), (idx.ravel(), np.roll(idx, s, (0, 1, 2)).ravel())), shape=(n, n))
    M = M + M.T; e = 2*len(v) - np.sort(np.linalg.eigvalsh(M.toarray()))[-2]
    print(f"   {name:19s}: L=12 {flat(v,12):.4f} (eig {e:.4f}), L=24 {flat(v,24):.4f}, L=48 {flat(v,48):.4f}, L=96 {flat(v,96):.4f}; tree value {gap(2*len(v)):.3f}")
print("   Falls as 1/L^2 to nothing: no gap, no balance.")

print("\nD. Cells that fill curved (hyperbolic) space: right-angled dodecahedra, z = 12, every cell built")
p = (1+5**.5)/2; pm = (1, -1)
ico = np.array([(0,a,b*p) for a in pm for b in pm] + [(a,b*p,0) for a in pm for b in pm] + [(b*p,0,a) for a in pm for b in pm])/(1+p*p)**.5
a = (1-1/5**.5)**-.5; nrm = np.c_[ico*a, np.full(12, (a*a-1)**.5)]; J = np.diag([1, 1, 1, -1.])
S = [np.eye(4) - 2*np.outer(v, v@J) for v in nrm]
R = 6; key = {(0., 0., 0.): 0}; mats = np.array([np.eye(4)]); I = []; Jc = []; sizes = [1]; start = 0
for r in range(R):
    new = []; base = len(key)
    for s in S:
        prod = mats @ s; pts = np.round(prod[:, :3, 3], 3) + 0.
        for m, t in enumerate(map(tuple, pts)):
            if t not in key: key[t] = len(key); new.append(prod[m])
            I.append(start+m); Jc.append(key[t])
    start = base; mats = np.array(new); sizes.append(len(new))
n = len(key); A = sp.csr_matrix((ones(len(I)), (I, Jc)), shape=(n, n)); A = ((A + A.T) > 0).astype(float)
print("   cells at 0, 1, 2, ... steps:", sizes)
off = np.cumsum(sizes)
print("   links per inner cell, least and most:", int(A[:off[R-1]].sum(1).min()), int(A[:off[R-1]].sum(1).max()))
tops = [eigsh(A[:off[r], :off[r]], k=1, which='LA', return_eigenvectors=False)[0] for r in range(3, R+1)]
v = np.zeros(n); v[0] = 1; m = [1.]
for k in range(R): v = A@v; m.append((v*v).sum())
print("   strongest link sum inside 3, 4, 5, 6 steps (each a floor for the endless one):", np.round(tops, 4))
print("   floor from counting closed walks, sqrt of last ratio:", round((m[-1]/m[-2])**.5, 4))
def lam(x):  # ceiling: a positive function t^steps * g(number of ways back) that no cell's neighbours exceed lam times
    t, g2, g3 = np.exp(x); g = [1, 1, g2, g3]; up = {1: 6*1+5*g2, 2: 4*1+4*g2+2*g3, 3: 3*1+3*g2+3*g3}
    return max([12*t] + [(t*up[k] + k*max(g[max(k-1, 1):])/t)/g[k] for k in (1, 2, 3)])
b = min((minimize(lam, rng.normal([-1, 0, 0], .4), method='Nelder-Mead', options=dict(maxiter=4000, xatol=1e-10, fatol=1e-12)) for _ in range(20)), key=lambda o: o.fun)
lo, hi = 12-b.fun, 12-tops[-1]
print(f"   ceiling {b.fun:.4f}. So the gap lies between {lo:.3f} and {hi:.3f}; the tree with z = 12 has {gap(12):.3f}")
print(f"   kappa R1 between {C/hi:.3f} and {C/lo:.3f} instead of {C/gap(12):.3f}")
print("   The four regular tilings of this space with finite cells have z = 6, 12, 12, 20: nothing picks one.")

print("\nE. Size of a cell crossed at light speed in the time c/a0, in horizon radii c/H: (c^2/a0)/(c/H) = gap")
print("   ", {z: round(float(gap(z)), 2) for z in (3, 4, 5, 9, 12, 14)}, "-> equal to the horizon exactly at z = 5, kappa =", round(C/gap(5), 3))
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
