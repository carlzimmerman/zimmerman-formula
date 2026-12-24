"""FOUND-076: invariant forms of the Maxwell algebra, its scaling, the freedom left by 'degree one'. python3 -B FOUND-076.py"""
import numpy as np, itertools
from scipy.optimize import fsolve
np.seterr(all="ignore"); rng = np.random.default_rng(1); eta = np.diag([-1., 1, 1, 1]); pr = list(itertools.combinations(range(4), 2))
J = lambda a, b: vec(0, a, b); Z = lambda a, b: vec(10, a, b)
def vec(o, a, b):
    v = np.zeros(16)
    if a != b: v[o + pr.index((min(a, b), max(a, b)))] = 1 if a < b else -1
    return v
def P(a): v = np.zeros(16); v[6 + a] = 1; return v
def rot(T, a, b, c, d): return eta[b, c] * T(a, d) - eta[a, c] * T(b, d) - eta[b, d] * T(a, c) + eta[a, d] * T(b, c)
def algebra(k):                                  # k = 0: Maxwell. k != 0: its semisimple relative (k = one inverse length squared)
    f = np.zeros((16, 16, 16))                   # [T_i, T_j] = f[i,j,:] T
    def put(i, j, v): f[i, j] = v; f[j, i] = -v
    for i, (a, b) in enumerate(pr):
        for j, (c, d) in enumerate(pr):
            f[i, j] = rot(J, a, b, c, d); put(i, 10 + j, rot(Z, a, b, c, d)); f[10 + i, 10 + j] = k * rot(Z, a, b, c, d)
        for c in range(4):
            v = eta[b, c] * P(a) - eta[a, c] * P(b); put(i, 6 + c, v); put(10 + i, 6 + c, k * v)
    for a in range(4):
        for b in range(4): f[6 + a, 6 + b] = Z(a, b)
    return f
null = lambda M: (lambda u, s, vt: vt[(s > 1e-9).sum():])(*np.linalg.svd(M))
def forms(f):
    n = len(f); idx = [(i, j) for i in range(n) for j in range(i, n)]; cols = []
    for i, j in idx:
        B = np.zeros((n, n)); B[i, j] = B[j, i] = 1; T = np.einsum('kim,mj->kij', f, B); cols.append((T + T.transpose(0, 2, 1)).ravel())
    out = []
    for v in null(np.array(cols).T):
        B = np.zeros((n, n))
        for (i, j), x in zip(idx, v): B[i, j] = B[j, i] = x
        out.append(B)
    return out
def derivations(f):
    n = len(f); cols = []
    for i in range(n):
        for j in range(n):
            D = np.zeros((n, n)); D[i, j] = 1    # D T_i = T_j
            cols.append((np.einsum('abm,mc->abc', f, D) - np.einsum('am,mbc->abc', D, f) - np.einsum('bm,amc->abc', D, f)).ravel())
    return null(np.array(cols).T).reshape(-1, n, n)
print("A. The algebra: 6 turns J, 4 shifts P, 6 tensor charges Z, [P,P] = Z")
for k, name in ((0., "Maxwell algebra      "), (1., "semisimple relative  ")):
    f = algebra(k); jac = np.einsum('ijm,mkl->ijkl', f, f); jac = jac + jac.transpose(1, 2, 0, 3) + jac.transpose(2, 0, 1, 3)
    Bs = forms(f); mix = sum(x * B for x, B in zip(rng.normal(size=len(Bs)), Bs)); sv = np.linalg.svd(mix)[1]; de = derivations(f)
    print(f"   {name}: Jacobi miss {abs(jac).max():.0e}; invariant forms {len(Bs)}; rank of a general one {(sv > 1e-9).sum()} of 16; derivations {len(de)}, inner {np.linalg.matrix_rank(f.reshape(16, -1))}")
    if k == 0:
        blk = {'JJ': (0, 6, 0, 6), 'JP': (0, 6, 6, 10), 'JZ': (0, 6, 10, 16), 'PP': (6, 10, 6, 10), 'PZ': (6, 10, 10, 16), 'ZZ': (10, 16, 10, 16)}
        print("      dimension of each block over all forms:", {q: int(np.linalg.matrix_rank(np.array([B[a:b, c:d].ravel() for B in Bs]), tol=1e-9)) for q, (a, b, c, d) in blk.items()})
        print("      joint JZ+PP dimension:", np.linalg.matrix_rank(np.array([np.r_[B[:6, 10:].ravel(), B[6:10, 6:10].ravel()] for B in Bs]), tol=1e-9), "(1 means the two blocks are tied)")
        S = lambda l: np.diag([1.] * 6 + [l] * 4 + [l * l] * 6)
        for l in (2., 7.): s = np.diag(S(l)); print(f"      scaling P -> {l:.0f} P, Z -> {l*l:.0f} Z: change in the brackets {abs(np.einsum('i,j,ijk->ijk', s, s, f) - np.einsum('ijk,k->ijk', f, s)).max():.0e}")
print("\nB. How many functions of degree one? M^AB = F^A ^ F^B has rank 6 at most (two-forms in four dimensions)")
om = np.block([[np.zeros((3, 3)), np.eye(3)], [np.eye(3), np.zeros((3, 3))]])
su2 = np.zeros((3, 3, 3))
for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)): su2[i, j, k] = 1; su2[j, i, k] = -1
su2u1 = np.zeros((4, 4, 4)); su2u1[:3, :3, :3] = su2
for name, f in (("SU(2), gravity alone", su2), ("SU(2) x U(1), gravity and one push field", su2u1), ("Maxwell algebra", algebra(0.)), ("semisimple relative", algebra(1.))):
    n = len(f); F = rng.normal(size=(n, 6)); M = F @ om @ F.T
    tan = [];
    for i in range(n):
        for j in range(6): d = np.zeros((n, 6)); d[i, j] = 1; X = d @ om @ F.T; tan.append((X + X.T).ravel())
    orb = [(f[a].T @ M + M @ f[a]).ravel() for a in range(n)]
    r1, r2 = np.linalg.matrix_rank(np.array(tan), tol=1e-8), np.linalg.matrix_rank(np.array(orb), tol=1e-8)
    print(f"   {name:42s}: M has {r1:2d} free entries, gauge removes {r2:2d}, invariants {r1 - r2:2d}, ratios of degree zero {r1 - r2 - 1:2d}: f = M0 x any function of these")
print("\nC. Does degree one forbid a constant or tie a0? Take gravity + a constant V + the law's own push (scale a0),")
print("   remove the metric (N, a1, a2) by its own algebraic equations, and scale all curvatures by s: f(sF)/(s^2 f(F)) must be 1.")
def act(x, F, V, a0):
    N, a1, a2 = x; p1, q1, p2, q2, h = F; E = h / (N * a1) / a0; return N*a1*q1 + a2*a2*p1 + 2*(N*a2*q2 + a1*a2*p2) + N*a1*a2*a2 * (2*a0*a0*(E - np.log(1 + E)) - V)
def grad(x, F, V, a0): return [(act(x + e, F, V, a0) - act(x - e, F, V, a0)) / 2e-5 for e in np.eye(3) * 1e-5]
def fval(F, V, a0):
    x, info, ok, _ = fsolve(grad, np.ones(3) * np.sqrt(3 * np.mean(F[:4]) / V), args=(F, V, a0), full_output=True, xtol=1e-11); return act(x, F, V, a0), ok
F0 = np.array([1.05, .97, 1.02, .95, .3])
for V, a0 in ((3., .2), (3., 1.), (3., 5.), (1., .2), (10., .2)):
    (f0, o0), out = fval(F0, V, a0), []
    for s in (.5, 2., 6.): v, o = fval(s * F0, V, a0); out.append(v / (s * s * f0) if o == 1 and o0 == 1 else np.nan)
    print(f"   V = {V:4.1f}, a0 = {a0:3.1f}: f = {f0:8.4f}, ratios for s = 0.5, 2, 6:", " ".join(f"{r:.7f}" for r in out))
print("   Every V and every a0 gives a function of degree one. The demand forbids no constant and ties nothing.")
print("\nD. The number in terms of the free function: f along the push = rho c^2 (-1 + c2 X^2 - c3 X^3 ...), law: (a0^2/(4 pi G)) (E^2/2 - E^3/3 ...)")
kap = lambda c2, c3: (8 * np.pi * c2) ** 1.5 / (12 * np.pi * c3)
def direct(c2, c3, G=1., rho=1.):               # match the two series: X = t h; c2 t^2 rho = 1/(8 pi G), c3 t^3 rho = 1/(12 pi G a0)
    t = 1 / np.sqrt(8 * np.pi * G * rho * c2); return 1 / (12 * np.pi * G * rho * c3 * t ** 3) / np.sqrt(G * rho)
for c in ((1, 1), (.5, 1), (.5, 1 / 3), (.1, 1), (1, 10)): print(f"   c2 = {c[0]:.3f}, c3 = {c[1]:.3f}: kappa = {kap(*c):8.4f} (second way {direct(*c):8.4f})")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
