"""Small checks for pack P03. Runs from any folder, prints the same each time."""
import numpy as np
from math import log, sqrt, pi
from itertools import combinations, combinations_with_replacement

# T051: where is the clock rate dW/dP stationary? units a0^2/(4 pi G)
D = np.linspace(0, 0.99, 1000)
print('T051 smallest W''(D) =', round(float(np.min(1/(1-D)**2)), 4), '(at D = 0); never zero')
E = np.linspace(0.01, 5, 49901); f = E/(1+E)**2
print('T051 dW/dE is largest at E =', round(float(E[np.argmax(f)]), 3), ' W there =', round(log(2)-0.5, 5))

# T060: frozen stress at the critical coupling is a triangle of half-width 1
def mid(g, n=200000):
    x = (np.arange(n)+0.5)/n
    return float(np.mean(g(x)))
print('T060 variance of the triangle =', round(mid(lambda x: 2*(1-x)*x*x), 5), ' (1/6)')
print('T060 mean form B energy =', round(mid(lambda x: 2*(1-x)*(np.log(1+x)-x/(1+x))), 5), ' closed form 8 ln2 - 11/2 =', round(8*log(2)-5.5, 5))
print('T060 vector noise in a ball, mean square =', round(mid(lambda r: r**4*(1/r-1))/mid(lambda r: r**2*(1/r-1)), 5), ' (3/10)')
# steady state with drift u = V/D (threshold 1): coupling needed = tanh(u/2)/u
for u in (4., 1., 0.1, 0.001): print('T060 drift/diffusion', u, 'needs coupling', round(float(np.tanh(u/2)/u), 5))

# T057: y = collision rate/H on de Sitter space, dlny/dN = -4 - zeta y/2
for y0 in (1., 10., 1000.):
    y, dN = y0, 1e-4
    for i in range(20000): y += dN*y*(-4-0.3*y/2)
    print('T057 zeta 0.3, start y =', y0, ' after 2 e-folds y =', round(y, 6))

# T066: invariant symmetric forms of the 16-dim Maxwell algebra
eta = np.diag([-1., 1, 1, 1]); pairs = list(combinations(range(4), 2)); n = 16
def J(a, b):
    v = np.zeros(n)
    if a != b: v[pairs.index((min(a, b), max(a, b)))] = 1 if a < b else -1
    return v
def Z(a, b): return np.roll(J(a, b), 10)
def P(a): v = np.zeros(n); v[6+a] = 1; return v
C = np.zeros((n, n, n))
def put(i, j, v): C[i, j] += v; C[j, i] -= v
for i, (a, b) in enumerate(pairs):
    for c in range(4): put(i, 6+c, eta[b, c]*P(a)-eta[a, c]*P(b))
    for k, (c, d) in enumerate(pairs):
        for F, off in ((J, 0), (Z, 10)):
            v = eta[b, c]*F(a, d)-eta[a, c]*F(b, d)-eta[b, d]*F(a, c)+eta[a, d]*F(b, c)
            if off: put(i, off+k, v)
            else: C[i, k] += v
for k, (a, b) in enumerate(pairs): put(6+a, 6+b, Z(a, b))
jac = np.einsum('ijm,mkl->ijkl', C, C)
print('T066 Jacobi identity error', float(np.abs(jac+jac.transpose(1, 2, 0, 3)+jac.transpose(2, 0, 1, 3)).max()))
sym = list(combinations_with_replacement(range(n), 2)); rows = []
B = np.zeros((len(sym), n, n))
for s, (i, j) in enumerate(sym): B[s, i, j] = B[s, j, i] = 1
T = np.einsum('xym,smz->sxyz', C, B) + np.einsum('xzm,sym->sxyz', C, B)
u, sv, vt = np.linalg.svd(T.reshape(len(sym), -1), full_matrices=False)
null = u[:, sv < 1e-9]
G = np.einsum('sk,sij->kij', null, B)
w = np.array([0.37, 0.81, -0.53, 0.29, 0.67])[:null.shape[1]]
print('T066 number of invariant symmetric forms =', null.shape[1], '; rank of a general mixture =', int(np.linalg.matrix_rank(np.einsum('k,kij->ij', w, G), tol=1e-8)), 'of 16')

# T067: round trip of a light clock, c = H = 1
L = 1e-2
acc = 2*np.log1p(L)/(2*L)-1; tid = 2*np.arctanh(np.sin(L))/(2*L)-1
print('T067 error by acceleration / (aL) =', round(float(acc/L), 3), '; error by curvature / (HL)^2 =', round(float(tid/L**2), 4))
print('T067 q for error e: sqrt(2e/3); e = 1 gives', round(sqrt(2/3), 5))

# T075: geodetic turning per orbit, 1 - sqrt(f - r^2 Omega^2), Omega^2 = f'/(2r)
for name, f, fp in (('mass M/r = 0.01', lambda r: 1-0.02/r, lambda r: 0.02/r**2), ('constant curvature k = -1', lambda r: 1+r*r, lambda r: 2*r), ('constant curvature k = +1', lambda r: 1-r*r, lambda r: -2*r)):
    r = 0.5 if 'curv' in name else 1.
    print('T075', name, 'turning per orbit / 2 pi =', round(1-sqrt(f(r)-r*fp(r)/2), 6))

# T063: tilt of a director in a flat ball held at its edge: lowest radial modes, k x radius
def lowest(l):
    from math import sin, cos
    g = (lambda x: sin(x)/x) if l == 0 else (lambda x: sin(x)/x**2-cos(x)/x)
    a, b = 1., 5.
    for _ in range(80):
        m = (a+b)/2
        if g(a)*g(m) <= 0: b = m
        else: a = m
    return a
print('T063 lowest modes of a ball: l = 0', round(lowest(0), 4), ' l = 1', round(lowest(1), 4))
