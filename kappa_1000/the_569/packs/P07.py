"""Programs behind some rows of pack P07. Plain Python, same output each time."""
from math import *
def simpson(f, a, b, n=20000):
    h = (b - a) / n
    return h / 3 * (f(a) + f(b) + sum((4 if i % 2 else 2) * f(a + i * h) for i in range(1, n)))
W = lambda D: -log(1 - D) - D            # push energy over a0^2/(4 pi G)

print('T151 drop: least of l^(2/3) + Delta (1-l)^2, d=3')
d = 3; Dc = (1 / d) * ((d + 1) / 2) ** ((d + 1) / d); lc = 2 / (d + 1)
print('  Delta_c %.6f  share %.4f  balance with no drop %.2e' % (Dc, lc, lc ** (2 / 3) + Dc * (1 - lc) ** 2 - Dc))

print('T154 running vacuum term against m^4/lambda (one real scalar, one loop)')
def flow(L0, steps=200000, tend=-2000.0):
    k = 16 * pi ** 2; lam, m2, V = 1.0, 1.0, L0; h = tend / steps
    f = lambda y: (3 * y[0] ** 2 / k, y[0] * y[1] / k, y[1] ** 2 / (2 * k))
    y = (lam, m2, V)
    for _ in range(steps):
        a = f(y); b = f(tuple(u + h / 2 * v for u, v in zip(y, a)))
        y = tuple(u + h * v for u, v in zip(y, b))
    return y
a, b = flow(-0.5), flow(-0.5 + 1.0)
print('  started on the ray, V lam/m^4 = %.5f; started 1.0 higher the difference in V is still %.6f' % (a[2] * a[0] / a[1] ** 2, b[2] - a[2]))

print('T159 Potts: latent heat (Baxter), correlation length (Buffenoir-Wallon), tension 1/(2 xi)')
def potts(q):
    th = acosh(sqrt(q) / 2); L = 2 * (1 + 1 / sqrt(q)) * tanh(th / 2)
    for n in range(1, 3000): L *= tanh(n * th) ** 2
    v = log(0.5 * (sqrt(sqrt(q) + 2) + sqrt(sqrt(q) - 2))); s = 0
    for n in range(200):
        z = (n + 0.5) * pi ** 2 / (2 * v)
        if z > 300: break
        w = 1 / (sqrt(2) * cosh(z)); s += log((1 + w) / (1 - w))
    return L, s
for q in (5, 6, 10):
    L, s = potts(q)
    for c in (4,):
        xi = 1 / (c * s)
    beta = log(1 + sqrt(q)); sig = 1 / (2 * xi) / beta
    print('  q=%d latent heat %.6f  xi %.6f  tension/J %.6e  kappa/sqrt(x) = %.6g' % (q, L, xi, sig, 2 * pi * sig / sqrt(L)))

print('T167 Turing test: growth rates for equal spreading, f=1 g=-2 cross -3 (stable mixture)')
def top(k2, d):
    A, Dd, bc = 1 - k2, -2 - d * k2, -3.0
    t, det = A + Dd, A * Dd - bc
    q = t * t - 4 * det
    return (t + (sqrt(q) if q > 0 else 0)) / 2
for d in (1, 30): print('  ratio %d: largest growth over k %.4f' % (d, max(top(i * 0.01, d) for i in range(1, 1000))))

print('T173 push energy round a point mass; r in units of sqrt(GM/a0)')
def g(r):
    n = 1 / r ** 2; return n / 2 + sqrt(n * n / 4 + n)
w = lambda r: 0.0 if r == 0 else (log(1 + g(r)) - g(r) / (1 + g(r))) * r * r
def share(R): return 3 * simpson(w, 0, R) / R ** 3
for R in (0.3, 1.0, 3.0): print('  within %.1f: mean W = %.6f a0^2/(4 pi G)  kappa %.5f' % (R, share(R), sqrt(4 * pi / share(R))))
print('  total work grows as r: ', ['%.3f' % simpson(w, 0, R) for R in (1, 10, 100)])

print('T175 best restart')
lo, hi = 1.0, 2.0
for _ in range(80):
    m = (lo + hi) / 2
    if m / 2 - 1 + exp(-m) > 0: hi = m
    else: lo = m
z = lo; q = 3 * (4 - 2 * z) / z ** 2
print('  z %.10f  drift at the start (D/b) %.6f  q %.6f  kappa %.6f' % (z, 4 - 2 * z, q, q * sqrt(8 * pi / 3)))
print('  drift at distance e b from the target, times b/D:', ['%.3g: %.4g' % (e, 2 * z / (exp(z * e) - 1)) for e in (1, .1, .01, .001)])
