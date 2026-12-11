"""V4K2 sympy checks (criteria D1, D5): spatial Ricci of the held clock's slices around a point mass, the tidal
invariant T, the second-variation coefficient of W(T), and the largest TT projection f.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41, L* FITTED.
Run: python3 v4k2_sympy.py > v4k2_sympy.out"""
import sympy as sp
import itertools

x, y, z = sp.symbols("x y z", real=True)
m, eps = sp.symbols("m epsilon", positive=True)          # m = G M / c^2
X = [x, y, z]
r = sp.sqrt(x**2 + y**2 + z**2)

# D1: exact isotropic spatial metric of Schwarzschild, (1 + m/(2r))^4 delta_ij, expanded to first order in m
psi = sp.Function("psi")
g = sp.eye(3) * (1 + eps * m / (2 * r))**4
ginv = g.inv()
def Gam(a, b, c):
    return sum(ginv[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d])) for d in range(3)) / 2
G3 = [[[sp.simplify(sp.series(Gam(a, b, c), eps, 0, 2).removeO()) for c in range(3)] for b in range(3)] for a in range(3)]
def Ric(b, c):
    s = 0
    for a in range(3):
        s += sp.diff(G3[a][b][c], X[a]) - sp.diff(G3[a][b][a], X[c])
    return sp.series(s, eps, 0, 2).removeO()          # quadratic Gamma terms are O(eps^2)
R = sp.Matrix(3, 3, lambda b, c: sp.simplify(Ric(b, c)))
# expected: -(d_i d_j psi) - delta lap psi with psi = eps m / r; lap(1/r) = 0 off origin
psiv = eps * m / r
expect = sp.Matrix(3, 3, lambda i, j: -sp.diff(psiv, X[i], X[j]))
print("D1 (3)R_ij - (-d_i d_j psi), psi = m/r, simplified:", sp.simplify(R - expect) == sp.zeros(3, 3))
T6 = sp.simplify(sum(R[i, j]**2 for i in range(3) for j in range(3)))
print("D1 sum R_ij^2 =", sp.factor(T6), "; equals 6 m^2 eps^2 / r^6:", sp.simplify(T6 - 6 * eps**2 * m**2 / r**6) == 0)
print("D1 so T = (c^4/6) sum R^2 = (G M / r^3)^2 exactly at linear order")

# D5: second-variation coefficient of W(T) = 1/(1 + T/V^2)
T, V, f = sp.symbols("T V f", positive=True)
W = 1 / (1 + T / V**2)
W1, W2 = sp.diff(W, T), sp.diff(W, T, 2)
tau = T / V**2
lhs = sp.simplify(W1 + 2 * f * T * W2)
rhs = (4 * f * tau / (1 + tau) - 1) / (V**2 * (1 + tau)**2)
print("D5 W' =", sp.simplify(W1), "; W'' =", sp.simplify(W2))
print("D5 identity W' + 2 f T W'' == (4 f tau/(1+tau) - 1)/(V^2 (1+tau)^2):", sp.simplify(lhs - rhs) == 0)

# largest TT projection f of Rbar = diag(2,-1,-1) (n along x) over k directions and TT polarisations
import numpy as np
Rb = np.diag([2.0, -1.0, -1.0]); Rb /= np.linalg.norm(Rb)
best = (0, None)
for th in np.linspace(0, np.pi / 2, 181):
    k = np.array([np.cos(th), np.sin(th), 0.0])
    a = np.array([-np.sin(th), np.cos(th), 0.0]); b = np.array([0.0, 0.0, 1.0])
    ep = (np.outer(a, a) - np.outer(b, b)) / np.sqrt(2); ex = (np.outer(a, b) + np.outer(b, a)) / np.sqrt(2)
    p, q = np.sum(Rb * ep), np.sum(Rb * ex)
    fmax = p * p + q * q                               # max over unit combinations of the two TT modes
    if fmax > best[0]:
        best = (fmax, np.degrees(th))
print(f"D5 max TT projection f over k-angle to n: {best[0]:.6f} at angle {best[1]:.1f} deg (hand value 3/4 at 90 deg)")
print("D5 instability where tau (4 f - 1) > 1: tau > 1/2 -> r < 2^(1/6) r_V =", float(2 ** (1 / 6)), "r_V")
