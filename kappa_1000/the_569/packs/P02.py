"""Pack P02: the numbers that algebra alone does not show. One thread, a few seconds."""
import sympy as sp

print('T032 Gauss curvature of the Jacobi metric, uniform medium, coordinates: scale factor a, displacement q')
# units: 4 pi G = c = rho_DE = 1. t = a0^2/(4 pi G rho_DE c^2), m = charge density / rho_DE at a = 1
a, q, m, t = sp.symbols('a q m t', positive=True)
D = m*q/(a**2*sp.sqrt(t))                       # load, D = 4 pi G P/a0 with P = m q/a^2
w = -sp.log(1 - D) - D - D**2/2                # push minus its gravity (gravity takes away D^2/2)
V = a**3 + m + t*a**3*w                        # energy in a fixed piece of space
E, F = -3*a*V, m*a**2*V                        # V times kinetic metric; the volume mode is negative


def curvature(E, F, r):
    """Gauss curvature of E da^2 + F dq^2 with E F < 0 and r = sqrt(-E F)."""
    return (sp.diff(sp.diff(F, a)/r, a) + sp.diff(sp.diff(E, q)/r, q))/(2*r)


K = curvature(E, F, sp.sqrt(3*m)*a**sp.Rational(3, 2)*V)
print('  test on two-dimensional de Sitter space, should be 1:', sp.simplify(curvature(sp.Integer(-1), sp.cosh(a)**2, sp.cosh(a))))
K0 = sp.factor(sp.simplify(K.subs(a, 1).subs(q, 0)))
print('  at zero load K =', K0, '; a0 still in it:', t in K0.free_symbols)
print('  zero at m =', sp.solve(sp.numer(sp.together(K0)), m), '; for m to 0 K =', sp.limit(K0, m, 0))
f = sp.lambdify((q, m, t), K.subs(a, 1), 'math')
for mm in (0.01, 0.1, 0.39, 1.0, 3.0):
    for load in (0.07, 0.3, 0.5, 0.9):
        g = lambda x: f(load*x**0.5/mm, mm, x)
        xs = [10**(-3 + 0.05*i) for i in range(121)]
        roots = []
        for lo, hi in zip(xs, xs[1:]):
            if g(lo)*g(hi) < 0:
                s = g(lo)
                for _ in range(50):
                    mid = (lo*hi)**0.5
                    lo, hi = (mid, hi) if g(mid)*s > 0 else (lo, mid)
                roots.append(float('%.4g' % lo))
        print('  m = %-5s load = %-5s marginal t = a0^2/(4 pi G rho_DE c^2) between 0.001 and 1000: %s' % (mm, load, roots or 'none'))

print('T037 Goedel-type space: Einstein tensor from the metric')
T, x, y, z = sp.symbols('T x y z', real=True)
W0, M = sp.symbols('Omega M', positive=True)
X, R4 = [T, x, y, z], range(4)                   # (dT + (2W/M) e^(Mx) dy)^2 - e^(2Mx) dy^2 - dx^2 - dz^2
th = sp.Matrix([[1, 0, 2*W0/M*sp.exp(M*x), 0], [0, 1, 0, 0], [0, 0, sp.exp(M*x), 0], [0, 0, 0, 1]])
g = (th.T*sp.diag(1, -1, -1, -1)*th).applyfunc(sp.expand)
gi = g.inv().applyfunc(sp.simplify)
G = [[[sp.simplify(sum(gi[i, l]*(sp.diff(g[l, j], X[k]) + sp.diff(g[l, k], X[j]) - sp.diff(g[j, k], X[l])) for l in R4)/2) for k in R4] for j in R4] for i in R4]
Ric = sp.Matrix(4, 4, lambda j, k: sp.simplify(sum(sp.diff(G[i][j][k], X[i]) - sp.diff(G[i][j][i], X[k]) + sum(G[i][i][l]*G[l][j][k] - G[i][k][l]*G[l][j][i] for l in R4) for i in R4)))
S = sp.simplify(sum(gi[i, j]*Ric[i, j] for i in R4 for j in R4))
ti = th.inv()
EF = (ti.T*(Ric - g*S/2)*ti).applyfunc(sp.simplify)
print('  G_00, G_11, G_22, G_33 =', [sp.factor(EF[i, i]) for i in R4], '; rest zero:', all(EF[i, j] == 0 for i in R4 for j in R4 if i != j))

print('T033 T/t_Planck and the pull of the best clock')
c, GN, hb, HL = 2.998e8, 6.674e-11, 1.0546e-34, 1.8e-18   # HL in 1/s: dark energy alone, about 56 km/s/Mpc
N = 1/HL/(hb*GN/c**5)**0.5
print('  T/t_P = %.2g, pull/(c H_L) = (T/t_P)^(2/3) = %.2g' % (N, N**(2/3)))
print('T034 signal over noise asked for: exp(2 pi) - 1 = %.1f; with half a logarithm per wave exp(4 pi) - 1 = %.4g' % (sp.exp(2*sp.pi).evalf() - 1, sp.exp(4*sp.pi).evalf() - 1))
