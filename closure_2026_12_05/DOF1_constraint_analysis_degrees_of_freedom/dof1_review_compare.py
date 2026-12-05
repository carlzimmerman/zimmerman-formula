"""DOF1: is this lane's Schur symbol S the v3 review's (reviews/v3_constraint_algebra_2026_10_23/README.md:23-24) in
another form?  Mine: kappa^2 k.(M + c k k)^-1.k + g.(M + c k k)^-1.g, M = diag(1/m_i) (so M^-1 = diag(m_i)).
Review: [kappa^2 q + g.M^-1.g + c sum_{i<j} m_i m_j (g_i k_j - g_j k_i)^2] / (1 + c q), q = k.M^-1.k.
(The review's c = L*^2/2 in its units; its overall sign convention is the opposite.)  Information only."""
import sympy as sp
m = sp.symbols("m1:4", positive=True); kq = sp.symbols("k1:4", real=True); g = sp.symbols("g1:4", real=True)
c, kap = sp.symbols("c kappa", positive=True)
M = sp.diag(*[1 / mi for mi in m]); kv = sp.Matrix(kq); gv = sp.Matrix(g)
A = (M + c * kv * kv.T).inv()
mine = kap ** 2 * (kv.T * A * kv)[0] + (gv.T * A * gv)[0]
q = sum(m[i] * kq[i] ** 2 for i in range(3))
rev = (kap ** 2 * q + sum(m[i] * g[i] ** 2 for i in range(3))
       + c * sum(m[i] * m[j] * (g[i] * kq[j] - g[j] * kq[i]) ** 2 for i in range(3) for j in range(i + 1, 3))) / (1 + c * q)
print("residual mine - review:", sp.simplify(mine - rev))
