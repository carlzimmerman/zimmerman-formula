"""TWA1 shared geometry helpers (sympy): Christoffel symbols, Riemann, Ricci, Weyl, and the frozen step s(u).

Used by twa1_d*.py. Adopts nothing. kappa = 1/2 and 5.41 FITTED.
"""
import sympy as sp


def christoffel(g, X):
    n = len(X)
    gi = sp.simplify(g.inv())
    G = [[[0] * n for _ in range(n)] for _ in range(n)]
    for a in range(n):
        for b in range(n):
            for c in range(n):
                G[a][b][c] = sp.simplify(sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b])
                                                         - sp.diff(g[b, c], X[d])) for d in range(n)) / 2)
    return G


def riemann_down(g, X, simp=sp.simplify):
    """R_abcd (all indices down), convention R^a_bcd = d_c G^a_bd - d_d G^a_bc + G^a_ce G^e_bd - G^a_de G^e_bc."""
    n = len(X)
    G = christoffel(g, X)
    Rup = [[[[0] * n for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for d in range(n):
                    if c >= d:
                        continue
                    v = (sp.diff(G[a][b][d], X[c]) - sp.diff(G[a][b][c], X[d])
                         + sum(G[a][c][e] * G[e][b][d] - G[a][d][e] * G[e][b][c] for e in range(n)))
                    Rup[a][b][c][d] = v
                    Rup[a][b][d][c] = -v
    R = [[[[0] * n for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for d in range(n):
                    R[a][b][c][d] = simp(sum(g[a, e] * Rup[e][b][c][d] for e in range(n)))
    return R


def ricci(R, g):
    n = g.shape[0]
    gi = g.inv()
    return sp.Matrix(n, n, lambda b, d: sp.simplify(sum(gi[a, c] * R[a][b][c][d] for a in range(n) for c in range(n))))


def weyl_down(R, g, simp=sp.simplify):
    n = g.shape[0]
    gi = g.inv()
    Ric = ricci(R, g)
    Rs = sp.simplify(sum(gi[a, b] * Ric[a, b] for a in range(n) for b in range(n)))
    C = [[[[0] * n for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for d in range(n):
                    v = (R[a][b][c][d]
                         - (g[a, c] * Ric[b, d] - g[a, d] * Ric[b, c] - g[b, c] * Ric[a, d] + g[b, d] * Ric[a, c]) / (n - 2)
                         + Rs * (g[a, c] * g[b, d] - g[a, d] * g[b, c]) / ((n - 1) * (n - 2)))
                    C[a][b][c][d] = simp(v)
    return C


def full_contract(T, g):
    """T_abcd T^abcd."""
    n = g.shape[0]
    gi = g.inv()
    tot = 0
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for d in range(n):
                    if T[a][b][c][d] == 0:
                        continue
                    for e in range(n):
                        for f in range(n):
                            for h in range(n):
                                for k in range(n):
                                    if gi[a, e] == 0 or gi[b, f] == 0 or gi[c, h] == 0 or gi[d, k] == 0:
                                        continue
                                    tot += T[a][b][c][d] * gi[a, e] * gi[b, f] * gi[c, h] * gi[d, k] * T[e][f][h][k]
    return sp.simplify(tot)


# ---- the frozen one-sided step (criteria section 3) ----
u = sp.symbols('u', real=True)


def f_bump(t):
    return sp.Piecewise((sp.exp(-1 / t), t > 0), (0, True))


def s_open(uu):
    """s on the open transition interval 0 < u < 1 (where both exponentials are active)."""
    return sp.exp(-1 / (1 - uu)) / (sp.exp(-1 / (1 - uu)) + sp.exp(-1 / uu))


def s_num(x):
    import math
    if x <= 0:
        return 1.0
    if x >= 1:
        return 0.0
    a = math.exp(-1.0 / (1.0 - x)); b = math.exp(-1.0 / x)
    return a / (a + b)
