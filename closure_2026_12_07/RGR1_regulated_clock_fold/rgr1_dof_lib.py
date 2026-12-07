"""RGR1 copy of DOF1's library (closure_2026_12_05/DOF1_constraint_analysis_degrees_of_freedom/dof1_lib.py at 6e392b3abc),
byte-identical except: this header, and the block marked RGR1 in build_L (options c2, c1, et: the regulators and a twin).
Criteria RGR1_CRITERIA.md (282acda9b1). Adopts nothing.
---- original docstring follows ----
DOF1 library: unitary-gauge (tau = t) quadratic Lagrangians per Fourier mode, a linear Dirac-Bergmann algorithm,
and the gauge-fixed determinant route.  Own code (criteria cc33dcff9c).  Information only; adopts nothing.

Conventions: c = 1, K = 4 pi G.  ADM: N lapse, N^i shift, h_ij leaf metric, n_m = (-N, 0, 0, 0).  Perturbations depend on
(t, z) only (k along z); real doubling u = a(t) cos kz + b(t) sin kz; the Lagrangian is averaged over z.
"""
import sympy as sp

t, x, y, z = sp.symbols("t x y z", real=True)
X4 = [t, x, y, z]
eps = sp.Symbol("epsilon")
kk = sp.Symbol("k", positive=True)

FIELDS_ALL = ["n", "s1", "s2", "s3", "H11", "H12", "H13", "H22", "H23", "H33", "p1", "p2", "p3", "pp", "lm", "phi"]


class Jet:
    """Plane-wave jets: field f -> eps*(a_f cos kz + b_f sin kz); a_f, b_f symbols; their t-derivatives ad_f, bd_f."""
    def __init__(self):
        self.used, self.vals, self.vels = [], [], []

    def F(self, name):
        a, b = sp.Symbol("a_" + name), sp.Symbol("b_" + name)
        if name not in self.used:
            self.used.append(name); self.vals += [a, b]
            self.vels += [sp.Symbol("ad_" + name), sp.Symbol("bd_" + name)]
        return eps * (a * sp.cos(kk * z) + b * sp.sin(kk * z))

    def d(self, e, c):
        if c == 0:
            for v in self.vels:
                assert not e.has(v), "second time derivative"
            return sum(sp.diff(e, q) * v for q, v in zip(self.vals, self.vels))
        if c == 3:
            return sp.diff(e, z)
        return sp.Integer(0)


def tr2(e):
    e = sp.expand(e)
    return sum(e.coeff(eps, i) * eps ** i for i in range(3))


def build_L(opts):
    """Quadratic-order (in eps) Lagrangian density, all products truncated at eps^2.
    opts: model in {'formB','GR','khrono'}; form 'U'/'S'; mu2 (signed mu_K^2), g2 (F''), Kc, N0, lam_on, eta, scalar,
    alpha, beta, lamh, projectable, Lam."""
    Kc = opts.get("Kc", sp.Rational(1, 2))
    model = opts.get("model", "formB")
    N0 = sp.sympify(opts.get("N0", 1))
    J = Jet()
    d = J.d
    T = tr2
    npert = 0 if opts.get("projectable") else J.F("n")
    N = N0 + npert
    iN = T(1 / N0 - npert / N0 ** 2 + npert ** 2 / N0 ** 3)
    lnN = T(sp.log(N0) + npert / N0 - npert ** 2 / (2 * N0 ** 2))
    Nsh = [J.F("s1"), J.F("s2"), J.F("s3")]
    Hn = {(0, 0): "H11", (0, 1): "H12", (0, 2): "H13", (1, 1): "H22", (1, 2): "H23", (2, 2): "H33"}
    Hf = {key: J.F(v) for key, v in Hn.items()}
    H = sp.Matrix(3, 3, lambda i, j: Hf[(min(i, j), max(i, j))])
    h = sp.eye(3) + H
    hinv = (sp.eye(3) - H + H * H).applyfunc(T)
    sqh = T(1 + H.trace() / 2 + H.trace() ** 2 / 8 - (H * H).trace() / 4)
    sp3 = [1, 2, 3]
    dh = [[[d(h[i, j], sp3[c]) for c in range(3)] for j in range(3)] for i in range(3)]
    Gam = [[[T(sum(hinv[q, l] * (dh[j][l][i] + dh[i][l][j] - dh[i][j][l]) for l in range(3)) / 2)
             for j in range(3)] for i in range(3)] for q in range(3)]
    Ric = sp.zeros(3, 3)
    for i in range(3):
        for j in range(3):
            Ric[i, j] = T(sum(d(Gam[q][i][j], sp3[q]) for q in range(3)) - sum(d(Gam[q][i][q], sp3[j]) for q in range(3))
                          + sum(Gam[q][q][l] * Gam[l][i][j] for q in range(3) for l in range(3))
                          - sum(Gam[q][j][l] * Gam[l][i][q] for q in range(3) for l in range(3)))
    R3 = T(sum(hinv[i, j] * Ric[i, j] for i in range(3) for j in range(3)))
    Nlow = [T(sum(h[i, j] * Nsh[j] for j in range(3))) for i in range(3)]
    DN = [[T(d(Nlow[j], sp3[i]) - sum(Gam[q][i][j] * Nlow[q] for q in range(3))) for j in range(3)] for i in range(3)]
    Kij = sp.Matrix(3, 3, lambda i, j: T((d(h[i, j], 0) - DN[i][j] - DN[j][i]) * iN / 2))
    Kup = (hinv * Kij * hinv).applyfunc(T)
    KK = T(sum(Kij[i, j] * Kup[i, j] for i in range(3) for j in range(3)))
    Ktr = T(sum(hinv[i, j] * Kij[i, j] for i in range(3) for j in range(3)))
    sqg = T(N * sqh)
    Lam = opts.get("Lam", 0)
    if model == "khrono":
        al, be, lh = opts["alpha"], opts["beta"], opts["lamh"]
        a_i = [T(d(lnN, sp3[i])) for i in range(3)]
        a2 = T(sum(hinv[i, j] * a_i[i] * a_i[j] for i in range(3) for j in range(3)))
        L = T(sqg * (R3 + (1 - be) * KK - (1 + lh) * Ktr ** 2 + al * a2 - 2 * Lam) / (4 * Kc))
    else:
        L = T(sqg * (R3 + KK - Ktr ** 2 - 2 * Lam) / (4 * Kc))
    iN2 = T(iN ** 2)
    ginv = sp.zeros(4, 4)
    ginv[0, 0] = -iN2
    for i in range(3):
        ginv[0, i + 1] = ginv[i + 1, 0] = T(Nsh[i] * iN2)
        for j in range(3):
            ginv[i + 1, j + 1] = T(hinv[i, j] - Nsh[i] * Nsh[j] * iN2)
    if opts.get("scalar"):
        ph = J.F("phi")
        dph = [d(ph, m) for m in range(4)]
        L += T(-sqg * sum(ginv[m, q] * dph[m] * dph[q] for m in range(4) for q in range(4)) / 2)
    if model == "formB":
        mu2 = opts.get("mu2", 0); g2 = opts.get("g2", 0); form = opts.get("form", "U")
        Pi_ = [J.F("p1"), J.F("p2"), J.F("p3")]
        Pp = J.F("pp")
        Pl = [T(N * Pp + sum(Nsh[i] * Pi_[i] for i in range(3)))] + Pi_
        Pu = [T(sum(ginv[m, q] * Pl[q] for q in range(4))) for m in range(4)]
        dl = [T(-d(lnN, m)) for m in range(4)]
        # 1/sqrt(h) to second order: 1 - trH/2 + (trH)^2/8 + tr(H^2)/4
        isqh = T(1 - H.trace() / 2 + H.trace() ** 2 / 8 + (H * H).trace() / 4)
        isqg = T(iN * isqh)
        divP = T(isqg * sum(d(T(sqg * Pu[m]), m) for m in range(4)))
        Pdl = T(sum(Pu[m] * dl[m] for m in range(4)))
        if form == "U":
            coup, Pi = -Pdl, T(divP + Pdl)
        else:
            nl = [-N, 0, 0, 0]
            nu = [T(sum(ginv[m, q] * nl[q] for q in range(4))) for m in range(4)]
            A = [T(-sum((sp.KroneckerDelta(m, q) + nl[m] * nu[q]) * dl[q] for q in range(4))) for m in range(4)]
            PA = T(sum(Pu[m] * A[m] for m in range(4)))
            coup, Pi = PA, T(divP - PA)
        P2 = T(sum(Pu[m] * Pl[m] for m in range(4)))
        W = Kc * P2 / 2
        L += T(sqg * (mu2 * T((iN - 1) ** 2) / (2 * Kc) + coup - W - g2 * T(Pi ** 2) / 2))
        if opts.get("lam_on", True):
            L += T(sqg * J.F("lm") * Pp)
        if opts.get("eta"):
            dP = [d(Pi_[i], 0) for i in range(3)]
            L += T(sqg * opts["eta"] * sum(hinv[i, j] * dP[i] * dP[j] for i in range(3) for j in range(3)) * iN2 / 2)
    # ---- RGR1 block: regulators (quadratic order; a_i = d_i ln N is first order, so (d_i a_i)^2 needs no Gamma terms)
    if opts.get("c2") is not None:
        a_r = [T(d(lnN, sp3[i])) for i in range(3)]
        diva = T(sum(d(a_r[i], sp3[i]) for i in range(3)))
        L += T(sqg * opts["c2"] * T(diva ** 2) / (4 * Kc))            # + e2 (div a)^2 / (4K)
    if opts.get("c1") is not None:
        L += T(-sqg * opts["c1"] * T(Ktr ** 2) / (4 * Kc))            # - e1 K^2 / (4K): the lambda shift (X14 C1)
    if opts.get("et") is not None:
        L += T(sqg * opts["et"] * T(d(lnN, 0) ** 2) / (4 * Kc))       # twin: a lapse velocity
    # ---- end RGR1 block
    L2 = sp.expand(L).coeff(eps, 2)
    Lavg = sp.expand((L2.subs(z, 0) + L2.subs(z, sp.pi / (2 * kk))) / 2)
    return J.vals, J.vels, Lavg


def matrices(qs, qds, L2, subs=None):
    subs = subs or {}
    L2 = L2.subs(subs)
    M = sp.Matrix(len(qs), len(qs), lambda i, j: sp.diff(L2, qds[i], qds[j]))
    C = sp.Matrix(len(qs), len(qs), lambda i, j: sp.diff(L2, qds[i], qs[j]))
    V = -sp.Matrix(len(qs), len(qs), lambda i, j: sp.diff(L2, qs[i], qs[j]))
    return M, C, V


def _rowspace_reduce(rows, r):
    """True if r is in the row space of rows (list of 1xm Matrices)."""
    if not rows:
        return r.is_zero_matrix
    A = sp.Matrix.vstack(*rows)
    return A.rank() == sp.Matrix.vstack(A, r).rank()


def dirac(M, C, V, max_iter=12):
    """Linear Dirac-Bergmann for L = 1/2 qd.M.qd + qd.C.q - 1/2 q.V.q.  Exact arithmetic (numbers only).
    Returns dict with n, primary, all constraints, FC, SC, dof (not divided by doubling), stages."""
    n = M.shape[0]
    Mp = M.pinv() if M.rank() > 0 else sp.zeros(n, n)
    U = M.nullspace()
    I = sp.eye(n)
    Z = sp.zeros(n, n)
    J = sp.Matrix(sp.BlockMatrix([[Z, I], [-I, Z]]))
    # z = (q, p); p - C q = [-C, I] z
    Pm = sp.Matrix.hstack(-C, I)
    Hmat = Pm.T * Mp * Pm + sp.Matrix(sp.BlockMatrix([[V, Z], [Z, Z]]))      # H = 1/2 z.Hmat.z
    prim = [ (u.T * Pm) for u in U ]
    rows = []
    for r in prim:
        if not _rowspace_reduce(rows, r):
            rows.append(r)
    Phi1 = sp.Matrix.vstack(*prim) if prim else sp.zeros(0, 2 * n)
    stages = [len(rows)]
    for _ in range(max_iter):
        Phi = sp.Matrix.vstack(*rows) if rows else sp.zeros(0, 2 * n)
        G = Phi * J * Phi1.T if prim else sp.zeros(Phi.shape[0], 0)
        Wl = (G.T).nullspace() if G.shape[1] > 0 else [sp.eye(Phi.shape[0])[:, i] for i in range(Phi.shape[0])]
        new = []
        for w in Wl:
            cand = w.T * Phi * J * Hmat
            cand = cand.applyfunc(sp.nsimplify) if False else cand
            if cand.is_zero_matrix:
                continue
            if not _rowspace_reduce(rows + new, cand):
                new.append(cand)
        if not new:
            break
        rows += new
        stages.append(len(new))
    Phi = sp.Matrix.vstack(*rows) if rows else sp.zeros(0, 2 * n)
    m = Phi.rank() if rows else 0
    SC = (Phi * J * Phi.T).rank() if rows else 0
    FC = m - SC
    dof2 = sp.Rational(2 * n - m - FC, 2)
    return {"n": n, "primary": len(prim), "constraints": m, "FC": FC, "SC": SC, "dof_doubled": dof2,
            "stages": stages}


def det_route(M, C, V, qs, drop):
    """Gauge-fixed determinant: remove variables whose names (without a_/b_ prefix) are in drop."""
    w = sp.Symbol("omega")
    keep = [i for i, q in enumerate(qs) if q.name.split("_", 1)[1] not in drop]
    Mk, Ck, Vk = M.extract(keep, keep), C.extract(keep, keep), V.extract(keep, keep)
    E = -w ** 2 * Mk - sp.I * w * (Ck - Ck.T) + Vk
    D = sp.factor(sp.expand(E.det(method="berkowitz")))
    deg = sp.degree(sp.expand(D), w) if D != 0 else -1
    return D, deg
