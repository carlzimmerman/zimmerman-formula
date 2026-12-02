"""famE / e_bde_jet.py -- shared jet algebra for the static limit of BDE11 (arXiv:1106.2538), derived in e0_bde_static.py.

Units: G M = a0 = 1 (lengths in r_M = sqrt(GM/a0)); chi = c^2 phi.  Static Lagrangian (per a0 c^4 x the action prefactor):
    L = -(eps/2)|p|^2 - (1/3)|p|^3 - (rV^4/6) l(chi; e),   e = Hess(-1/r) (the Sun's Newtonian tidal tensor),
    l = -|p|^2 (H:e) + 2 p.H.e.p - tr(H) p.e.p,   p = grad chi, H = Hess chi.
Field equation  EOM(chi) := div[(eps + |p|) p] - (rV^4/6) EL_l = 4 pi delta(x)   (spherical: r^2 chi'(eps + chi') + rV^4 chi'^2/r^2 = 1,
which is BDE11 eq. (8) in these units; checked in e0 and again in e1).
This module builds, symbolically once, EL_l and its partial derivatives with respect to p_k and H_kl, and lambdifies them.
"""
import itertools
import numpy as np
import sympy as sp

P = sp.symbols("p1:4")
_H = {}
for i in range(3):
    for j in range(i, 3):
        _H[(i, j)] = _H[(j, i)] = sp.Symbol(f"h{i+1}{j+1}")
_T3 = {}
for i, j, l in itertools.product(range(3), repeat=3):
    _T3[(i, j, l)] = sp.Symbol("t" + "".join(str(q + 1) for q in sorted((i, j, l))))
_E2 = {}
for i in range(3):
    for j in range(i, 3):
        _E2[(i, j)] = _E2[(j, i)] = sp.Symbol(f"e{i+1}{j+1}")
_E3 = {}
for i, j, l in itertools.product(range(3), repeat=3):
    _E3[(i, j, l)] = sp.Symbol("de" + "".join(str(q + 1) for q in sorted((i, j, l))))
_E4 = {}
for i, j, l, m in itertools.product(range(3), repeat=4):
    _E4[(i, j, l, m)] = sp.Symbol("dde" + "".join(str(q + 1) for q in sorted((i, j, l, m))))

HSYM = sorted({v for v in _H.values()}, key=lambda s: s.name)
E2SYM = sorted({v for v in _E2.values()}, key=lambda s: s.name)
E3SYM = sorted({v for v in _E3.values()}, key=lambda s: s.name)
E4SYM = sorted({v for v in _E4.values()}, key=lambda s: s.name)


def ell_expr(mid=2):
    Pm = sp.Matrix(P)
    Hm = sp.Matrix(3, 3, lambda i, j: _H[(i, j)])
    Em = sp.Matrix(3, 3, lambda i, j: _E2[(i, j)])
    return -(Pm.dot(Pm)) * sum(Hm[i, j] * Em[i, j] for i in range(3) for j in range(3)) \
        + mid * (Pm.T * Hm * Em * Pm)[0, 0] - Hm.trace() * (Pm.T * Em * Pm)[0, 0]


def _Dtot(expr, a):
    out = 0
    for i in range(3):
        out += sp.diff(expr, P[i]) * _H[(i, a)]
    for (i, j) in [(i, j) for i in range(3) for j in range(i, 3)]:
        out += sp.diff(expr, _H[(i, j)]) * _T3[(i, j, a)]
        out += sp.diff(expr, _E2[(i, j)]) * _E3[(i, j, a)]
    seen = set()
    for i, j, l in itertools.product(range(3), repeat=3):
        key = tuple(sorted((i, j, l)))
        if key in seen:
            continue
        seen.add(key)
        out += sp.diff(expr, _E3[(i, j, l)]) * _E4[(i, j, l, a)]
    return out


def _dH(expr, i, j):
    s_ = sp.diff(expr, _H[(i, j)])
    return s_ if i == j else s_ / 2


def el_ell(mid=2):
    ell = ell_expr(mid)
    EL = 0
    for i in range(3):
        EL += -_Dtot(sp.diff(ell, P[i]), i)
    for i in range(3):
        for j in range(3):
            EL += _Dtot(_Dtot(_dH(ell, i, j), i), j)
    EL = sp.expand(EL)
    vac = {_E2[(2, 2)]: -_E2[(0, 0)] - _E2[(1, 1)]}
    for i in range(3):
        vac[_E3[(i, 2, 2)]] = -_E3[(i, 0, 0)] - _E3[(i, 1, 1)]
    for i in range(3):
        for j in range(3):
            vac[_E4[(i, j, 2, 2)]] = -_E4[(i, j, 0, 0)] - _E4[(i, j, 1, 1)]
    EL = sp.expand(EL.subs(vac))
    assert not any(s_.name.startswith("t") for s_ in EL.free_symbols), "third derivatives left"
    return EL


class BDEJet:
    """numeric EOM pieces: EL_l, d EL_l / d p_k, principal symbol coefficients d EL_l / d H_kl (symmetric convention)."""

    def __init__(self, mid=2):
        EL = el_ell(mid)
        args = list(P) + HSYM + E2SYM + E3SYM + E4SYM
        self.args = args
        self.f_EL = sp.lambdify(args, EL, "numpy")
        self.f_dp = [sp.lambdify(args, sp.diff(EL, P[k]), "numpy") for k in range(3)]
        self.f_dH = {}
        for i in range(3):
            for j in range(i, 3):
                g = sp.diff(EL, _H[(i, j)])
                self.f_dH[(i, j)] = sp.lambdify(args, g if i == j else g / 2, "numpy")
        # tidal tensors of -1/r and their derivatives
        X = sp.symbols("x1:4", real=True)
        r = sp.sqrt(sum(v ** 2 for v in X))
        U = -1 / r
        e2 = {s_: sp.lambdify(X, sp.diff(U, *[X[int(c) - 1] for c in s_.name[1:]]), "numpy") for s_ in E2SYM}
        e3 = {s_: sp.lambdify(X, sp.diff(U, *[X[int(c) - 1] for c in s_.name[2:]]), "numpy") for s_ in E3SYM}
        e4 = {s_: sp.lambdify(X, sp.diff(U, *[X[int(c) - 1] for c in s_.name[3:]]), "numpy") for s_ in E4SYM}
        self.e2, self.e3, self.e4 = e2, e3, e4

    def _pack(self, p, H, xyz):
        x1, x2, x3 = xyz
        vals = [p[0], p[1], p[2]]
        vals += [H[int(s_.name[1]) - 1][int(s_.name[2]) - 1] for s_ in HSYM]
        vals += [self.e2[s_](x1, x2, x3) for s_ in E2SYM]
        vals += [self.e3[s_](x1, x2, x3) for s_ in E3SYM]
        vals += [self.e4[s_](x1, x2, x3) for s_ in E4SYM]
        return vals

    def el(self, p, H, xyz):
        return self.f_EL(*self._pack(p, H, xyz))

    def dEL_dp(self, p, H, xyz):
        v = self._pack(p, H, xyz)
        return np.array([np.broadcast_to(f(*v), np.shape(xyz[0])) for f in self.f_dp])

    def symbol(self, p, H, xyz):
        """A[k][l] with EL linear part A_kl d_k d_l (symmetric)."""
        v = self._pack(p, H, xyz)
        A = [[None] * 3 for _ in range(3)]
        for (i, j), f in self.f_dH.items():
            A[i][j] = A[j][i] = np.broadcast_to(f(*v), np.shape(xyz[0]))
        return A


def spherical_background(r, rV, eps=0.0):
    """isolated BDE11 solution in our units: rV^4 q^2/r^2 + r^2 q^2 + eps r^2 q = 1 (q = chi' > 0), and q'."""
    r = np.asarray(r, float)
    a = rV ** 4 / r ** 2 + r ** 2
    q = (-eps * r ** 2 + np.sqrt(eps ** 2 * r ** 4 + 4 * a)) / (2 * a)
    # implicit derivative: F(q, r) = a q^2 + eps r^2 q - 1
    da = -2 * rV ** 4 / r ** 3 + 2 * r
    dq = -(da * q ** 2 + 2 * eps * r * q) / (2 * a * q + eps * r ** 2)
    return q, dq
