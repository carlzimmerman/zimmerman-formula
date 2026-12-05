#!/usr/bin/env python3
"""H2N3 Q1 / Q3: independent algebra for H2N2's elimination and bound. Criteria FROZEN_CRITERIA.md (3a8b8fdf5b).

Own code; imports nothing from H2N1 / H2N2. Exact rationals (sympy).
 A  plane-wave 5-field matrix of V3X's L2s, built term by term from the Lagrangian (fields phi, sig, P1..P3);
    its determinant's non-zero root against Omega^2 = rho (k^2/chi - K), chi = qH/(1 + G qH) + mu^2/K.
 B  discrete elimination of (dP, dphi) on random rational instances: the stationary value of L2s at fixed
    s = -d_t sig is (1/2) s^T V^-1 s with V = A_H^-1 + G - K L^-1, A_H = D H^-1 D^T, L = D D^T.
 C  V - G >= 0 when H >= K (exact principal-minor / eigenvalue test); a counter-instance when one eigenvalue of H < K.
 D  the per-l identity for H = K M: V = K (M - 1) L^-1 + G.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json, random, sys
import sympy as sp

R = sp.Rational
out = {}
random.seed(20261204)


def rr(a=-5, b=5, den=7):
    return R(random.randint(a, b), random.randint(1, den))


# ---------------------------------------------------------------- A: plane-wave determinant from the Lagrangian terms
def part_A():
    w2 = sp.symbols("w2")
    res = []
    for trial in range(4):
        K = R(random.randint(1, 4), random.randint(1, 3))
        h = [K + R(random.randint(0, 9), random.randint(1, 4)) for _ in range(3)]
        G = R(random.randint(1, 9), random.randint(1, 5))
        rho = R(random.randint(1, 9), random.randint(1, 5))
        mu2 = R(random.randint(0, 6), random.randint(1, 3)) if trial % 2 else R(0)
        k = [rr() for _ in range(3)]
        if all(x == 0 for x in k):
            k[0] = R(1)
        w = sp.symbols("w", real=True)
        I = sp.I
        # a = (phi, sig, P1, P2, P3); plane wave exp(i(k.x - w t)): grad -> i k, d_t -> -i w
        e = sp.Matrix([1, I * w, 0, 0, 0])               # dXi1 = phi - d_t sig = phi + i w sig
        d = sp.Matrix([0, 0, I * k[0], I * k[1], I * k[2]])  # div dP
        k2 = sum(x ** 2 for x in k)
        M = sp.zeros(5, 5)

        def herm(u, v):                                   # matrix of Re(conj(u.a) (v.a)) as a^dagger M a
            return (u.conjugate() * v.T + v.conjugate() * u.T) / 2

        M[0, 0] += -k2 / (2 * K)                            # -|grad dphi|^2 / 2K
        M += -herm(e, d)                                    # -dXi1 div dP
        M[1, 1] += -rho * k2 / 2                            # -rho_tau |grad dsig|^2 / 2
        for i in range(3):
            M[2 + i, 2 + i] += -h[i] / 2                    # -dP.H.dP / 2
        M += -G * herm(d, d) / 2                            # -(G/2)(div dP)^2
        M += mu2 * herm(e, e) / (2 * K)                     # + mu^2 dXi1^2 / 2K
        det = sp.Poly(sp.expand(sp.simplify(M.det())), w)
        cs = det.all_coeffs()[::-1]                      # ascending powers of w
        even = all(sp.simplify(c) == 0 for c in cs[1::2])  # det must be even in w (real Lagrangian)
        det2 = sum(sp.simplify(c) * w2 ** (i // 2) for i, c in enumerate(cs) if i % 2 == 0)
        roots = [r for r in sp.solve(sp.Eq(det2, 0), w2) if r != 0]
        qH = sum(k[i] ** 2 / h[i] for i in range(3))
        chi = qH / (1 + G * qH) + mu2 / K
        pred = rho * (k2 / chi - K)
        ok = even and len(roots) == 1 and sp.simplify(roots[0] - pred) == 0
        res.append(dict(trial=trial, mu2=str(mu2), det_even_in_w=bool(even), roots=[str(r) for r in roots], predicted=str(pred), ok=bool(ok)))
    return res


# ---------------------------------------------------------------- B, C, D: discrete elimination on exact instances
def rand_D(n, m):
    while True:
        D = sp.Matrix(n, m, lambda i, j: rr(-3, 3, 3))
        if D.rank() == n:
            return D


def rand_spd(m, K, shift):
    B = sp.Matrix(m, m, lambda i, j: rr(-2, 2, 3))
    return K * sp.eye(m) + B * B.T + shift * sp.eye(m)


def is_psd_exact(S):
    """exact: S symmetric PSD iff every eigenvalue of the characteristic polynomial is >= 0 (real roots counted exactly)."""
    x = sp.symbols("x")
    p = sp.Poly(S.charpoly(x).as_expr(), x)
    neg = sp.Poly(p.as_expr().subs(x, -x), x)
    # number of strictly negative roots = number of positive roots of p(-x), counted by sturm on (0, oo)
    return sp.count_roots(neg, sp.Rational(1, 10 ** 30), None) == 0


def part_BCD():
    res = []
    for trial in range(6):
        n, m = 3, 5
        K = R(random.randint(1, 3), random.randint(1, 2))
        D = rand_D(n, m)
        Hm = rand_spd(m, K, R(0))                           # H >= K by construction
        G = sp.diag(*[R(random.randint(1, 9), random.randint(1, 9)) for _ in range(n)])
        s = sp.Matrix(sp.symbols(f"s0:{n}"))
        phi = sp.Matrix(sp.symbols(f"f0:{n}")); P = sp.Matrix(sp.symbols(f"p0:{m}"))
        Lm = D * D.T
        L2 = (-(phi.T * Lm * phi)[0] / (2 * K) - ((phi + s).T * D * P)[0] - (P.T * Hm * P)[0] / 2
              - ((D * P).T * G * (D * P))[0] / 2)
        vars_ = list(phi) + list(P)
        sol = sp.solve([sp.diff(L2, v) for v in vars_], vars_, dict=True)[0]
        val = sp.expand(L2.subs(sol))
        AH = D * Hm.inv() * D.T
        V = AH.inv() + G - K * Lm.inv()
        target = sp.expand((s.T * V.inv() * s)[0] / 2)
        okB = sp.simplify(val - target) == 0
        okC = is_psd_exact(V - G)
        # twin: lower one eigen-direction of H below K
        Hbad = sp.diag(*([K / 4] + [K] * (m - 1)))         # SPD, one eigenvalue K/4 < K: I4 violated
        AHb = D * Hbad.inv() * D.T
        Vb = AHb.inv() + G - K * Lm.inv()
        twin_psd = is_psd_exact(Vb - G)
        # D: per-l identity for H = K M I
        Mc = R(7, 5)
        AHm = D * (K * Mc * sp.eye(m)).inv() * D.T
        okD = sp.simplify(AHm.inv() + G - K * Lm.inv() - (K * (Mc - 1) * Lm.inv() + G)) == sp.zeros(n, n)
        res.append(dict(trial=trial, B_elimination=bool(okB), C_V_minus_G_psd=bool(okC),
                        twin_H_lt_K_V_minus_G_psd=bool(twin_psd), D_perl_identity=bool(okD)))
    return res


if __name__ == "__main__":
    out["A_plane_wave"] = part_A()
    out["BCD_discrete"] = part_BCD()
    a_ok = all(r["ok"] for r in out["A_plane_wave"])
    b_ok = all(r["B_elimination"] for r in out["BCD_discrete"])
    c_ok = all(r["C_V_minus_G_psd"] for r in out["BCD_discrete"])
    d_ok = all(r["D_perl_identity"] for r in out["BCD_discrete"])
    twin_bites = sum(1 for r in out["BCD_discrete"] if not r["twin_H_lt_K_V_minus_G_psd"])
    out["summary"] = dict(A=a_ok, B=b_ok, C=c_ok, D=d_ok, twin_bites_in=twin_bites, twin_cases=len(out["BCD_discrete"]))
    for r in out["A_plane_wave"]:
        print("A", r)
    for r in out["BCD_discrete"]:
        print("BCD", r)
    print("SUMMARY", out["summary"])
    json.dump(out, open(sys.argv[1] if len(sys.argv) > 1 else "h2n3_algebra.json", "w"), indent=1)
