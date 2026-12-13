#!/usr/bin/env python3
"""QW4_ELV1_CENTER M-a exploration: Morawetz bulk for the galaxy medium (search instrument, NOT a proof).

Carl's decision (2026-12-11). Information only: adopts nothing, changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled (neither footing enters: the statements are
parameter-free in a0).

The record's `bulkG` (ELV1.IdentityG5) for a medium G, multiplier M = a.grad psi + b psi:

  bulkG = A(div a/2 - b) psi_t^2
        + sum_jk (G grad psi)_j d_j a_k d_k psi
        + (b - div a/2) Q
        - (1/2) sum_k a_k (d_k G . grad psi . grad psi)
        - (1/2) div(G grad b) psi^2,      Q = G grad psi . grad psi.

For G = p Id + q xhat (x) xhat (the form C-a exhibits for the record's `galG`), and the radial
multiplier a_k = alpha(r) x_k, b = beta(r), the bulk reduces to a quadratic form in the jet
invariants (psi_t, |grad psi|^2, u^2 = (xhat . grad psi)^2, psi^2):

  bulk = C_t psi_t^2 + C_1 |grad psi|^2 + C_2 u^2 + C_0 psi^2

with (r = |x|, alpha' = d alpha/dr, p' = dp/dr, q' = dq/dr)

  C_t = A[(3 alpha + r alpha')/2 - beta]
  C_1 = p[beta - (alpha + r alpha')/2] - (1/2) alpha r p'
  C_2 = q[beta - (alpha + r alpha')/2] + alpha' r (p + q) - (1/2) alpha r q'
  C_0 = -(1/2)[d_r((p+q) beta') + 2 (p+q) beta'/r].

Since 0 <= u^2 <= |grad psi|^2, the bulk is >= 0 for all jets at a point iff
  C_t >= 0, C_0 >= 0, C_1 >= 0, C_1 + C_2 >= 0.

Part 1 checks the formula against a direct numerical evaluation of bulkG (explicit polynomial psi,
finite-difference d_k G). Part 2 sweeps families. Part 3 prints the structural sign. Part 4 looks
for an explicit jet at an explicit point where a family's bulk is negative. Every row prints the
hypothesis set it depends on (a0, k, R0, R, r; A = 3/2 throughout).
"""
import numpy as np


def medium(a0, k, R0, r):
    g = k * r / (R0 ** 2 + r ** 2)
    p = g / (a0 + g)
    q = a0 * g / (a0 + g) ** 2
    return p, q


def medium_d(a0, k, R0, r, h=1e-6):
    p0, q0 = medium(a0, k, R0, r)
    pp = (medium(a0, k, R0, r + h)[0] - medium(a0, k, R0, r - h)[0]) / (2 * h)
    qp = (medium(a0, k, R0, r + h)[1] - medium(a0, k, R0, r - h)[1]) / (2 * h)
    return p0, q0, pp, qp


def coeffs(alpha_f, beta_f, a0, k, R0, r, A=1.5, h=1e-6):
    """C_t, C_1, C_2, C_0 at r; alpha_f/beta_f are callables of (r, R)."""
    p, q, pp, qp = medium_d(a0, k, R0, r)
    al = alpha_f(r)
    be = beta_f(r)
    al_p = (alpha_f(r + h) - alpha_f(r - h)) / (2 * h)
    be_p = (beta_f(r + h) - beta_f(r - h)) / (2 * h)
    be_pp = (beta_f(r + h) - 2 * be + beta_f(r - h)) / h ** 2
    Ct = A * ((3 * al + r * al_p) / 2 - be)
    C1 = p * (be - (al + r * al_p) / 2) - 0.5 * al * r * pp
    C2 = q * (be - (al + r * al_p) / 2) + al_p * r * (p + q) - 0.5 * al * r * qp
    spq = p + q
    spq_p = pp + qp
    C0 = -0.5 * ((spq_p * be_p + spq * be_pp) + 2 * spq * be_p / r)
    return Ct, C1, C2, C0


def coeffs_exact(alpha, beta, a0v, kv, R0v, Rv, A=1.5):
    """sympy version, exact, used for the witness rows."""
    import sympy as sp
    r = sp.symbols('r', positive=True)
    g = kv * r / (R0v ** 2 + r ** 2)
    p = g / (a0v + g)
    q = a0v * g / (a0v + g) ** 2
    al = alpha.subs(sp.Symbol('R'), Rv)
    be = beta.subs(sp.Symbol('R'), Rv)
    ap = sp.diff(al, r)
    Ct = sp.simplify(A * ((3 * al + r * ap) / 2 - be))
    C1 = sp.simplify(p * (be - (al + r * ap) / 2) - al * r * sp.diff(p, r) / 2)
    C2 = sp.simplify(q * (be - (al + r * ap) / 2) + ap * r * (p + q) - al * r * sp.diff(q, r) / 2)
    C0 = sp.simplify(-(sp.diff((p + q) * sp.diff(be, r), r) + 2 * (p + q) * sp.diff(be, r) / r) / 2)
    return Ct, C1, C2, C0


# ---------- part 1: formula check against a direct bulkG evaluation ----------
def direct_bulk(alpha_f, beta_f, a0, k, R0, x, t0, A=1.5, h=1e-5):
    """bulkG evaluated directly at the point x for an explicit polynomial psi.

    psi(t,x) = t^2/3 + t(x0+2x1) + x0^2/2 + x0 x1 + 3x1^2/4 + x2/5 + 1/7.
    d_k G by central differences of the exact G; everything else analytic.
    """
    x = np.array(x, dtype=float)
    r = float(np.linalg.norm(x))
    p, q = medium(a0, k, R0, r)

    def G(xx):
        rr = float(np.linalg.norm(xx))
        pp, qq = medium(a0, k, R0, rr)
        M = np.zeros((3, 3))
        for i in range(3):
            for j in range(3):
                M[i, j] = pp * (1.0 if i == j else 0.0) + qq * xx[i] * xx[j] / rr ** 2
        return M

    Gm = G(x)
    # jets of psi (analytic)
    psit = 2 * t0 / 3 + (x[0] + 2 * x[1])
    grad = np.array([x[0] + x[1] + t0, t0 + x[0] + 1.5 * x[1], 0.2])
    psi = (t0 ** 2 / 3 + t0 * (x[0] + 2 * x[1]) + x[0] ** 2 / 2 + x[0] * x[1]
           + 0.75 * x[1] ** 2 + x[2] / 5 + 1.0 / 7)
    Gg = Gm @ grad
    Q = float(grad @ Gm @ grad)
    al = alpha_f(r)
    be = beta_f(r)
    a = al * x
    # div a = 3 al + r al'
    al_p = (alpha_f(r + h) - alpha_f(r - h)) / (2 * h)
    diva = 3 * al + r * al_p
    # d_j a_k = al delta + al' x_j x_k / r
    term1 = A * (diva / 2 - be) * psit ** 2
    term2 = 0.0
    for j in range(3):
        for kk in range(3):
            dja = (al if j == kk else 0.0) + al_p * x[j] * x[kk] / r
            term2 += Gg[j] * dja * grad[kk]
    term3 = (be - diva / 2) * Q
    # sum_k a_k d_k G_ij grad_i grad_j
    term4 = 0.0
    for kk in range(3):
        ep = np.zeros(3); ep[kk] = h
        dG = (G(x + ep) - G(x - ep)) / (2 * h)
        term4 += a[kk] * float(grad @ dG @ grad)
    term4 = -0.5 * term4
    # div(G grad b): grad b = be' xhat; G grad b = (p+q) be' xhat; div = d_r[(p+q)be'] + 2(p+q)be'/r
    p_, q_, pp_, qp_ = medium_d(a0, k, R0, r)
    be_p = (beta_f(r + h) - beta_f(r - h)) / (2 * h)
    be_pp = (beta_f(r + h) - 2 * be + beta_f(r - h)) / h ** 2
    divgb = (pp_ + qp_) * be_p + (p_ + q_) * be_pp + 2 * (p_ + q_) * be_p / r
    term5 = -0.5 * divgb * psi ** 2
    return term1 + term2 + term3 + term4 + term5, (psit, float(grad @ grad),
                                                  float((x @ grad) ** 2 / r ** 2), psi)


def main():
    print('# QW4_ELV1_CENTER M-a exploration: bulk of morawetz_identity_G for the galaxy medium')
    print('# search instrument, not a proof; every number below is numeric or exact-symbolic, not a Lean result')
    print('# A = 3/2 throughout. medium galG = p Id + q xhat(x)xhat, p = g/(a0+g), q = a0 g/(a0+g)^2,')
    print('# g = k r/(R0^2+r^2). multiplier a_k = alpha(r) x_k, b = beta(r) (time-independent).')
    print()

    fams = {
        'F1 alpha=beta=1/(r+R)': (lambda r, R: 1.0 / (r + R), lambda r, R: 1.0 / (r + R)),
        'F2 alpha=1/(r+R), beta=1/(2(r+R))': (lambda r, R: 1.0 / (r + R), lambda r, R: 0.5 / (r + R)),
        'F3 alpha=(r+R)^-2, beta=2(r+R)^-2': (lambda r, R: 1.0 / (r + R) ** 2, lambda r, R: 2.0 / (r + R) ** 2),
        'F4 alpha=(r+R)^-1, beta=2/(r+R)': (lambda r, R: 1.0 / (r + R), lambda r, R: 2.0 / (r + R)),
    }

    print('## 1. formula check: C_t psi_t^2 + C_1 |grad|^2 + C_2 u^2 + C_0 psi^2  vs  direct bulkG')
    print('# explicit psi = t^2/3 + t(x0+2x1) + x0^2/2 + x0x1 + 3x1^2/4 + x2/5 + 1/7; x = (1,2,3)/5, t = 1/5')
    print('# hypothesis set of each row: family id, a0, k, R0, R; A = 3/2. direct uses finite differences (h=1e-5)')
    for nm, (al, be) in fams.items():
        for (a0v, kv, R0v, Rv) in [(1.0, 0.5, 1.5, 1.0), (1.0, 1.0, 1.0, 2.0), (2.0, 3.0, 1.0, 1.0 / 3)]:
            x = np.array([0.2, 0.4, 0.6])
            r = float(np.linalg.norm(x))
            d, jets = direct_bulk(lambda s: al(s, Rv), lambda s: be(s, Rv), a0v, kv, R0v, x, 0.2)
            Ct, C1, C2, C0 = coeffs(lambda s: al(s, Rv), lambda s: be(s, Rv), a0v, kv, R0v, r)
            f = Ct * jets[0] ** 2 + C1 * jets[1] + C2 * jets[2] + C0 * jets[3] ** 2
            print('%-36s a0=%s k=%s R0=%s R=%s : direct=%.9f formula=%.9f diff=%.2e'
                  % (nm, a0v, kv, R0v, Rv, d, f, abs(d - f)))
    print()

    print('## 2. family sweep: min over a log r-grid (1e-3..1e3, 161 points) of C_t, C_0, C_1, C_1+C_2')
    print('# hypothesis set of each row: family id, a0, k, R0, R; A = 3/2. A row FAILS if any of the four')
    print('# is < -1e-10 somewhere on the grid (the bulk is then negative for some jet at that r).')
    grid = np.logspace(-3, 3, 161)
    sets = [(a0v, kv, R0v, Rv) for a0v in (1.0, 2.0) for kv in (0.5, 1.0, 3.0)
            for R0v in (0.5, 1.0, 2.0) for Rv in (0.25, 0.5, 1.0, 3.0)]
    verdict = {}
    for nm, (al, be) in fams.items():
        nfail = 0
        worst = None
        firstfail = None
        for (a0v, kv, R0v, Rv) in sets:
            vals = []
            for r in grid:
                Ct, C1, C2, C0 = coeffs(lambda s: al(s, Rv), lambda s: be(s, Rv), a0v, kv, R0v, r)
                vals.append(min(Ct, C0, C1, C1 + C2))
            m = min(vals)
            if m < -1e-10:
                nfail += 1
                if firstfail is None:
                    firstfail = (a0v, kv, R0v, Rv, m, float(grid[int(np.argmin(vals))]))
            if worst is None or m < worst[4]:
                worst = (a0v, kv, R0v, Rv, m, float(grid[int(np.argmin(vals))]))
        verdict[nm] = (nfail, len(sets), worst, firstfail)
        print('%-36s negative rows %d/%d ; worst min = %.3e at a0=%s k=%s R0=%s R=%s (r=%.3g)'
              % (nm, nfail, len(sets), worst[4], worst[0], worst[1], worst[2], worst[3], worst[5]))
        if firstfail:
            print('    first failing set: a0=%s k=%s R0=%s R=%s min=%.3e at r=%.3g'
                  % (firstfail[0], firstfail[1], firstfail[2], firstfail[3], firstfail[4], firstfail[5]))
    print()

    print("## 3. structural sign of the radial-derivative term -(1/2) alpha r [p' |grad psi|^2 + q' u^2]")
    print('# p\' and q\' change sign at r = R0: p\'>0, q\'>0 for r<R0 (the alpha r p\' term is then negative),')
    print('# p\'<0, q\'<0 for r>R0. hypothesis set: a0=1, k=1, R0=1 (R does not enter).')
    for rv in (0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 4.0):
        p, q, pp, qp = medium_d(1.0, 1.0, 1.0, rv)
        print('    r=%-5.2f p=%.6f q=%.6f p\'=%+.6f q\'=%+.6f' % (rv, p, q, pp, qp))
    print()

    print('## 4. explicit negative bulk: F1 at the point r = 1/10 with purely tangential gradient')
    print('# hypothesis set: a0, k, R0, R as printed, alpha = beta = 1/(r+R), jet psi_t = 0,')
    print('# grad psi tangential (u = 0), psi = 0: bulk = C_1 |grad psi|^2.')
    print('# exact rational check (sympy) for each row.')
    import sympy as sp
    R = sp.Symbol('R', positive=True)
    found = []
    for (a0v, kv, R0v, Rv) in [(sp.Rational(1, 2), 1, 1, 1), (1, 1, 1, sp.Rational(1, 2)),
                               (1, 2, 1, 1), (2, 1, sp.Rational(1, 2), 1)]:
        Ct, C1, C2, C0 = coeffs_exact(1 / (R + sp.Symbol('r', positive=True)),
                                      1 / (R + sp.Symbol('r', positive=True)), a0v, kv, R0v, Rv)
        for rv in [sp.Rational(1, 10), sp.Rational(1, 5), sp.Rational(1, 4), sp.Rational(1, 2)]:
            c1 = sp.nsimplify(C1.subs(sp.Symbol('r', positive=True), rv))
            if c1 < 0:
                c1n = sp.N(c1, 20)
                print('    a0=%s k=%s R0=%s R=%s r=%s : C_1 = %s = %.6e  < 0  (C_t=%s, C_0=%s)'
                      % (a0v, kv, R0v, Rv, rv, c1, float(c1n),
                         sp.N(Ct.subs(sp.Symbol('r', positive=True), rv), 8),
                         sp.N(C0.subs(sp.Symbol('r', positive=True), rv), 8)))
                found.append((a0v, kv, R0v, Rv, rv, c1))
                break
    if not found:
        print('    none found at these points')
    print()
    print('## 5. conclusion of the search (not a proof)')
    for nm, (nfail, ntot, worst, ff) in verdict.items():
        print('    %-36s : %s' % (nm, 'all rows non-negative on the grid' if nfail == 0
                                   else '%d/%d rows have a negative coefficient' % (nfail, ntot)))
    print('# end of exploration. Nothing here is a proof; QW4EC_Mor.lean carries the certified statement.')


if __name__ == '__main__':
    main()
