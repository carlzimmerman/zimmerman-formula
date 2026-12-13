#!/usr/bin/env python3
"""QW5_CAUSTIC_TRANSPORT / qw5_ct_dist.py

S2 and S3c of FROZEN_CRITERIA.md, and the exact correspondence between the count ledger
and the distributional jump formula — on witnesses this lane controls, in exact rational
arithmetic and with exact symbolic integration.  No device, no network, no fitted number.

S2 (distributional transport): for C^1 trajectories r_i, C^1 tests psi and a C^1 test
zeta vanishing at the endpoints,

    int zeta'(t) <mu_t, psi> dt + int zeta(t) <mu_t, v psi'> dt = 0,

equivalently int zeta' psi(r_i) + int zeta psi'(r_i) r_i' = 0 per shell: integration by
parts with no boundary term.  Verified symbolically (sympy `integrate`, exact rationals)
on the analytic fold flow, with the fold shell (J = 0 at t = 2) included: no smoothness of
the spatial distribution is used.

S3c (jump formula): for a shell whose distance g_i = r_i - R to the surface changes sign
at t_i with r_i'(t_i) != R'(t_i), the distributional derivative of the indicator
1_{g_i <= 0} is sigma_i delta(t - t_i), sigma_i = sign(R'(t_i) - r_i'(t_i)); a shell
tangent to the surface (g_i identically zero, the fold shell of the analytic flow)
contributes no jump.  Verified exactly on the AMENDMENT A2 configuration C1 (all
trajectories linear in t, so every crossing instant is rational), including the tangency,
and on a quadratic shell with two crossings.

The correspondence: the count ledger's Delta Q over an output step is the same finite sum
of the same atom weights sigma_i m_i.  The ledger is the distributional identity evaluated
on the indicator test; both are exact.  Checks D1-D4 print and exit non-zero on any
non-zero residual.

Adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import os
import sys
from fractions import Fraction as F

import mpmath as mp
import sympy as sp

import qw5_ct_lib as L

HERE = os.path.dirname(os.path.abspath(__file__))
OUT, RES = [], {}


def P(s=""):
    OUT.append(str(s))
    print(s, flush=True)


def check(name, measured, threshold, ok, extra=""):
    P(f"[{name}] measured: {measured}")
    P(f"    threshold: {threshold}")
    P(f"    {'PASS' if ok else 'FAIL'}")
    RES[name] = dict(measured=measured, threshold=threshold, pass_=bool(ok), extra=extra)
    return bool(ok)


# ---------------------------------------------------------------- exact polynomial helpers
def poly_eval(c, x):
    """Horner evaluation of a coefficient list (lowest first) at an exact rational."""
    acc = F(0)
    for a in reversed(c):
        acc = acc * x + a
    return acc


def poly_deriv(c):
    return [F(k) * c[k] for k in range(1, len(c))] or [F(0)]


def poly_mul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return out


def poly_add(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else F(0)) + (b[i] if i < len(b) else F(0)) for i in range(n)]


def poly_sub(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else F(0)) - (b[i] if i < len(b) else F(0)) for i in range(n)]


def poly_int(c):
    """Antiderivative coefficient list."""
    return [F(0)] + [c[i] / F(i + 1) for i in range(len(c))]


def roots_quad_shift(a, b):
    """(t - a)(t - b) as a coefficient list."""
    return poly_mul([-a, F(1)], [-b, F(1)])


# ---------------------------------------------------------------- D1: S2 exact, symbolic
P("== D1: S2 (distributional transport) on the analytic fold flow — exact symbolic residuals")
P("  flow r(lambda,t) = lambda + A(t) lambda^2, A(t) = -t/(2 lambda0), lambda0 = 1;")
P("  fold label lambda* = 1/t, fold radius R_fold = 1/(2t): at t = 2 the shell lambda = 1/2")
P("  sits exactly at r = R_fold = 1/4 with J = dr/dlambda = 0.  The shell set includes it.")
NSH = 24
lam_sym = [F(1, 5) + F(3, 5) * k / NSH for k in range(NSH + 1)]
if F(1, 2) not in lam_sym:
    lam_sym.append(F(1, 2))                      # the fold shell, exactly
mass_sym = [F(1, NSH + 2)] * len(lam_sym)
T0, T1 = F(3, 2), F(5, 1)                        # window [1.5, 5]: the fold at t = 2 inside
t = sp.symbols("t", real=True)
zeta_poly = poly_mul(roots_quad_shift(T0, T0), roots_quad_shift(T1, T1))  # (t-T0)^2 (t-T1)^2
assert poly_eval(zeta_poly, T0) == 0 and poly_eval(zeta_poly, T1) == 0
zeta_sym = sum(sp.Rational(c.numerator, c.denominator) * t ** i for i, c in enumerate(zeta_poly))
zeta_d = poly_deriv(zeta_poly)

PSIS = [("1 + r + r^2", lambda x: 1 + x + x ** 2, lambda x: 1 + 2 * x),
        ("r^3", lambda x: x ** 3, lambda x: 3 * x ** 2),
        ("2 r^2 - r", lambda x: 2 * x ** 2 - x, lambda x: 4 * x - 1)]
d1_rows, d1_ok = [], True
for pname, psi, dpsi in PSIS:
    # exact sympy integrals, summed over the shells
    sym_l = sp.Integer(0)
    sym_r = sp.Integer(0)
    rat_l = F(0)
    rat_r = F(0)
    for lam, m in zip(lam_sym, mass_sym):
        lamq = sp.Rational(lam.numerator, lam.denominator)
        rs = lamq - t * lamq ** 2 / 2
        vs = -lamq ** 2 / 2
        sym_l += sp.Rational(m.numerator, m.denominator) * sp.integrate(
            sp.diff(zeta_sym, t) * psi(rs), (t, sp.Rational(T0), sp.Rational(T1)))
        sym_r += sp.Rational(m.numerator, m.denominator) * sp.integrate(
            zeta_sym * dpsi(rs) * vs, (t, sp.Rational(T0), sp.Rational(T1)))
        # exact rational cross-check: psi(r(t)) as a polynomial in t
        lin = [lam, -lam ** 2 / 2]
        if pname == "1 + r + r^2":
            pc = poly_add([F(1)], poly_add(lin, poly_mul(lin, lin)))
        elif pname == "r^3":
            pc = poly_mul(poly_mul(lin, lin), lin)
        else:
            pc = poly_sub(poly_mul([F(2)], poly_mul(lin, lin)), lin)
        q = poly_mul(zeta_d, pc)                 # zeta'(t) * psi(r(t))
        rat_l += m * (poly_eval(poly_int(q), T1) - poly_eval(poly_int(q), T0))
        pc_d = poly_deriv(pc)                    # d/dt psi(r(t)) = psi'(r) v
        qq = poly_mul(zeta_poly, pc_d)
        rat_r += m * (poly_eval(poly_int(qq), T1) - poly_eval(poly_int(qq), T0))
    resid = sp.simplify(sym_l + sym_r)
    ok = (resid == 0) and (rat_l + rat_r == 0) and (rat_l != 0)
    d1_ok = d1_ok and ok
    d1_rows.append(dict(psi=pname, sympy_residual=str(resid), lhs_float=float(rat_l),
                        rhs_float=float(rat_r), exact_residual=str(rat_l + rat_r),
                        pass_=bool(ok)))
    P(f"  psi = {pname:12s}: sympy residual {resid}; rational cross-check "
      f"{float(rat_l):+.12e} + {float(rat_r):+.12e} = {float(rat_l + rat_r):+.1e} "
      f"(exact residual {rat_l + rat_r}) -> {'PASS' if ok else 'FAIL'}")
fold_in = F(1, 2) in lam_sym
d1 = check("D1 S2 exact on the analytic fold flow (fold shell with J = 0 included)",
           f"three polynomial tests, {len(lam_sym)} shells; every residual exactly 0; "
           f"fold shell present = {fold_in}",
           "symbolic residual exactly 0 and rational residual exactly 0", d1_ok and fold_in)
RES["D1_rows"] = d1_rows

# ---------------------------------------------------------------- D2: S3c exact jumps
P("")
P("== D2: S3c (jump formula) on AMENDMENT A2 configuration C1 — exact rational crossings")
P("  all trajectories are linear in t, so g_i(t) = r_i(t) - R(t) = alpha + beta t has the")
P("  rational root t_c = -alpha/beta; sigma = sign(R' - r') = -sign(beta).")
TF = F(2)
DT = F(1, 50)                                    # one device cadence, 0.02 Gyr
LAM_F = F(1, 2)
NK = 600
lamk = [F(1, 5) + F(3, 5) * k / NK for k in range(NK + 1)]
mk = [F(1, 1000)] * (NK + 1)
assert lamk[300] == LAM_F


def surf(t):
    return F(1, 2) - t / 8, F(-1, 8)


def shells(t):
    """(mass, radius, velocity, label) for C1 at exact t."""
    out = []
    for lam, m in zip(lamk, mk):
        out.append((m, lam - t * lam * lam / 2, -lam * lam / 2, f"lam={lam}"))
    out.append((F(1, 5), F(253, 1000) + (t - TF), F(1), "exterior"))
    out.append((F(3, 100), F(2425, 10000) + F(1, 20) * (t - TF), F(1, 20), "delivered"))
    return out


def classify(r0, v, t0, t1):
    """Exact jump case of one affine shell r(t) = r0 + v t on [t0,t1], surface R(t) =
    1/2 - t/8.  Returns (kind, t_cross or None, sigma)."""
    beta = v - F(-1, 8)                          # g' = r' - R'
    g0 = r0 - F(1, 2)                            # g(0)
    if beta == 0:
        return ("inside" if g0 <= 0 else "outside", None, F(0))
    tc = -g0 / beta
    if t0 <= tc <= t1:
        return ("leaving" if beta > 0 else "entering", tc, F(-1) if beta > 0 else F(1))
    return ("inside" if g0 + beta * t0 <= 0 else "outside", None, F(0))


D2a_rows, D2a_ok = [], True
windows = [(TF, TF + DT), (TF, F(21, 10)), (TF, F(9, 4))]
zeta_list = [
    ("(t-a)^2(b-t)^2", lambda a, b: poly_mul(roots_quad_shift(a, a), roots_quad_shift(b, b))),
    ("(t-a)(b-t)(t-(a+b)/2)", lambda a, b: poly_mul(roots_quad_shift(a, b), [-((a + b) / 2), F(1)])),
]
for (a, b) in windows:
    for zname, zbuild in zeta_list:
        zc = zbuild(a, b)
        assert poly_eval(zc, a) == 0 and poly_eval(zc, b) == 0
        total_int = F(0)                     # -int zeta' Q dt, exact
        total_atoms = F(0)                   # sum m sigma zeta(t_c), exact
        n_cross, n_tangent = 0, 0
        for m, rr, v, lab in shells(a):
            r0 = rr - v * a                  # affine r(t) = r0 + v t
            kind, tc, sigma = classify(r0, v, a, b)
            ga = (r0 + v * a) - (F(1, 2) - a / 8)
            gb = (r0 + v * b) - (F(1, 2) - b / 8)
            if kind == "leaving":
                contrib = -(poly_eval(zc, tc) - poly_eval(zc, a))
                atom = m * sigma * poly_eval(zc, tc)
                assert ga <= 0 and gb > 0
                n_cross += 1
            elif kind == "entering":
                contrib = -(poly_eval(zc, b) - poly_eval(zc, tc))
                atom = m * sigma * poly_eval(zc, tc)
                assert ga > 0 and gb <= 0
                n_cross += 1
            elif kind == "inside":
                contrib = -(poly_eval(zc, b) - poly_eval(zc, a))
                atom = F(0)
                assert ga <= 0 and gb <= 0
                if ga == 0 and gb == 0:
                    n_tangent += 1
            else:
                contrib = F(0)
                atom = F(0)
                assert ga > 0 and gb > 0
            total_int += m * contrib
            total_atoms += atom
        ok = (total_int == total_atoms)
        D2a_ok = D2a_ok and ok
        D2a_rows.append(dict(window=[str(a), str(b)], zeta=zname,
                             minus_integral_float=float(total_int), atom_sum_float=float(total_atoms),
                             exact_residual=str(total_int - total_atoms), rational_digits=len(str(abs(total_int.numerator))),
                             crossings=n_cross, tangencies=n_tangent, pass_=bool(ok)))
        P(f"  [{a}, {b}] zeta = {zname:26s}: -int zeta' Q = {float(total_int):+.6e} "
          f"({len(str(abs(total_int.numerator)))} numerator digits); atom sum = "
          f"{float(total_atoms):+.6e}; residual {total_int - total_atoms}; crossings {n_cross}, "
          f"tangencies {n_tangent} -> {'PASS' if ok else 'FAIL'}")
fold_tangent = all((LAM_F - tt * LAM_F ** 2 / 2) - (F(1, 2) - tt / 8) == 0
                   for tt in (TF, TF + DT, F(21, 10), F(9, 4)))
P(f"  the fold shell lambda = 1/2: r(t) - R(t) = 0 identically at t = 2, 2.02, 2.1, 2.25: "
  f"{fold_tangent}; it contributes m to Q at every t and no atom (S3c tangency).")
d2a = check("D2 S3c exact jump formula on C1 (three windows x two tests, tangency included)",
            f"every exact residual 0; crossings per (window,test) "
            f"{[r['crossings'] for r in D2a_rows]}; tangencies {[r['tangencies'] for r in D2a_rows]}",
            "exact zero in Fraction arithmetic on every window and test", D2a_ok and fold_tangent)
RES["D2_rows"] = D2a_rows

# ---------------------------------------------------------------- D2b: two crossings
P("")
P("== D2b: one shell with two crossings (entering, then leaving) — exact sum over events")
c2a, c2b = F(0), F(4)
zc2 = poly_mul(roots_quad_shift(c2a, c2b), [F(1), F(1)])   # t (4-t)(1+t): zeta(1) != zeta(3)
assert poly_eval(zc2, c2a) == 0 and poly_eval(zc2, c2b) == 0
m2 = F(7, 5)
# r(t) = (t-2)^2, R = 1: g = (t-1)(t-3) <= 0 on [1,3]; crossing at t=1 entering (sigma=+1),
# at t=3 leaving (sigma=-1)
tc1, tc2 = F(1), F(3)
minus_int = -(poly_eval(zc2, tc2) - poly_eval(zc2, tc1))     # Q = 1 on (tc1, tc2)
atoms = m2 * (F(1) * poly_eval(zc2, tc1) + F(-1) * poly_eval(zc2, tc2))
res2 = m2 * minus_int - atoms
ok2 = (res2 == 0) and (m2 * minus_int != 0)
P(f"  r(t) = (t-2)^2, R = 1, m = {m2}, zeta = t(4-t)(1+t): crossings at t = 1 (entering, "
  f"sigma = +1) and t = 3 (leaving, sigma = -1); -int zeta' Q = {m2 * minus_int}; atom sum = "
  f"{atoms}; residual {res2} -> {'PASS' if ok2 else 'FAIL'}")
d2b = check("D2b S3c with two crossings per shell: the finite sum over events",
            f"residual {res2} exactly", "exact zero", ok2)
RES["D2b_rows"] = dict(minus_integral=str(m2 * minus_int), atoms=str(atoms), residual=str(res2))

# ---------------------------------------------------------------- D3: ledger correspondence
P("")
P("== D3: the count ledger is the same finite sum of the same atoms — exact correspondence")
p3_rows, d3_ok = [], True
NS = 10
ta, tb = TF, TF + F(1, 10)
for k in range(NS):
    a = ta + (tb - ta) * F(k, NS)
    b = ta + (tb - ta) * F(k + 1, NS)
    Qa = sum(m for m, rr, v, lab in shells(a) if rr <= surf(a)[0])
    Qb = sum(m for m, rr, v, lab in shells(b) if rr <= surf(b)[0])
    dQ = Qb - Qa
    ev = F(0)
    qin = F(0)
    qout = F(0)
    for m, rr, v, lab in shells(a):
        r0 = rr - v * a
        kind, tc, sigma = classify(r0, v, a, b)
        if kind == "leaving":
            ev += sigma * m
            qout += m
        elif kind == "entering":
            ev += sigma * m
            qin += m
    ok = (dQ == ev) and (dQ == qin - qout)
    d3_ok = d3_ok and ok
    p3_rows.append(dict(step=k, a=str(a), b=str(b), dQ=str(dQ), events=str(ev),
                        qin=str(qin), qout=str(qout), residual=str(dQ - ev), pass_=bool(ok)))
    if k in (0, 8, 9):
        P(f"  step {k} [{a}, {b}]: Delta Q = {dQ}; sum sigma m = {ev}; q_in - q_out = "
          f"{qin - qout}; residual {dQ - ev}")
d3 = check("D3 exact ledger = exact atom sum on every output step of [2.0, 2.1]",
           f"every exact residual 0 over {NS} steps; total Delta Q = {sum(F(r['dQ']) for r in p3_rows)}",
           "exact zero in Fraction arithmetic, every step", d3_ok)
RES["D3_rows"] = p3_rows

# ---------------------------------------------------------------- D4: high-precision support
P("")
P("== D4: independent high-precision quadrature of the same two sides (support, not proof)")
mp.mp.dps = 60


a, b = TF, TF + DT
za, zb = mp.mpf(a.numerator) / a.denominator, mp.mpf(b.numerator) / b.denominator


def zeta_f(x):
    return ((x - za) ** 2) * ((zb - x) ** 2)


def zd_f(x):
    return 2 * (x - za) * (zb - x) ** 2 - 2 * ((x - za) ** 2) * (zb - x)


tcs = []
for m, rr, v, lab in shells(a):
    r0 = rr - v * a
    kind, tc, sigma = classify(r0, v, a, b)
    if tc is not None:
        tcs.append(tc)
pts = [a] + sorted(set(tcs)) + [b]
num_int = mp.mpf(0)
for k in range(len(pts) - 1):
    p, q = pts[k], pts[k + 1]
    mid = (p + q) / 2                                  # exact rational midpoint
    Qmid = sum(m for m, rr, v, lab in shells(a)
               if (rr - v * a) + v * mid <= F(1, 2) - mid / 8)   # exact inclusive membership
    pm = mp.mpf(p.numerator) / p.denominator
    qm = mp.mpf(q.numerator) / q.denominator
    num_int -= (mp.mpf(Qmid.numerator) / Qmid.denominator) * mp.quad(zd_f, [pm, qm])
atom_num = mp.mpf(0)
for m, rr, v, lab in shells(a):
    r0 = rr - v * a
    kind, tc, sigma = classify(r0, v, a, b)
    if tc is not None:
        atom_num += mp.mpf(m.numerator) / m.denominator * float(sigma) * zeta_f(
            mp.mpf(tc.numerator) / tc.denominator)
rel = abs(num_int - atom_num) / max(abs(num_int), abs(atom_num), mp.mpf(10) ** -300)
d4_ok = rel <= mp.mpf("1e-40")
P(f"  window [2, 2.02], zeta = (t-a)^2(b-t)^2: 60-digit quadrature -int zeta' Q = {mp.nstr(num_int, 20)}; "
  f"atom sum = {mp.nstr(atom_num, 20)}; relative difference {mp.nstr(rel, 5)}")
d4 = check("D4 independent 60-digit quadrature agrees with the exact jump formula",
           f"relative difference {mp.nstr(rel, 5)}", "<= 1e-40", d4_ok)
RES["D4_rows"] = dict(quadrature=str(num_int), atoms=str(atom_num), rel=str(rel))

# ---------------------------------------------------------------- summary
P("")
P("== summary of the distributional checks")
RES["checks"] = dict(D1=bool(d1), D2=bool(d2a), D2b=bool(d2b), D3=bool(d3), D4=bool(d4))
P(f"  D1 {'PASS' if d1 else 'FAIL'}; D2 {'PASS' if d2a else 'FAIL'}; D2b {'PASS' if d2b else 'FAIL'}; "
  f"D3 {'PASS' if d3 else 'FAIL'}; D4 {'PASS' if d4 else 'FAIL'}")
P("  reading: S2 and S3c are exact identities on the finite shell measure, not approximations;")
P("  the count ledger and the distributional jump formula carry the same atom weights sigma m.")
P("")
P(L.TERMINATION)
open(os.path.join(HERE, "qw5_ct_dist.out"), "w").write("\n".join(OUT) + "\n")
os.makedirs(os.path.join(HERE, "_scratch"), exist_ok=True)
json.dump(RES, open(os.path.join(HERE, "_scratch", "qw5_ct_dist.json"), "w"), indent=1, default=str)
sys.exit(0 if all(RES["checks"].values()) else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
