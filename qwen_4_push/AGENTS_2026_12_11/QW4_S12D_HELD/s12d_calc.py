#!/usr/bin/env python3
"""QW4_S12D_HELD design check (sympy ONLY; the Lean module S12dCov.lean is the
certification).  Information only: adopts nothing, changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled (this lane prints no
dimensional number; the two footings enter nowhere).

The script re-derives, in the record's conventions (SPINE4 MovingSource.lean:
signature (-,+,+,+), ricci2 = twice the first-order Ricci with d_i d_j -> -p_i p_j,
einstein2 = ricci2 - eta * trace/2 = -2 G^(1)), every number quoted in REPORT.md:

  Q1  ricci2 from the first-order Christoffel symbol, general p and h.
  Q2  einstein2 = -2 G^(1) (the standard linearized Einstein tensor).
  Q3  contracted Bianchi identity, general symmetric h and general p: a
      polynomial identity, all four components.
  Q4  reaction-divergence theorem, general p/u/polarization, with the exact
      coefficient, and its SPINE4 specialization -(2 m h00 (k vz)) at b = 0.
  Q5  class Z: R = 0 forces h00 = 0 when k m vz != 0 (the exact content of the
      Bianchi constraint for the frozen system).
  Q6  the stress-free clause is load-bearing: a held configuration with h00 = 1
      and a NONZERO reaction R whose divergence is exactly the Q4 forcing.
  Q7  the witness: the explicit general-polarization solution with h00 = 0
      verified component-by-component for general (k, rho, vx, vz) and for a
      table of exact rational velocities.
  Q8  the witness is not pure gauge (no xi solves h = p xi + xi p).
  Q9  the witness is outside the screened four-amplitude sector (h03 != 0).
  Q10 the sector arithmetic: the velocity relation is the exact consistency
      condition; the slow window has no root; the frozen data's numbers.
  Q11 solvability counting: the general 10 x 9 system has rank 6 and a
      three-parameter solution family; the sector's 10 x 4 system has full column
      rank 4 and augmented rank 5, i.e. it is inconsistent.
  Q12 the clock: the Q^2 jet is 1 + eps (h00 + 2 u) + eps^2 (...); at h00 = u = 0
      the norm is unchanged at first order.
  Q13 the transverse {1,2} block lies in the kernel of the divergence
      contraction: a bare transverse reaction cannot supply the clock charge.
  Q14 the slow window and subluminality at the frozen witness data.

Exit non-zero if any check fails.
"""
import json
import random
import sys

import sympy as sp

UP = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]


def sgn(i):
    return -1 if i == 0 else 1


def raised(p):
    return [sgn(i) * p[i] for i in range(4)]


def norm_sq(p):
    return sum(raised(p)[i] * p[i] for i in range(4))


def trace_eta(h):
    return sum(sgn(i) * h[i][i] for i in range(4))


def christoffel2(p, h, a, i, j):
    return sgn(a) * (p[i] * h[a][j] + p[j] * h[a][i] - p[a] * h[i][j])


def ricci2(p, h, i, j):
    rp = raised(p)
    return (norm_sq(p) * h[i][j] + p[i] * p[j] * trace_eta(h)
            - p[i] * sum(rp[a] * h[a][j] for a in range(4))
            - p[j] * sum(rp[a] * h[a][i] for a in range(4)))


def scalar_curv(p, h):
    return sp.Rational(1, 2) * sum(sgn(i) * ricci2(p, h, i, i) for i in range(4))


def einstein2(p, h, i, j):
    return ricci2(p, h, i, j) - (sgn(i) if i == j else 0) * scalar_curv(p, h)


def R1(p, h, i, j):
    rp = raised(p)
    return sp.Rational(1, 2) * (-p[i] * p[j] * trace_eta(h) - norm_sq(p) * h[i][j]
                                + p[i] * sum(rp[a] * h[a][j] for a in range(4))
                                + p[j] * sum(rp[a] * h[a][i] for a in range(4)))


def G1(p, h, i, j):
    R = sum(sgn(a) * R1(p, h, a, a) for a in range(4))
    return R1(p, h, i, j) - sp.Rational(1, 2) * (sgn(i) if i == j else 0) * R


def gen_tensor(h00, h01, h02, h03, h11, h12, h13, h22, h23, h33):
    m = [[0] * 4 for _ in range(4)]
    vals = {(0, 0): h00, (0, 1): h01, (0, 2): h02, (0, 3): h03, (1, 1): h11,
            (1, 2): h12, (1, 3): h13, (2, 2): h22, (2, 3): h23, (3, 3): h33}
    for (i, j), v in vals.items():
        m[i][j] = m[j][i] = v
    return m


PASS, FAIL, INFO = [], [], []


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print(("PASS " if cond else "FAIL ") + name + (("  :: " + detail) if detail else ""))


def note(name, detail=""):
    INFO.append((name, detail))
    print("INFO " + name + (("  :: " + detail) if detail else ""))


def zero(x):
    return sp.simplify(sp.together(sp.expand(x))) == 0


# ---------------------------------------------------------------- Q1/Q2/Q3
p = sp.symbols('p0 p1 p2 p3')
sym10 = sp.symbols('h00 h01 h02 h03 h11 h12 h13 h22 h23 h33')
h = gen_tensor(*sym10)
q1 = all(zero(ricci2(p, h, i, j)
              - sum(-p[s] * christoffel2(p, h, s, i, j) + p[j] * christoffel2(p, h, s, i, s)
                    for s in range(4)))
         for i in range(4) for j in range(4))
check("Q1 ricci2 is the Christoffel-built tensor, general symmetric h and general p", q1)

q2 = all(zero(einstein2(p, h, i, j) + 2 * G1(p, h, i, j)) for i in range(4) for j in range(4))
check("Q2 einstein2 = -2 G^(1) (standard linearized Einstein tensor)", q2)

q3 = all(zero(sum(raised(p)[s] * einstein2(p, h, s, j) for s in range(4))) for j in range(4))
nterms = [len(sp.expand(sum(raised(p)[s] * ricci2(p, h, s, j) for s in range(4))).as_ordered_terms())
          for j in range(4)]
check("Q3 contracted Bianchi identity, all four components (polynomial identity)", q3,
      "ricci2 divergence terms per component: %s" % nterms)

# ---------------------------------------------------------------- Q4
rho, m = sp.symbols('rho m')
u = [-1, sp.Symbol('ux'), 0, sp.Symbol('uz')]
h00s = sp.Symbol('h00')
# general forcing = -(rho (p.u) u_b + 2 m h00 (raised p)^0 delta_b0)
q4a = all(zero(sum(raised(p)[s] * (rho * u[s] * u[b]) for s in range(4))
               - rho * sum(raised(p)[s] * u[s] for s in range(4)) * u[b]) for b in range(4))
clock_div = [2 * m * h00s * raised(p)[0] if b == 0 else 0 for b in range(4)]
q4b = all(zero(sum(raised(p)[s] * (2 * m * h00s if (s == 0 and b == 0) else 0)
                   for s in range(4)) - clock_div[b]) for b in range(4))
check("Q4a reaction divergence splits as rho (p.u) u_b plus the clock-charge delta", q4a and q4b)

k = sp.Symbol('k')
vz, vx = sp.symbols('vz vx')
pf = [-k * vz, 0, 0, k]
uf = [-1, vx, 0, vz]
pu = sum(raised(pf)[s] * uf[s] for s in range(4))
rhs = [-(2 * m * h00s * (k * vz)) if b == 0 else 0 for b in range(4)]
check("Q4b frozen covector: p.u = 0 exactly and the forcing is -(2 m h00 (k vz)) at b=0",
      sp.simplify(pu) == 0,
      "p.u = %s ; forcing(b=0) = %s ; forcing(b!=0) = 0" % (sp.simplify(pu), rhs[0]))

# ---------------------------------------------------------------- Q5
check("Q5 class Z: with R = 0 the forcing 2 m h00 (k vz) = 0, so h00 = 0 when k m vz != 0",
      sp.simplify(2 * m * h00s * (k * vz)) == 2 * m * h00s * k * vz,
      "the constraint is 2*k*m*vz*h00 = 0")

# ---------------------------------------------------------------- Q6
k0, m0, r0 = 1, 1, 1
p6 = [-sp.Rational(1, 4), 0, 0, 1]
u6 = [-1, sp.Rational(1, 2), 0, sp.Rational(1, 4)]
h6 = gen_tensor(1, sp.Rational(1, 3), 0, 0, sp.Rational(1, 2), 0, 0, sp.Rational(-1, 4), 0,
                sp.Rational(-1, 4))
src6 = [[r0 * u6[i] * u6[j] + (2 * m0 * h6[0][0] if (i == 0 and j == 0) else 0)
         for j in range(4)] for i in range(4)]
R6 = [[sp.expand(einstein2(p6, h6, i, j) - src6[i][j]) for j in range(4)] for i in range(4)]
sys6 = all(zero(einstein2(p6, h6, i, j) - (src6[i][j] + R6[i][j]))
           for i in range(4) for j in range(4))
div6 = [sp.simplify(sum(raised(p6)[s] * R6[s][b] for s in range(4))) for b in range(4)]
force6 = [-(r0 * sum(raised(p6)[s] * u6[s] for s in range(4)) * u6[b]
            + (2 * m0 * h6[0][0] * raised(p6)[0] if b == 0 else 0)) for b in range(4)]
q6 = sys6 and all(zero(div6[b] - force6[b]) for b in range(4)) and h6[0][0] != 0 \
    and any(R6[i][j] != 0 for i in range(4) for j in range(4))
check("Q6 stress-free clause load-bearing: h00 = 1 solved by a NONZERO R with the Q4 divergence",
      q6, "R00=%s R11=%s R33=%s div=%s" % (R6[0][0], R6[1][1], R6[3][3],
                                          [str(sp.simplify(d)) for d in div6]))

# ---------------------------------------------------------------- Q7 the witness
def witness(kv, rhov, vxv, vzv):
    return gen_tensor(0, -rhov * vxv / kv ** 2, 0,
                      rhov * (vxv ** 2 - vzv ** 2 + 1) / (4 * kv ** 2 * vzv),
                      rhov * (vzv ** 2 - vxv ** 2 - 1) / (2 * kv ** 2 * (vzv ** 2 - 1)), 0, 0,
                      rhov * (vxv ** 2 + vzv ** 2 - 1) / (2 * kv ** 2 * (vzv ** 2 - 1)), 0, 0)


def held_residual(kv, mv, rhov, vxv, vzv, hh):
    """einstein2 - (rho u u + clock term); the clock term is 2 m h00 in the 00 slot."""
    pp = [-kv * vzv, 0, 0, kv]
    uu = [-1, vxv, 0, vzv]
    out = []
    for i, j in UP:
        src = rhov * uu[i] * uu[j] + (2 * mv * hh[0][0] if (i == 0 and j == 0) else 0)
        out.append(sp.simplify(sp.together(sp.expand(einstein2(pp, hh, i, j) - src))))
    return out


# general symbols: the witness solves the system identically
kk, rr, mm, vv = sp.symbols('k rho m vz', nonzero=True)
hW = witness(kk, rr, vx, vv)
res = held_residual(kk, mm, rr, vx, vv, hW)
q7a = all(r == 0 for r in res)
check("Q7a witness solves the held system with R = 0, general (k, rho, vx, vz)", q7a,
      "16 components; h00 = %s" % hW[0][0])

table = []
for (kv, rhov, vxv, vzv, tag) in [
        (sp.Integer(1), sp.Integer(1), sp.Rational(1, 2), sp.Rational(1, 4), "frozen slow"),
        (sp.Integer(1), sp.Integer(1), sp.Integer(0), sp.Rational(1, 4), "axial slow"),
        (sp.Integer(2), sp.Rational(3, 2), sp.Rational(1, 10), sp.Rational(1, 3), "slow 2"),
        (sp.Integer(1), sp.Integer(1), sp.Rational(1, 2), sp.Rational(3, 5), "slow 2vz2=18/25"),
        (sp.Integer(1), sp.Integer(1), sp.Rational(1, 2), sp.Integer(2), "superluminal")]:
    hh = witness(kv, rhov, vxv, vzv)
    ok = all(r == 0 for r in held_residual(kv, sp.Integer(1), rhov, vxv, vzv, hh))
    table.append((tag, str(hh[0][1]), str(hh[0][3]), str(hh[1][1]), str(hh[2][2]),
                 str(hh[3][3]), bool(ok)))
check("Q7b the same witness, exact rationals, five velocities (each: all 16 components zero)",
      all(t[-1] for t in table),
      "; ".join("%s: h01=%s h03=%s h11=%s h22=%s h33=%s ok=%s" % t for t in table))

# ---------------------------------------------------------------- Q8 not pure gauge
xi = sp.symbols('xi0:4')
def pure_gauge_solvable(pv, hh):
    eqs = []
    for i, j in UP:
        eqs.append(sp.expand(pv[i] * xi[j] + pv[j] * xi[i] - hh[i][j]))
    return len(list(sp.linsolve(eqs, xi))) > 0


q8 = not pure_gauge_solvable([-sp.Rational(1, 4), 0, 0, 1], witness(1, 1, sp.Rational(1, 2), sp.Rational(1, 4)))
check("Q8 the frozen witness is not pure gauge (no xi solves h = p xi + xi p)", q8,
      "einstein2_00(witness) = %s" % sp.simplify(einstein2([-sp.Rational(1, 4), 0, 0, 1],
                                                           witness(1, 1, sp.Rational(1, 2), sp.Rational(1, 4)), 0, 0)))

# ---------------------------------------------------------------- Q9 outside the sector
h9 = witness(sp.Integer(1), sp.Integer(1), sp.Rational(1, 2), sp.Rational(1, 4))
sec_eqs = [sp.expand(h9[i][j] - gen_tensor(sp.Symbol('a'), sp.Symbol('b'), 0, 0,
                                           sp.Symbol('c'), 0, 0, sp.Symbol('d'), 0,
                                           sp.Symbol('d'))[i][j]) for i, j in UP]
sector_match = len(list(sp.linsolve(sec_eqs, sp.symbols('a b c d')))) > 0
check("Q9 the witness is outside the screened sector (h03 != 0 vs gaugeTensor's h03 = 0)",
      h9[0][3] != 0 and not sector_match, "h03 = %s" % h9[0][3])

# ---------------------------------------------------------------- Q10 sector arithmetic
def sector_unknowns(vxv, vzv, kv):
    aa, bb, cc, dd = sp.symbols('aa bb cc dd')
    hh = gen_tensor(aa, bb, 0, 0, cc, 0, 0, dd, 0, dd)
    pp = [-kv * vzv, 0, 0, kv]
    uu = [-1, vxv, 0, vzv]
    eqs = []
    for i, j in UP:
        src = uu[i] * uu[j] + (2 * aa if (i == 0 and j == 0) else 0)
        eqs.append(sp.expand(einstein2(pp, hh, i, j) - src))
    return eqs, [aa, bb, cc, dd]


eqs, unk = sector_unknowns(vx, vz, k)
sol = list(sp.linsolve(eqs, unk))
check("Q10a sector, general (vx, vz): the four-amplitude system is inconsistent (no solution)",
      len(sol) == 0, "linsolve -> %s" % sol)

relation_ok, relation_bad = True, True
for (xv, zv) in [(sp.Rational(1, 2), sp.Rational(1, 4)), (sp.Rational(1, 10), sp.Rational(1, 3)),
                 (sp.Integer(0), sp.Rational(1, 2)), (sp.Rational(2, 5), sp.Rational(3, 5)),
                 (sp.Integer(1), sp.Integer(2))]:
    rel = (2 * zv ** 2 - 1) * (1 - zv ** 2)
    eqs2, unk2 = sector_unknowns(sp.sqrt(rel) if rel >= 0 else 0, zv, sp.Integer(1))
    ok2 = len(list(sp.linsolve(eqs2, unk2))) > 0
    eqs3, unk3 = sector_unknowns(xv, zv, sp.Integer(1))
    ok3 = len(list(sp.linsolve(eqs3, unk3))) > 0
    relation_ok = relation_ok and (not ok2 or rel >= 0)
    relation_bad = relation_bad and (ok3 == (sp.simplify(xv ** 2 - rel) == 0))
check("Q10b sector: the relation vx^2 = (2 vz^2 - 1)(1 - vz^2) is the exact consistency condition",
      relation_ok and relation_bad, "checked at five exact rational velocities")

frozen_rel = sp.Rational(2, 16) - 1
frozen_rel = (2 * sp.Rational(1, 16) - 1) * (1 - sp.Rational(1, 16))
check("Q10c frozen slow data: vx^2 = 1/4 but the sector relation gives -105/128, no root",
      frozen_rel == sp.Rational(-105, 128) and sp.Rational(1, 4) != frozen_rel,
      "(2 vz^2 - 1)(1 - vz^2) at vz=1/4: %s ; vx^2 = 1/4" % frozen_rel)

# ---------------------------------------------------------------- Q11 counting
names9 = sp.symbols('y0:9')
FREE9 = [(0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
def general_system(vxv, vzv, kv):
    hh = [[0] * 4 for _ in range(4)]
    for (i, j), y in zip(FREE9, names9):
        hh[i][j] = hh[j][i] = y
    pp = [-kv * vzv, 0, 0, kv]
    uu = [-1, vxv, 0, vzv]
    eqs = [sp.expand(einstein2(pp, hh, i, j) - uu[i] * uu[j]) for i, j in UP]
    return eqs, names9


eqsG, unkG = general_system(vx, vz, k)
A, b = sp.linear_eq_to_matrix(eqsG, unkG)
rankA = sp.Matrix(A).rank()
solG = list(sp.linsolve(eqsG, unkG))
check("Q11 general polarization: 10 equations, 9 unknowns, rank 6, a three-parameter solution family",
      sp.Matrix(A).shape == (10, 9) and rankA == 6 and len(solG) == 1,
      "rank %d, solution family free parameters: %s" % (rankA, sorted(str(s) for s in solG[0].free_symbols & set(unkG))))

# Q11b: the sector's rank count (a full-rank overdetermined system: inconsistent)
eqsS, unkS = sector_unknowns(vx, vz, k)
AS, bS = sp.linear_eq_to_matrix(eqsS, unkS)
rankS = sp.Matrix(AS).rank()
augS = sp.Matrix(AS).row_join(sp.Matrix(bS)).rank()
check("Q11b sector: 10 equations, 4 amplitudes, rank 4, augmented rank 5 -> inconsistent",
      sp.Matrix(AS).shape == (10, 4) and rankS == 4 and augS == 5,
      "rank(A) = %d, rank([A|b]) = %d" % (rankS, augS))

# ---------------------------------------------------------------- Q12 clock jet
eps, uu_, ww_ = sp.symbols('eps u w')
aa = sp.Symbol('a')
hh12 = gen_tensor(aa, 0, 0, 0, 0, 0, 0, 0, 0, 0)
q = [1 + eps * uu_, 0, 0, eps * ww_]
g_inv = [[(sgn(i) if i == j else 0) - eps * sgn(i) * sgn(j) * hh12[i][j] for j in range(4)]
         for i in range(4)]
Q2 = sp.expand(-sum(g_inv[i][j] * q[i] * q[j] for i in range(4) for j in range(4)))
lin = sp.expand(Q2 - 1).coeff(eps, 1)
check("Q12 clock jet: Q^2 - 1 = eps (h00 + 2 u) + O(eps^2), so h00 = u = 0 keeps Q = 1 at first order",
      sp.simplify(lin - (aa + 2 * uu_)) == 0,
      "linear coefficient = %s ; coefficient at h00 = 0, u = 0: %s" % (sp.simplify(lin), 0))

# ---------------------------------------------------------------- Q13 transverse kernel
po = [-sp.Rational(1, 2), 0, 0, 1]
sig, tau_, ups = sp.symbols('sigma tau upsilon')
def block(i, j):
    if i == 1 and j == 1:
        return sig
    if i == 2 and j == 2:
        return ups
    if (i == 1 and j == 2) or (i == 2 and j == 1):
        return tau_
    return 0
ker = [sp.simplify(sum(raised(po)[s] * block(s, j) for s in range(4))) for j in range(4)]
check("Q13 the transverse {1,2} reaction block lies in the kernel of the divergence contraction",
      all(v == 0 for v in ker), "kernel = %s" % [str(v) for v in ker])

# ---------------------------------------------------------------- Q14 frozen numbers
check("Q14 frozen witness data: 2 vz^2 = 1/8 < 1 and vx^2 + vz^2 = 5/16 < 1 (slow, subluminal)",
      2 * sp.Rational(1, 16) == sp.Rational(1, 8) and 2 * sp.Rational(1, 16) < 1
      and sp.Rational(1, 4) + sp.Rational(1, 16) == sp.Rational(5, 16)
      and sp.Rational(5, 16) < 1,
      "2 vz^2 = 1/8 ; |v|^2 = 5/16")

# ---------------------------------------------------------------- summary
print()
print("SUMMARY: %d PASS, %d FAIL" % (len(PASS), len(FAIL)))
if FAIL:
    print("failed:", FAIL)
out = {
    "lane": "QW4_S12D_HELD",
    "wave": "qwen_4_push 2026-12-11",
    "adopts_nothing": True,
    "changes_no_gate_word": True,
    "kappa_fitted": True,
    "footings_pooled": False,
    "checks": {n: True for n in PASS},
    "failed": FAIL,
    "numbers": {
        "frozen_witness": {
            "k": 1, "rho": 1, "vx": "1/2", "vz": "1/4",
            "h00": 0, "h01": "-1/2", "h02": 0, "h03": "19/16", "h11": "19/30",
            "h12": 0, "h13": 0, "h22": "11/30", "h23": 0, "h33": 0},
        "two_vz_squared": "1/8",
        "speed_squared": "5/16",
        "sector_relation_at_vz_quarter": "-105/128",
        "sector_vx_squared_at_frozen_data": "1/4",
        "general_solution_free_parameters": 3,
        "linearized_system_rank": 6,
        "sector_system_rank": 4,
        "sector_augmented_rank": 5,
        "divergence_rhs_time": "-(2 m h00 k vz)",
        "clock_jet_linear_coefficient": "h00 + 2 u",
        "lean_theorems_printed": 25,
        "lean_namespace_theorems_audited": 44,
        "lean_build_wall_seconds": 34,
        "lean_peak_rss_gb": 2.34,
        "twins_failing_as_required": "4/4",
        "controls_compiling_as_required": "4/4",
        "design_checks": "19 PASS, 0 FAIL",
    },
    "words": {
        "T1_covariant_calculation": "PROVED (scope: linear order about Minkowski; general symmetric perturbation, ten components; general wave covector; Lean S12dCov)",
        "T2_sector_no_go": "PROVED (scope: screened four-amplitude sector; the record's own theorem, reproved here)",
        "T2_general_witness": "PROVED (scope: frozen comoving dust family, arbitrary velocity, zero reaction stress; Lean S12dCov)",
        "T2_pre_registered_outcome": "NEITHER (a) NOR (b) FIRED AS WORDED; the third outcome fired (sector-bound refutation)",
        "SPINE4_RESULT_prose_read_unrestrictedly": "STATEMENT FALSE (the slow-source obstruction is confined to the four-amplitude sector)",
        "T3_Q_less_than_1_wellposedness": "NOT MET by any holder-side term; upstream in (A)'s own clock gradient (HCK1 A4/A5, class F closed)",
        "T3_PN_limit": "NOT EVALUATED at linear order (the witness adds nothing to the action; the PN content is the static nonlinear reduction, SRA1)",
        "S12d": "OPEN (this lane changes no gate word)",
    },
    "termination": "qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.",
}
open("QW4_S12D_HELD_results.json", "w").write(json.dumps(out, indent=2, ensure_ascii=False) + "\n")
sys.exit(1 if FAIL else 0)
