#!/usr/bin/env python3
"""
SR_KAPPA / part 4 -- classify every hit, run the independence test, and write numbers.json.

Inputs (all produced by the other scripts in this folder):
    enum_cmax7.json        exhaustive enumeration to complexity 7 (hits, census, null, density)
    sampler_results.json   exact grammar size T(c) + Monte-Carlo hit density
    pysr_results.json      PySR runs (optional; used if present)
    enum_cmax6_b1alt.json  the same enumeration on the alt footing's b1 (optional)

Classification is mechanical, not by eye:

  EXACT-IDENTITY   the expression's value equals the target to 1e-40 (60-digit mpmath).
                   These are algebraic rewrites of the target written into the grammar's atoms.
  CORRIDOR         the expression is  t (+|-|*|/) eps  where the target appears *verbatim* as a
                   subexpression (detected by evaluating the children: one child equals t to
                   1e-40) and eps carries the 1e-6 error.  The hit is the target plus padding.
  NUMEROLOGY       everything else: a numerical coincidence with no exact identity and no
                   verbatim target.

The independence test is the record's (KAPPA_ACTION section 8, P21): set the law's kappa to 0.4
and ask whether the prediction moves or is killed.  The grammar contains no kappa_law leaf, so
d(prediction)/d(kappa_law) = 0 identically for every expression in it -- a fact recorded here
and used in the report.  What actually discriminates is the *structure* the expression is a
rewrite of; the record's structures are tested in section 5 of the output.

No network.
"""
import json
import math
import os
import sys

import mpmath as mp

from sr_kappa_enum import (
    TARGETS, B1_CAN, B1_ALT, B2_CAN, Z, PI, OMEGA_L, G, C, MPC, HBAR, A0_CAN, A0_ALT,
    RHO_CAN, RECORD_CENSUS, Z_BRIEF, Z_HORIZON,
)

HERE = os.path.dirname(os.path.abspath(__file__))
mp.mp.dps = 60

ATOM_MP = {
    "2": mp.mpf(2),
    "pi": mp.pi,
    "e": mp.e,
    "Z": mp.sqrt(32 * mp.pi / 3),
    "8pi/3": 8 * mp.pi / 3,
    "32pi/3": 32 * mp.pi / 3,
    "4pi": 4 * mp.pi,
    "1": mp.mpf(1),
    "Omega_L": mp.mpf("0.685"),
}


def atom_value(name, b1=B1_CAN):
    if name == "b1":
        return mp.mpf(repr(b1))
    return ATOM_MP[name]


def ev(node, b1=B1_CAN):
    t = node[0]
    if t == "leaf":
        return atom_value(node[1], b1)
    if t == "pow":
        v = ev(node[1], b1)
        n = node[2]
        if v == 0 and n < 0:
            return None
        return v ** n
    if t in ("sqrt", "log", "exp"):
        v = ev(node[1], b1)
        if v is None:
            return None
        try:
            if t == "sqrt":
                return mp.sqrt(v) if v >= 0 else None
            if t == "log":
                return mp.log(v) if v > 0 else None
            return mp.exp(v) if abs(v) < 700 else None
        except (ValueError, ZeroDivisionError):
            return None
    a = ev(node[1], b1)
    if a is None:
        return None
    b = ev(node[2], b1)
    if b is None:
        return None
    if t == "+":
        return a + b
    if t == "-":
        return a - b
    if t == "*":
        return a * b
    if t == "/":
        return a / b if b != 0 else None
    return None


def has_b1(node):
    if node[0] == "leaf":
        return node[1] == "b1"
    if node[0] == "pow":
        return has_b1(node[1])
    if node[0] in ("sqrt", "log", "exp"):
        return has_b1(node[1])
    return has_b1(node[1]) or has_b1(node[2])


def children(node):
    if node[0] == "leaf":
        return []
    if node[0] == "pow":
        return [node[1]]
    if node[0] in ("sqrt", "log", "exp"):
        return [node[1]]
    return [node[1], node[2]]


def unary_preimage(kind, t, n=None):
    """Value x such that f(x) = t (for the inverse-root corridor test)."""
    try:
        if kind == "sqrt":
            return t * t
        if kind == "log":
            return mp.e ** t
        if kind == "exp":
            return mp.log(t)
        if kind == "pow":
            if n == 0:
                return None
            if t == 0:
                return mp.mpf(0)
            return t ** (mp.mpf(1) / n)
    except (ValueError, ZeroDivisionError):
        return None
    return None


def preimage_binary(op, this_side, other):
    """Value x such that op(x, other) = target, or op(other, x) = target.

    this_side = 'A' means the unknown is the left child of ('-',A,B) or ('/',A,B)."""
    t = TARGET_MP
    if op == "+":
        return t - other
    if op == "-":
        return (t + other) if this_side == "A" else (other - t)
    if op == "*":
        return t / other if other != 0 else None
    if op == "/":
        if this_side == "A":
            return t * other
        return (other / t) if t != 0 else None
    return None


# exact targets: the floats in TARGETS are correctly-rounded decimals, but an exact identity
# must be compared with the *exact* number, otherwise sqrt(8pi/3)/(2pi) is "off" by 9e-18.
TARGET_EXACT = {
    "kappa_law": mp.mpf(1) / 2,
    "kappa_2pi": mp.sqrt(8 * mp.pi / 3) / (2 * mp.pi),
}

TARGET_MP = mp.mpf("0.5")
SIMPLE = None


def simple_values(b1=B1_CAN):
    """Values reachable at expression complexity <= 2: the named constants plus one operation.

    "A named constant nudged by eps" generalises to "a simple constant nudged by eps", because
    the target's own defining formula may use sqrt(e), sqrt(2), 2^-1, ... rather than a bare atom.
    """
    from sr_kappa_enum import generate
    lv = generate(2, b1, verbose=False)
    out = []
    seen = set()
    for c in (1, 2):
        for k in lv[c]:
            v = k / 1e10
            if v not in seen:
                seen.add(v)
                out.append(mp.mpf(repr(v)))
    return out


def perturbed(node, rel=1e-4):
    """Is some atom displaced by <= rel (relative) somewhere in the tree?

    This is the operational form of the padding mechanism: the hit is the target's own
    defining formula with one named constant nudged by an explicit small quantity
    (1/(2+eps), Z/(4pi-eps), exp(eps)/2, log(sqrt(e+eps)), ...)."""
    av = SIMPLE
    stack = [node]
    best = None
    while stack:
        nd = stack.pop()
        for ch in children(nd):
            cv = ev(ch)
            if cv is None:
                continue
            for a in av:
                if a == 0:
                    continue
                d = abs(cv - a)
                rd = d / abs(a)
                if rd > mp.mpf("1e-40") and (best is None or rd < best):
                    best = rd
            stack.append(ch)
    if best is None:
        return False, None
    return (best <= rel), float(best)


def classify(node, target, tol=1e-6, exact=None):
    """Return (class, detail) for one expression against one target."""
    global TARGET_MP
    TARGET_MP = mp.mpf(exact) if exact is not None else mp.mpf(repr(target))
    t = TARGET_MP
    v = ev(node)
    if v is None:
        return "INVALID", {}
    delta = v - t
    ad = abs(delta)
    if ad > tol:
        return "MISS", dict(value=float(v), delta=float(delta))
    base = "MEASURED" if has_b1(node) else "PURE"
    if ad < mp.mpf("1e-40"):
        return "EXACT-IDENTITY", dict(value=float(v), delta=float(delta), base=base)

    # --- corridor at the root: does one child sit at the exact pre-image of the target
    #     given the other child?  (this covers  t + eps,  t*(1+eps),  Z/(4pi + eps), ...)
    if node[0] in ("+", "-", "*", "/"):
        a = ev(node[1])
        b = ev(node[2])
        if a is not None and b is not None:
            for side, child_val, other in (("A", a, b), ("B", b, a)):
                pre = preimage_binary(node[0], side, other)
                if pre is None:
                    continue
                err = abs(child_val - pre)
                if err <= max(mp.mpf("1e-30"), abs(pre) * mp.mpf("1e-12")):
                    return "CORRIDOR", dict(value=float(v), delta=float(delta), base=base,
                                            mechanism="%s: one child is the exact pre-image of "
                                                      "the target, displaced by %.2e"
                                                      % (node[0], float(err)),
                                            perturbation=float(err))
    # --- corridor through a unary root
    if node[0] in ("sqrt", "log", "exp", "pow"):
        n = node[2] if node[0] == "pow" else None
        pre = unary_preimage(node[0], t, n)
        cv = ev(node[1])
        if pre is not None and cv is not None:
            err = abs(cv - pre)
            if err <= max(mp.mpf("1e-30"), abs(pre) * mp.mpf("1e-12")):
                return "CORRIDOR", dict(value=float(v), delta=float(delta), base=base,
                                        mechanism="inverse-root corridor (%s)" % node[0],
                                        perturbation=float(err))
    # --- nested: if a child is itself the target to 1e-40, that is the padding case
    for ch in children(node):
        cv = ev(ch)
        if cv is not None and abs(cv - t) < mp.mpf("1e-40"):
            return "CORRIDOR", dict(value=float(v), delta=float(delta), base=base,
                                    mechanism="target is a verbatim child (%s)" % node[0],
                                    perturbation=abs(float(delta)))
    # --- perturbed identity: a named constant nudged somewhere in the tree
    isp, eps = perturbed(node)
    if isp:
        return "PERTURBED", dict(value=float(v), delta=float(delta), base=base,
                                 mechanism="a simple constant is displaced by %.2e (relative)" % eps,
                                 perturbation=eps, perturb_rel=eps)
    return "NUMEROLOGY", dict(value=float(v), delta=float(delta), base=base,
                              perturb_rel=eps)


def simplish(node):
    """A human-readable 'target + eps' reading when the root is x +/- y with x == target."""
    return None


def load(name):
    p = os.path.join(HERE, name)
    if not os.path.exists(p):
        return None
    return json.load(open(p))


def record_value_table():
    """Every number the record's kappa ledger names, with its footing status."""
    return [
        dict(name="kappa_law / S1' Tangherlini at R*", value=0.5, footing="both",
             status="the target; S1' excluded geometrically (A_Lambda = 32pi^2 > 12pi)"),
        dict(name="kappa_GHY = Z_brief/(4 pi)", value=float(TARGETS["kappa_2pi"]), footing="both",
             status="the target; the one coefficient-free number in the record (S1, P-T)"),
        dict(name="kappa_alt = 1/(2 sqrt(Omega_L))", value=1.0 / (2 * math.sqrt(OMEGA_L)),
             footing="alt", status="identity, Omega_L measured"),
        dict(name="kappa = 1 (perfect-fluid channel count)", value=1.0, footing="both",
             status="excluded at 6.1 sigma canonical / 8.4 sigma alt"),
        dict(name="Verlinde Z_h/6", value=float(Z_HORIZON / 6), footing="both",
             status="horizon census row; needs Omega_L"),
        dict(name="Verlinde published H0 form", value=float(Z_HORIZON / (6 * math.sqrt(OMEGA_L))),
             footing="both", status="horizon census row; Omega_L measured"),
        dict(name="Tangherlini at r=L (N=1/2)", value=float(Z_HORIZON / 2), footing="both",
             status="excluded at 24.5 sigma"),
        dict(name="quarter equipartition (N=1/4)", value=float(Z_HORIZON / 4), footing="both",
             status="excluded at 5.2 sigma"),
        dict(name="Newtonian ball at R* (4pi/3)", value=float(4 * PI / 3), footing="both",
             status="excluded at 97.8 sigma"),
        dict(name="null fluid c_B=1 (3/5)", value=0.6, footing="both", status="MENU"),
        dict(name="null fluid c_B=2 (3/7)", value=3.0 / 7.0, footing="both",
             status="MENU, 0.12 sigma canonical — recorded so nobody quotes it"),
        dict(name="DEC-saturating c_B=2 (3/11)", value=3.0 / 11.0, footing="both", status="MENU"),
        dict(name="2 pi G rho_DE/H0^2 = 3 Omega_L/4", value=3 * OMEGA_L / 4, footing="both",
             status="integer-exponent monomial, 2.7% off the law"),
        dict(name="D = 64 pi", value=float(64 * PI), footing="both",
             status="the D-language form of kappa = 1/2"),
        dict(name="32 pi", value=float(32 * PI), footing="both",
             status="Lambda l0^2 at kappa = 1/2"),
        dict(name="24 pi^2", value=float(24 * PI * PI), footing="both",
             status="D implied by the GHY reading (kappa = 0.4607)"),
    ]


def independence_table():
    """The record's P21 table, recomputed here for kappa_law in {0.5, 0.4}."""
    rows = []
    k = 0.5
    k2 = 0.4
    rows.append(dict(structure="S1 GHY / dS thermal scale (a0 = c^2/(2 pi L_dS))",
                     prediction_at_0_5=float(math.sqrt(8 * PI / 3) / (2 * PI)),
                     prediction_at_0_4=float(math.sqrt(8 * PI / 3) / (2 * PI)),
                     moves=False,
                     verdict="fixed prediction: kills kappa_law = 0.4 (15.5% high), and is the "
                             "record's known 0.4607 — not new"))
    rows.append(dict(structure="S1' Tangherlini at R* = sqrt(8 pi/Lambda) (a0 = c^2/(2R*))",
                     prediction_at_0_5=0.5, prediction_at_0_4=0.5, moves=False,
                     verdict="fixed prediction of 1/2 with no chosen constant; EXCLUDED "
                             "geometrically (KAPPA_HORIZON 7.3, KAPPA_ACTION P8)"))
    rows.append(dict(structure="S3b four-form: Z/beta^2 = 2/kappa^2 - 2b",
                     prediction_at_0_5=float(2 / k ** 2 - 0.0360),
                     prediction_at_0_4=float(2 / k2 ** 2 - 0.0360), moves=True,
                     verdict="moves -> the free coupling absorbs any kappa_law: MENU, not a clue"))
    rows.append(dict(structure="boundary wall: L/l = kappa/(2 pi)",
                     prediction_at_0_5=float(k / (2 * PI)),
                     prediction_at_0_4=float(k2 / (2 * PI)), moves=True,
                     verdict="moves -> one free scale: TRADE"))
    rows.append(dict(structure="channel count kappa = 1/(1+eps)",
                     prediction_at_0_5=1.0, prediction_at_0_4=1.0, moves=False,
                     verdict="fixed prediction, kills 0.4 and kills 1/2: excluded at 6.1/8.4 sigma"))
    rows.append(dict(structure="GF2 SIS ratio sigma^2/v_flat^2 = 1/2",
                     prediction_at_0_5=0.5, prediction_at_0_4=0.5, moves=False,
                     verdict="does not move and does not kill 0.4 (it is not a kappa at all): "
                             "naming identification"))
    rows.append(dict(structure="definition trap a0^2 = -G T^mu_mu/16 (rho = 4a0^2/G)",
                     prediction_at_0_5=0.5, prediction_at_0_4=0.4, moves=True,
                     verdict="moves with kappa_law by construction: renaming, derivative 1"))
    rows.append(dict(structure="any expression in THIS grammar",
                     prediction_at_0_5=None, prediction_at_0_4=None, moves=False,
                     verdict="the grammar has no kappa_law leaf: d/d(kappa_law) = 0 identically. "
                             "Independence is passed vacuously and therefore cannot discriminate; "
                             "the structure axis does all the work."))
    return rows


def footing_table():
    tab = []
    for tag, a0, rho, h0 in [
        ("canonical (rho_DE from a0 = (1/2)c sqrt(G rho), H0 Planck 67.4)", A0_CAN, RHO_CAN,
         67.4e3 / MPC),
        ("canonical, H0 SH0ES 73.0", A0_CAN, RHO_CAN, 73.0e3 / MPC),
        ("alt (rho_crit = 8.532892e-27), H0 Planck 67.4", A0_ALT, 8.532892e-27, 67.4e3 / MPC),
        ("alt, H0 SH0ES 73.0", A0_ALT, 8.532892e-27, 73.0e3 / MPC),
    ]:
        b1 = G * rho / h0 ** 2
        b2 = h0 ** 4 * HBAR / (C ** 5 * rho)
        tab.append(dict(footing=tag, a0=a0, rho=rho, H0=h0, b1=b1, b2=b2,
                        kappa_from_law=float(a0 / (C * math.sqrt(G * rho)))))
    return tab



# ---------------------------------------------------------------------------------------------
# The 20 rows quoted in REPORT.md.  Every value is looked up from the machine output (never
# typed in by hand): target hits from enum_cmax7.json, census rows from its census block.
BEST20 = [
    # (expr, target, class, structure, independence)
    ("(1/2)", "kappa_law", "EXCLUDED",
     "S1': Tangherlini surface gravity at R* = sqrt(8 pi/Lambda) (a0 = c^2/2R*)",
     "fixed; kills 0.4; but R* is 2.894 L_dS outside the dS horizon -> EXCLUDED by k05 H1"),
    ("(Z / 4pi)", "kappa_2pi", "EXCLUDED",
     "S1: GHY / de Sitter thermal scale (a0 = c^2/(2 pi L_dS))",
     "fixed; kills 0.4; the record's one coefficient-free number, already reported"),
    ("(Z * (1/4pi))", "kappa_2pi", "TAUTOLOGY", "algebraic alias of S1 -- same number",
     "d/dkappa_law = 0 (grammar has no kappa_law)"),
    ("(1/sqrt((4pi / Z))^2)", "kappa_2pi", "TAUTOLOGY", "algebraic alias of S1",
     "d/dkappa_law = 0"),
    ("((1/2) + (1/32pi/3^4))", "kappa_law", "NUMEROLOGY",
     "target + eps with eps = (32pi/3)^-4 = 7.93e-7, a grammar atom raised to -4",
     "moves only with eps, not with kappa_law"),
    ("(1/(2 + (1/32pi/3^4)))", "kappa_law", "NUMEROLOGY",
     "1/(2 + eps): the law's own formula with the atom 2 nudged",
     "d/dkappa_law = 0"),
    ("(Z / (4pi - (1/32pi/3^4)))", "kappa_2pi", "NUMEROLOGY",
     "S1's formula with 4 pi nudged by (32pi/3)^-4",
     "d/dkappa_law = 0"),
    ("(exp((1/32pi/3^4)) / 2)", "kappa_law", "NUMEROLOGY",
     "1/2 times exp(eps) = 1/2 (1 + 7.9e-7)",
     "d/dkappa_law = 0"),
    ("log((sqrt(e) - (1/32pi/3^4)))", "kappa_law", "NUMEROLOGY",
     "1/2 = log(sqrt(e)), argument nudged by eps",
     "d/dkappa_law = 0"),
    ("(1/(sqrt(2) - (1/32pi/3^4))^2)", "kappa_law", "NUMEROLOGY",
     "1/2 = 1/(sqrt2)^2, argument nudged by eps",
     "d/dkappa_law = 0"),
    ("(Z / log((exp(4pi) - b1)))", "kappa_2pi", "NUMEROLOGY",
     "S1's formula with pi nudged by b1/(4 pi e^{4 pi}) -- uses the measured b1",
     "measured constant; no kappa_law dependence"),
    ("(Z / (b1 / (b1 / 4pi)))", "kappa_2pi", "TAUTOLOGY",
     "algebraic alias of S1 by padding with b1/b1 (measured constant cancels)",
     "d/dkappa_law = 0"),
    ("(1/(2 * sqrt(Omega_L)))", "CENSUS:kappa_alt", "NUMEROLOGY",
     "the alt-footing kappa = 1/(2 sqrt(Omega_L)); Omega_L measured",
     "moves with Omega_L, not with kappa_law"),
    ("(8pi/3 / Z)", "CENSUS:tangherlini_L", "NUMEROLOGY",
     "Tangherlini at r = L_dS (N = 1/2): Z_horizon/2 = 1.4472",
     "fixed; excluded at 24.5 sigma"),
    ("(8pi/3 / 2)", "CENSUS:newton", "NUMEROLOGY",
     "Newtonian ball of vacuum at R*: 4 pi/3 = 4.1888",
     "fixed; excluded at 97.8 sigma"),
    ("(Z / log((1/(1/e^4)^3)))", "CENSUS:verlinde", "NUMEROLOGY",
     "Verlinde 1/6 on the dS horizon: Z_h/6 = Z_brief/12 = 0.48240",
     "fixed; 3.5% below 1/2, 1.3 sigma from the data"),
    ("(pi / (8pi/3 - pi))", "CENSUS:3_5", "NUMEROLOGY",
     "null-fluid source, c_B = 1: 3/5 = 0.600",
     "MENU -- the c_B convention moves it"),
    ("(pi / (pi + 8pi/3))", "CENSUS:3_11", "NUMEROLOGY",
     "DEC-saturating source, c_B = 2: 3/11 = 0.2727",
     "MENU"),
    ("(1/(2 - (1/log((1/e^3)))))", "CENSUS:3_7", "NUMEROLOGY",
     "null-fluid source, c_B = 2: 3/7 = 0.42857",
     "MENU -- 0.12 sigma from the canonical measurement; recorded so nobody quotes it"),
    ("(sqrt(8pi/3) / 4pi)", "CENSUS:z_slip", "NUMEROLOGY",
     "the Z-collision slip: kappa_GHY written with Z_horizon instead of Z_brief",
     "arithmetic error, not a number"),
]

CENSUS_KEY = {
    "CENSUS:kappa_alt": "kappa_alt footing = 1/(2 sqrt(Omega_L))",
    "CENSUS:tangherlini_L": "Tangherlini at r=L (N=1/2) = Z_h/2 = Z_brief/4",
    "CENSUS:newton": "Newtonian ball at R* (4 pi/3)",
    "CENSUS:verlinde": "Verlinde Z_h/6 (dS horizon 1/6) = Z_brief/12",
    "CENSUS:3_5": "null fluid c_B=1 (3/5)",
    "CENSUS:3_11": "DEC-saturating c_B=2 (3/11)",
    "CENSUS:3_7": "null fluid c_B=2 (3/7)",
    "CENSUS:z_slip": "the Z-collision slip: kappa_GHY with Z_horizon/(4 pi)",
}


def build_best20(enum, cls):
    hit_by = {(h["expr"], h["target"]): h for h in enum["hits"]}
    cen_by = {c["label"]: c for c in (enum.get("census") or [])}
    rows = []
    for i, (expr, tgt, klass, structure, indep) in enumerate(BEST20, 1):
        if tgt.startswith("CENSUS:"):
            c = cen_by.get(CENSUS_KEY[tgt])
            if not c:
                rows.append(dict(rank=i, expr=expr, target=tgt, klass=klass, missing=True))
                continue
            rows.append(dict(rank=i, expr=expr, target=tgt, klass=klass, structure=structure,
                             independence=indep, complexity=c["complexity"],
                             value=c["value"], abs_err=c["abs_err"], leaves=c["leaves"],
                             base=("measured" if c["kind"] == "measured" else "pure")))
        else:
            h = hit_by.get((expr, tgt))
            if not h:
                rows.append(dict(rank=i, expr=expr, target=tgt, klass=klass, missing=True))
                continue
            rows.append(dict(rank=i, expr=expr, target=tgt, klass=klass, structure=structure,
                             independence=indep, complexity=h["complexity"], value=h["value"],
                             abs_err=h["abs_err"], leaves=h["leaves"],
                             base=("measured" if h["kind"] == "measured" else "pure")))
    return rows


def structural_checks():
    """Exact checks that the report leans on (sympy, exact; no floats)."""
    import sympy as sp
    pi = sp.pi
    Zb = sp.sqrt(32 * pi / 3)
    Zh = sp.sqrt(8 * pi / 3)
    checks = {}
    checks["Z_brief_over_2_equals_Z_horizon"] = bool(sp.simplify(Zb / 2 - Zh) == 0)
    checks["kappa_GHY_two_forms"] = bool(sp.simplify(Zb / (4 * pi) - Zh / (2 * pi)) == 0)
    checks["kappa_GHY_sq"] = str(sp.simplify((Zh / (2 * pi)) ** 2))
    checks["kappa_half_minus_kappa_GHY"] = str(sp.simplify(sp.Rational(1, 2) - Zh / (2 * pi)))
    checks["kappa_half_over_kappa_GHY"] = str(sp.simplify((sp.Rational(1, 2)) / (Zh / (2 * pi))))
    p_sym = sp.symbols("p", positive=True)
    sol = sp.solve(sp.Eq(sp.sqrt(8 * p_sym / 3) / (2 * p_sym), sp.Rational(1, 2)), p_sym)
    checks["pi_needed_for_half"] = [str(x) for x in sol]
    checks["pi_8_3_gives_half"] = bool(sp.simplify(
        (sp.sqrt(8 * sp.Rational(8, 3) / 3) / (2 * sp.Rational(8, 3)) - sp.Rational(1, 2))) == 0)
    # dimension matrix of (G, c, H0, rho, hbar) in (M, L, T); rank and null space
    M = sp.Matrix([
        [-1, 3, -2],   # G
        [0, 1, -1],    # c
        [0, 0, -1],    # H0
        [1, -3, 0],    # rho
        [1, 2, -1],    # hbar
    ])
    checks["dim_matrix_rank"] = int(M.rank())
    ns = M.T.nullspace()   # left null space: exponent vectors of the dimensionless monomials
    checks["dim_nullspace"] = len(ns)
    checks["dim_nullspace_basis"] = [str(v.T) for v in ns]
    # the two invariants the null space predicts: check they are b1 and b2
    b1_sym = sp.symbols("G") * sp.symbols("rho") / sp.symbols("H0") ** 2
    checks["b1_components"] = str(ns[0].T) if ns else None
    checks["b2_components"] = str(ns[1].T) if len(ns) > 1 else None
    # padding witness: the perturbation used by the corridor
    eps = (32 * pi / 3) ** -4
    checks["padding_eps_4"] = float(eps)
    checks["padding_eps_4_under_1e-6"] = bool(float(eps) < 1e-6)
    checks["padding_eps_8"] = float((32 * pi / 3) ** -8)
    return checks


def main():
    global SIMPLE
    SIMPLE = simple_values()
    enum = load("enum_cmax7.json")
    samp = load("sampler_results.json")
    pysr = load("pysr_results.json")
    enum_alt = load("enum_cmax6_b1alt.json")

    if enum is None:
        print("enum_cmax7.json missing -- run sr_kappa_enum.py first")
        return 2

    out = dict(
        targets=TARGETS,
        constants=dict(Z_brief=float(Z_BRIEF), Z_horizon=float(Z_HORIZON),
                       Omega_L=OMEGA_L, b1_can=B1_CAN, b1_alt=B1_ALT, b2_can=B2_CAN,
                       G=G, c=C, Mpc=MPC, hbar=HBAR),
        footings=footing_table(),
        record_values=record_value_table(),
        independence=independence_table(),
        enumeration=dict(cmax=enum["cmax"], n_distinct_values=enum["n_distinct_values"],
                         value_counts_by_complexity=enum["value_counts_by_complexity"],
                         tol=enum["tol"]),
        census=enum.get("census"),
        null=enum.get("null"),
        density=enum.get("density"),
    )

    # ---------------- classify every enumerated hit
    cls = []
    for h in enum["hits"]:
        node = h["node"]
        c, d = classify(node, h["target_value"], exact=TARGET_EXACT[h["target"]])
        row = dict(target=h["target"], complexity=h["complexity"], expr=h["expr"],
                   klass=c, leaves=h["leaves"], base=("measured" if h["kind"] == "measured" else "pure"))
        row.update({k: v for k, v in d.items()})
        cls.append(row)

    counts = {}
    for r in cls:
        key = (r["target"], r["klass"])
        counts[str(key)] = counts.get(str(key), 0) + 1
    out["hit_classification"] = cls
    rels = sorted(r.get("perturb_rel") for r in cls if r.get("perturb_rel") is not None)
    out["perturb_rel_history"] = rels
    if rels:
        import bisect
        print("\n  smallest relative displacement to a simple constant, per hit:")
        for thr in (1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4):
            print("    <= %.0e : %d of %d hits" % (thr, bisect.bisect_right(rels, thr), len(rels)))
        print("    median %.2e   max %.2e" % (rels[len(rels)//2], rels[-1]))
    out["hit_counts"] = counts
    print("=" * 100)
    print("SR_KAPPA hit classification (exhaustive, complexity <= %d)" % enum["cmax"])
    print("=" * 100)
    for k in sorted(counts):
        print("  %-40s %d" % (k, counts[k]))

    # exact identities, deduplicated by value
    exact = {}
    for r in cls:
        if r["klass"] == "EXACT-IDENTITY":
            exact.setdefault((r["target"], round(r["value"], 15)), []).append(r)
    print("\n  exact identities (value to 1e-40), grouped by value:")
    for (t, v), rows in sorted(exact.items()):
        print("    %-12s %.17g   %d expression(s); simplest C=%d: %s"
              % (t, v, len(rows), min(x["complexity"] for x in rows),
                 min(rows, key=lambda z: z["complexity"])["expr"]))
    out["exact_identity_groups"] = [
        dict(target=t, value=v, n=len(rows),
             simplest=min(rows, key=lambda z: z["complexity"])["expr"],
             simplest_complexity=min(x["complexity"] for x in rows))
        for (t, v), rows in sorted(exact.items())]

    corridor = [r for r in cls if r["klass"] == "CORRIDOR"]
    numer = [r for r in cls if r["klass"] == "NUMEROLOGY"]
    print("\n  corridor hits (target appears verbatim as a subexpression): %d" % len(corridor))
    print("  numerology hits (no exact identity, no verbatim target):      %d" % len(numer))
    for r in numer[:20]:
        print("    C=%d %-12s %-46s err %.2e" % (r["complexity"], r["target"], r["expr"],
                                                 abs(r["delta"])))
    out["corridor_count"] = len(corridor)
    out["numerology_count"] = len(numer)
    out["numerology_examples"] = numer[:40]

    # smallest perturbation achieved by a corridor hit
    if corridor:
        best = min(corridor, key=lambda r: abs(r["delta"]))
        print("\n  smallest corridor perturbation: %.3e  (%s, C=%d)"
              % (abs(best["delta"]), best["expr"], best["complexity"]))
        out["smallest_corridor"] = dict(delta=abs(best["delta"]), expr=best["expr"],
                                        complexity=best["complexity"])
        # per complexity, the smallest perturbation
        per = {}
        for r in corridor:
            c = r["complexity"]
            if c not in per or abs(r["delta"]) < per[c]:
                per[c] = abs(r["delta"])
        out["smallest_corridor_by_complexity"] = {str(k): float(v) for k, v in sorted(per.items())}
        print("  smallest |delta| by complexity: " + json.dumps(out["smallest_corridor_by_complexity"]))

    # ---------------- sampler: grammar size and numerology floor
    if samp:
        out["grammar_size"] = samp["tree_counts"]
        out["mc_density"] = samp["density"]
        print("\n  grammar size T(c) and Monte-Carlo expected hits within 1e-6:")
        for c in sorted(samp["tree_counts"], key=int):
            row = samp["density"].get(c, {})
            print("    c=%2s  T=%s   P=%.2e   E[hits]=%.3e"
                  % (c, "{:,}".format(samp["tree_counts"][c]), row.get("P_hit_1e-6", 0),
                     row.get("expected_hits", 0)))

    # ---------------- PySR
    if pysr:
        out["pysr"] = dict(hits=pysr["hits"],
                           runs=[dict(tag=r["tag"], target=r["target"], n_features=r["n_features"])
                                 for r in pysr["runs"]])
        print("\n  PySR validated hits within 1e-6: %d" % len(pysr["hits"]))
        for h in pysr["hits"][:20]:
            print("    C=%d %-12s %-40s err %.2e" % (h["complexity"], h["target"],
                                                     h["equation"], h["abs_err"]))

    # ---------------- alt footing b1
    if enum_alt:
        out["alt_footing_run"] = dict(b1=enum_alt["b1"], cmax=enum_alt["cmax"],
                                      n_hits=len(enum_alt["hits"]),
                                      n_distinct_values=enum_alt["n_distinct_values"],
                                      hit_exprs=[h["expr"] for h in enum_alt["hits"]][:200])
        print("\n  alt-footing b1 run: b1=%.10f, C<=%d, hits=%d"
              % (enum_alt["b1"], enum_alt["cmax"], len(enum_alt["hits"])))

    # ---------------- headline block: every number the report quotes
    per_target = {}
    for tn in TARGETS:
        rows = [r for r in cls if r["target"] == tn]
        per_target[tn] = dict(
            n=len(rows),
            by_class={k: sum(1 for r in rows if r["klass"] == k)
                      for k in ("EXACT-IDENTITY", "CORRIDOR", "PERTURBED", "NUMEROLOGY")},
            by_complexity={str(c): sum(1 for r in rows if r["complexity"] == c)
                           for c in sorted({r["complexity"] for r in rows})},
            simplest=min(rows, key=lambda r: r["complexity"])["expr"] if rows else None,
            simplest_complexity=min((r["complexity"] for r in rows), default=None),
        )
    out["census_counts"] = enum.get("census_counts")
    out["headline"] = dict(
        n_hits_total=len(cls),
        per_target=per_target,
        classes={k: sum(1 for r in cls if r["klass"] == k)
                 for k in ("EXACT-IDENTITY", "CORRIDOR", "PERTURBED", "NUMEROLOGY")},
        n_distinct_values=enum["n_distinct_values"],
        checks=structural_checks(),
        value_counts_by_complexity=enum["value_counts_by_complexity"],
        T12=samp["tree_counts"]["12"] if samp else None,
        expected_hits_at_12=samp["density"]["12"]["expected_hits"] if samp else None,
        P_hit_at_12=samp["density"]["12"]["P_hit_1e-6"] if samp else None,
        null_C7=(enum["null"]["cumulative"]["7"] if enum.get("null") else None),
        perturb_rel_median=(rels[len(rels) // 2] if rels else None),
        perturb_rel_max=(rels[-1] if rels else None),
        n_within_1e_9=sum(1 for x in rels if x <= 1e-9),
        pysr_n_hits=len(pysr["hits"]) if pysr else None,
        alt_b1_hits=len(enum_alt["hits"]) if enum_alt else None,
        can_b1_hits_c6=sum(1 for h in enum["hits"] if h["complexity"] <= 6),
    )

    b20 = build_best20(enum, cls)
    out["best20"] = b20
    print("\n  BEST 20 (markdown):")
    print("  | # | expression | target | value | err | C | class |")
    for r in b20:
        if r.get("missing"):
            print("  | %d | %s | %s | MISSING | | | %s |" % (r["rank"], r["expr"], r["target"], r["klass"]))
        else:
            print("  | %d | `%s` | %s | %.10g | %.1e | %d | %s |"
                  % (r["rank"], r["expr"], r["target"], r["value"], r["abs_err"],
                     r["complexity"], r["klass"]))

    path = os.path.join(HERE, "numbers.json")
    json.dump(out, open(path, "w"), indent=1)
    print("\n  wrote %s" % path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
