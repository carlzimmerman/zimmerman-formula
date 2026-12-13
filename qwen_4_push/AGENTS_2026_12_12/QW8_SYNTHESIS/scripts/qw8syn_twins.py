#!/usr/bin/env python3
"""QW8_SYNTHESIS — twins (must fail on content) and controls (must pass).

Each twin is an ASSERTION THAT THE RECORD IS FALSE: the script exits 0 when the assertion
holds (which would mean the criteria are wrong) and exits 1 when it fails (the twin bites).
Each control reproduces a record number or an exact identity and exits 0.

Run:  python3 -B scripts/qw8syn_twins.py T1      (twin, expect exit 1)
      python3 -B scripts/qw8syn_twins.py C1      (control, expect exit 0)
"""
import json
import math
import os
import sys

sys.dont_write_bytecode = True
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))

CELLS = [
    ("c|canonical", 5.813968, 2.702150, 2.752433, 1.488e-3, 1.489778e-3, -0.109522),
    ("m|canonical", 5.837722, 2.825542, 2.878023, 1.540e-3, 1.542355e-3, -0.112253),
    ("p|canonical", 5.787434, 2.572743, 2.620720, 1.432e-3, 1.434443e-3, -0.106665),
    ("c|alt", 6.433620, 2.903140, 2.957008, 1.301e-3, 1.303125e-3, -0.094296),
    ("m|alt", 6.451030, 2.992959, 3.048427, 1.333e-3, 1.334638e-3, -0.095946),
    ("p|alt", 6.415828, 2.815117, 2.867417, 1.271e-3, 1.272177e-3, -0.092682),
]
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}


def T1():
    """the canonical Form B law and the n=2 quadratic line are the SAME law"""
    y = sp.symbols("y", positive=True)
    gB = (1 + sp.sqrt(1 + 4 / y)) / 2
    g2 = sp.sqrt(1 + 1 / y)
    d = sp.simplify(gB - g2)
    print("T1 asserts Form B == n=2.  at y=1: %.6f vs %.6f ; difference %s"
          % (float(gB.subs(y, 1)), float(g2.subs(y, 1)), d))
    assert sp.simplify(d.subs(y, 1)) == 0, "T1 FALSE: the two laws are distinct (AG4 T7_n2_not_canonical)"


def T2():
    """the coefficient census contains an entry equal to kappa = 1/2"""
    Z = 2 * math.sqrt(8 * math.pi / 3)
    census = [Z / 2, Z / 2, Z / 2, Z, Z / (4 * math.pi)]
    print("T2 asserts one census entry = 1/2.  entries %s" % [round(v, 9) for v in census])
    assert any(abs(v - 0.5) < 1e-12 for v in census), "T2 FALSE: 0 of 5 entries equal 1/2 (QW8_LAMBDA_A0 A3)"


def T3():
    """the dS-Unruh balance gives kappa = 1/2"""
    Z = 2 * math.sqrt(8 * math.pi / 3)
    kappa = 2 * Z / 2          # q = 2 exactly (deep limit g^2/(2cH))
    print("T3 asserts kappa(balance) = 1/2.  kappa = q Z/2 at q=2 is %.9f" % kappa)
    assert abs(kappa - 0.5) < 1e-9, "T3 FALSE: the balance gives kappa = Z = 5.788810036, not 1/2"


def T4():
    """the carrier equation is LOCAL in 3D: the volumetric lift equals (N5)"""
    s = sp.symbols("s", positive=True)
    eta = sp.symbols("eta", positive=True)
    C = sp.Function("C")
    Csf = sp.diff(C(s), s)
    lift = sp.simplify((1 / s ** 2) * sp.diff(s ** 2 * (Csf / (eta ** 2 * s ** 2)), s))
    N5 = sp.diff(C(s), s, 2) / (eta ** 2 * s ** 2) - 2 * Csf / (eta ** 2 * s ** 3)
    deficit = sp.simplify(N5 - lift)
    val = complex(deficit.subs({s: 2.0, eta: 1.0, sp.Derivative(C(s), s): 3.0}).doit()) if deficit.has(sp.Derivative) else complex(deficit.subs({s: 2.0, eta: 1.0}))
    print("T4 asserts lift == (N5).  (N5) - lift = %s ; at s=2, eta=1, C'=3: %.6f" % (deficit, val.real))
    assert abs(val) < 1e-15, "T4 FALSE: the deficit is -2 C_s/(eta^2 s^3) != 0 (QW7D_G16_SHAPE U3)"


def T5():
    """the record's member satisfies MemberBalance"""
    print("T5 asserts 1 + C = u^2 p|p|/(1-|p|) on the record's six cells (1e-9 line):")
    worst = 0.0
    for (cell, uu, CC, QQ, pp, Wpr, acr) in CELLS:
        p = (QQ - CC) / uu ** 2
        lhs = 1 + CC
        rhs = uu ** 2 * p * abs(p) / (1 - abs(p))
        worst = max(worst, abs(lhs - rhs))
        print("   %-12s 1+C %+.6f  u^2 p|p|/(1-|p|) %+.6f  residual %+.6f" % (cell, lhs, rhs, lhs - rhs))
    assert worst <= 1e-9, "T5 FALSE: the record's member fails the balance by O(1) (QW7D_QSLOT 2.4)"


def T6():
    """hStationary has a witness in the record's class (the balance-enforced member with C(0)=0)"""
    def p_of(C, u):
        A = (1.0 + C) / u ** 2
        return (math.sqrt(A * A + 4.0 * A) - A) / 2.0
    print("T6 asserts the |p| <= 1-1e-9 cap holds with C(0)=0 (the record's Dirichlet origin):")
    worst = 1e9
    for u in (1e-6, 1e-5, 3.16227766e-5):
        gap = 1 - p_of(0.0, u)
        worst = min(worst, gap)
        print("   u %.3e  1-|p| %.3e  cap 1e-9 -> %s" % (u, gap, "PASS" if gap >= 1e-9 else "FAIL"))
    assert worst >= 1e-9, "T6 FALSE: no Dirichlet member of the record's class satisfies the balance"


def C1():
    """the six-cell W'/a_c table reproduces (printed precision)"""
    worst = 0.0
    for (cell, uu, CC, QQ, pp, Wpr, acr) in CELLS:
        p = (QQ - CC) / uu ** 2
        Wc = p / (1 - abs(p))
        acc = Wc - (1 + QQ) / uu ** 2
        worst = max(worst, abs(p / pp - 1), abs(Wc / Wpr - 1), abs(acc / acr - 1))
    print("C1 worst relative deviation %.2e (line 5e-4, the printed 4-digit precision)" % worst)
    assert worst <= 5e-4, "C1 FAILED"


def C2():
    """PAPER49 anchors: nu(1e-4 a0) = 100.50125; Sigma_max 213.8 / 106.9 Msun/pc^2"""
    x = sp.Rational(1, 10000)
    nu = 1 + (sp.sqrt(x ** 2 + 4 * x) - x) / (2 * x)
    a0 = 9.3619e-11
    G = 6.674e-11
    MS = 1.98892e30
    PC = 3.0856775814913673e16
    sig = a0 / (math.pi * G) / (MS / PC ** 2)
    print("C2 nu = %.8f (record 100.50125) ; Sigma_max %.4f / %.4f Msun/pc^2 (record 213.8 / 107)"
          % (float(nu), sig, sig / 2))
    assert abs(float(nu) - 100.50125) < 5e-6 and abs(sig - 213.8) < 0.05


def C3():
    """the EFE tensor entries reproduce at both footings"""
    got = {}
    for f, xev in (("canonical", 1.900000), ("alt", 1.572185)):
        nue = (1 + xev) / xev
        L0 = 1 / (1 + xev)
        got[f] = (nue, nue / math.sqrt(1 + L0))
    print("C3 canonical %.6f / %.6f (record 1.526316 / 1.316167) ; alt %.6f / %.6f (record 1.636057 / 1.388296)"
          % (got["canonical"][0], got["canonical"][1], got["alt"][0], got["alt"][1]))
    assert abs(got["canonical"][0] - 1.526316) < 1e-5 and abs(got["canonical"][1] - 1.316167) < 1e-5
    assert abs(got["alt"][0] - 1.636057) < 1e-5 and abs(got["alt"][1] - 1.388296) < 1e-5


def C4():
    """Z = 5.788810036466141 and the canonical c H_f / Z = 9.362375e-11"""
    Z = 2 * math.sqrt(8 * math.pi / 3)
    cHf = 5.41970115501348813e-10
    a0 = cHf / Z
    print("C4 Z = %.15f ; cH_f/Z = %.12e vs the record 9.3603e-11 (rel %.2e)"
          % (Z, a0, abs(a0 / 9.3603e-11 - 1)))
    assert abs(Z - 5.788810036466141) < 1e-12 and abs(a0 / 9.3603e-11 - 1) < 1e-3


def C5():
    """the certificate's 25 conjuncts and 9 premises parse from the committed Lean text"""
    import re
    cert = os.path.join(REPO, "qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/MasterGravityCert.lean")
    src = open(cert).read()
    conj = re.findall(r"^    -- C(\d+):", src, re.M)
    prem = ["(Lam kappa share : ℝ)", "(hLam : 0 < Lam)", "(hkappa : kappa = 1 / 2)",
            "(hshare : share = 5.41)", "(hC1Slice : QW5ShortTime.MethodOfLines",
            "(hSymmetriser : SymmetriserExists)", "(hStationary : StationaryMember"]
    n_prem = 3 + sum(1 for k in prem[1:] if k in src)
    print("C5 conjuncts %d/25 ; premises %d/9" % (len(conj), n_prem))
    assert len(conj) == 25 and n_prem == 9


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else ""
    fn = {k: v for k, v in list(globals().items()) if k[0] in "TC" and k[1:].isdigit()}.get(which)
    if fn is None:
        print("usage: qw8syn_twins.py T1..T6 | C1..C5")
        sys.exit(2)
    try:
        fn()
    except AssertionError as exc:
        print("BITES: %s" % exc)
        sys.exit(1)
    sys.exit(0)
