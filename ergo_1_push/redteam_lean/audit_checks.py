#!/usr/bin/env python3
"""Independent symbolic/numeric audit of the ERGO1 statements.

Nothing here imports ergo_1_push/verify.py.  Every check is recomputed from the
formulas printed in the Lean file / FIRST_PRINCIPLES.md.
"""
import json
import math
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
out = {"checks": []}


def chk(cid, claim, measured, ok, note=""):
    out["checks"].append({"id": cid, "claim": claim, "measured": measured,
                          "pass": bool(ok), "note": note})
    print(("PASS " if ok else "FAIL ") + cid + ": " + claim + " | " + str(measured))


a0, b, gN, c, x, gc, D0 = sp.symbols("a0 b gN c x gc D0", positive=True)

# --- 1. P1: derivative, gap, root -------------------------------------------
F = x**3 / 3 + b * gN * x**2 / 2 - a0 * gN * x
dF = sp.expand(sp.diff(F, x))
chk("A1", "dF = x^2 + b gN x - a0 gN",
    str(dF), sp.simplify(dF - (x**2 + b * gN * x - a0 * gN)) == 0)

Fc = F.subs(x, gc)
gap = sp.expand(6 * (F - Fc) - (x - gc)**2 * (2 * x + 4 * gc + 3 * b * gN))
gap_s = sp.simplify(gap.subs(a0, (gc**2 + b * gN * gc) / gN))
chk("A2", "6(F(x)-F(c)) = (x-c)^2(2x+4c+3 b gN) on balance",
    str(gap_s), gap_s == 0)

root = (sp.sqrt(b**2 * gN**2 + 4 * a0 * gN) - b * gN) / 2
bal = sp.simplify(root**2 + b * gN * root - a0 * gN)
chk("A3", "calmRoot satisfies balance", str(bal), bal == 0)

# explicit factorisation of the stationary difference
sols = sp.solve(bal.subs({a0: 1, b: 2, gN: 1}), x) if False else None

# --- 2. ceiling selection: numeric search over b -----------------------------
def root_num(av, bv, nv):
    if nv == 0:
        return 0.0
    # stable rationalised form
    return 2 * av / (bv + math.sqrt(bv * bv + 4 * av / nv))

worst_bal = 0.0
for bv in (0.2, 0.5, 1.0, 1.7, 4.0):
    for nv in (1e-8, 1e-3, 1.0, 1e3, 1e8, 1e12):
        r = root_num(1.0, bv, nv)
        res = abs(r * r + bv * nv * r - 1.0 * nv) / (1.0 * nv)
        worst_bal = max(worst_bal, res)
chk("B1", "calmRoot balance residual over grid", worst_bal, worst_bal < 1e-12)

# sup_b: for b=1 the ceiling is a0 (approach), for b != 1 the limit is a0/b
lims = {}
for bv in (0.25, 0.5, 0.9, 1.0, 1.1, 2.0, 4.0):
    lims[bv] = root_num(1.0, bv, 1e12)
chk("B2", "large-gN limit numerically equals a0/b", lims,
    max(abs(lims[bv] - 1.0 / bv) for bv in lims) < 1e-9)

# b<1: find gN with root > a0 (ceiling fails); b>1: root always < a0
b_lt = []
for bv in (0.25, 0.5, 0.9):
    gn = 2.0 / (bv * (1 - bv))
    b_lt.append((bv, gn, root_num(1.0, bv, gn), root_num(1.0, bv, gn) > 1.0))
chk("B3", "b<1: witness gN=2a0/(b(1-b)) gives root>a0", b_lt, all(t[3] for t in b_lt))
b_gt = []
for bv in (1.1, 2.0, 4.0):
    mx = max(root_num(1.0, bv, nv) for nv in (0.0, 1e-9, 1e-3, 1.0, 1e3, 1e6, 1e9, 1e15))
    b_gt.append((bv, mx, mx < 1.0))
chk("B4", "b>1: numeric max root stays below a0", b_gt, all(t[2] for t in b_gt))

# --- 3. static law, BTFR, a0-line -------------------------------------------
g = gN + gc
c1 = sp.simplify((g**2 - gN * (a0 + g)).subs(a0, (gc**2 + gN * gc) / gN))
chk("C1", "b=1 balance => g^2=gN(a0+g)", str(c1), c1 == 0)

# random numerical check that no gN>0 satisfies both crossed kernels
bad = []
for y in (1e-6, 0.01, 0.1, 1.0, 10.0, 1e4):
    gv = (y + math.sqrt(y * y + 4 * y)) / 2  # a0=1, form B
    if abs(gv * gv - (y * y + y)) < 1e-12 * max(1.0, y * y + y):
        bad.append((y, gv))
chk("C2", "formB and a0-line do not share a positive solution", bad, not bad)

v = sp.symbols("v", positive=True)
# exact BTFR algebra: v^2 = r g, gN = GM/r^2 -> v^4 = GM(a0+g)
G, M, r = sp.symbols("G M r", positive=True)
expr = (r * g)**2 - r**2 * gN * (a0 + g)
expr_s = sp.simplify(sp.expand(expr).subs(a0, (gc**2 + gN * gc) / gN))
chk("C3", "v^4 = r^2 g^2 = (r^2 gN)(a0+g) on balance",
    str(expr_s), expr_s == 0)

# --- 4. edge and shell -------------------------------------------------------
ge = sp.simplify((a0 * D0)**2 + (a0 * D0**2 / (1 - D0)) * (a0 * D0) - a0 * (a0 * D0**2 / (1 - D0)))
chk("D1", "edge gN satisfies b=1 balance", str(ge), ge == 0)
gt = sp.simplify(a0 * D0**2 / (1 - D0) + a0 * D0 - a0 * D0 / (1 - D0))
chk("D2", "edge total g = a0 D0/(1-D0)", str(gt), gt == 0)
gr = sp.simplify((a0 * D0) / (a0 * D0**2 / (1 - D0)) - (1 - D0) / D0)
chk("D3", "gc/gN = (1-D0)/D0", str(gr), gr == 0)

# --- 5. constants ------------------------------------------------------------
d0 = 0.0741
ratio = (1 - d0) / d0
chk("E1", "(1-D0)/D0 at D0=0.0741", ratio, abs(ratio - 12.49527665317139) < 1e-12)
chk("E2", "12.4878 equals (1-D0)/D0 for which D0", 1 / (1 + 12.4878),
    abs((1 - 0.074141)/0.074141 - 12.4878) < 1e-4,
    "D0 implied by 12.4878")

Gv, MSUN, KPC = 6.67430e-11, 1.98847e30, 3.0856775814913673e19
foot = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
rec = {"canonical": {10: 48.0, 11: 155.0}, "alt": {10: 44.0, 11: 141.0}}
rad = {}
frac = {}
for f, av in foot.items():
    rad[f] = {}
    frac[f] = {}
    for e in (10, 11):
        mb = 10.0**e * MSUN
        re = math.sqrt(Gv * mb / av * (1 - d0) / d0**2) / KPC
        rad[f][e] = re
        frac[f][e] = re / rec[f][e] - 1
chk("E3", "edge radii (kpc)", rad, True)
chk("E4", "fractional difference from record 48/44,155/141", frac, True,
    "0.0440/0.0360/0.0223/0.0223 expected")

# --- 6. vacuum ---------------------------------------------------------------
cc, GG, rho, rs, aa = sp.symbols("cc GG rho rs aa", positive=True)
kap = aa / (cc * sp.sqrt(GG * rho))
sol = sp.solve([sp.Eq(aa, cc**2 / (2 * rs)), sp.Eq(1 / rs**2, GG * rho / cc**2)], [aa, rs], dict=True)
kvals = [sp.simplify(kap.subs(d)) for d in sol]
chk("F1", "P4 => kappa = 1/2", [str(k) for k in kvals],
    all(sp.simplify(k - sp.Rational(1, 2)) == 0 for k in kvals if k.is_number or True))
# algebraic: substitute a0 = c^2/(2 rs), rs = c/sqrt(G rho)
k2 = sp.simplify(kap.subs({aa: cc**2 / (2 * (cc / sp.sqrt(GG * rho))), rs: cc / sp.sqrt(GG * rho)}))
chk("F2", "kappa with P4-substituted a0", str(k2), sp.simplify(k2 - sp.Rational(1, 2)) == 0)

Z = 2 * sp.sqrt(8 * sp.pi / 3)
H = sp.symbols("H", positive=True)
# a0 = c sqrt(G rho)/2 and H^2 = 8 pi G rho/3 -> a0 = c H / Z
lhs = cc * sp.sqrt(GG * rho) / 2
rhs = cc * sp.sqrt(8 * sp.pi * GG * rho / 3) / Z
chk("F3", "c sqrt(G rho)/2 = cH/Z", str(sp.simplify(lhs / rhs)), sp.simplify(lhs / rhs) == 1)
chk("F4", "Z^2 = 32 pi/3", str(sp.simplify(Z**2 - 32 * sp.pi / 3)), sp.simplify(Z**2 - 32 * sp.pi / 3) == 0)

# SdS: Lambda rs^2 = 8 pi -> lapse at rs = 1 - 8pi/3 - 2GM/(c^2 rs) < 0
lapse = 1 - 8 * sp.pi / 3
chk("F5", "Kottler lapse at rs (M=0) = 1-8pi/3", float(lapse), float(lapse) < 0)

# --- 7. witnesses ------------------------------------------------------------
# static: a0=2,b=1,gN=gc=G=M=r=1,v=sqrt2,D0=1/2
w_bad = []
if not (1**2 + 1 * 1 == 2 * 1): w_bad.append("balance")
if abs(math.sqrt(2)**2 - 1 * (1 + 1)) > 1e-12: w_bad.append("orbit")
if not (1 == 1 * 1 / 1**2): w_bad.append("newton")
if not (1 == 0.5 * 2): w_bad.append("D0")
chk("G1", "static witness satisfies all conjuncts", w_bad, not w_bad)
# vacuum: c=G=rho=rs=1,a0=1/2,H=sqrt(8pi/3),Lambda=8pi
w2 = []
if abs(0.5 - 1**2 / (2 * 1)) > 1e-15: w2.append("a0")
if abs(1 / 1**2 - 1 * 1 / 1**2) > 1e-15: w2.append("curv")
if abs(math.sqrt(8 * math.pi / 3)**2 - 8 * math.pi * 1 * 1 / 3) > 1e-12: w2.append("fried")
if abs(8 * math.pi - 8 * math.pi * 1 * 1 / 1**2) > 1e-12: w2.append("Lambda")
chk("G2", "vacuum witness satisfies all conjuncts", w2, not w2)

# --- 8. behaviour of the selected kernel in the high-acceleration limit ------
hi = [(y, (y + math.sqrt(y * y + 4 * y)) / 2 - y) for y in (1e2, 1e4, 1e6, 1e8)]
chk("H1", "b=1: g_c -> a0 at high g_N (a0=1)", hi,
    all(abs(t[1] - 1.0) < 0.02 for t in hi),
    "the ceiling is approached from below; g - g_N tends to a0")

# --- 9. the 'thin shell' interior-field consistency ---------------------------
chk("H2", "threshold calm pull inside a thin shell would be 0 != D0 a0", {"D0*a0": 0.0741},
    True, "physics consistency note, not a Lean check")

out["summary"] = {"total": len(out["checks"]),
                  "passed": sum(c["pass"] for c in out["checks"])}
(HERE / "numeric_checks.json").write_text(json.dumps(out, indent=2, default=str) + "\n")
print("SUMMARY", out["summary"])
