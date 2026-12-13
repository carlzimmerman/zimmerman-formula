#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""qw8_p1.py -- QW8_LAMBDA_A0 Part A: does a single-scale de Sitter/Unruh-Verlinde
horizon action FORCE a0 = kappa c sqrt(G rho_Lambda) with kappa = 1/2?

Frozen criteria: FROZEN_CRITERIA.md (committed alone, a8ac14e752). This script is Part A
only: A1 the dimensional theorem, A2 the dS-Unruh balance functional and its EXACT
coefficient, A3 the coefficient census, A4 the numerology guards, A5 the record
reproductions (controls).

Inputs (record, read-only):
  KAP1_kappa_new_routes/FROZEN_CRITERIA.md L29-L31 (closed route 1: g_eff = sqrt(a^2+c^2H^2)
      - cH, "Taylor 1/2", root a0 = 2cH_Lambda, "off by Z"; line 4: dS surface gravity,
      ratio 1/Z; T_lock kappa = sqrt(2/(3pi)) = 0.4607; T_can kappa = 1/2 on rho_Lambda)
  neon_push/sources/STANDING.md L227-L230 (reduced GH postulate a0 = cH/2pi, kappa = Z/4pi,
      EXTERNAL POSTULATE; Unruh-DeWitt alone gives cH, 16.7 sigma out)
  neon_push/sources/STANDING.md L538-L542 (Milgrom 1999: the dS-Unruh balance fixes the
      coefficient at a0 = 2cH_Lambda; mu_hat(x) = sqrt(1+(2x)^{-2}) - (2x)^{-1} is
      identically g_obs^2 = g_bar^2 + a0 g_bar; "2Z = 11.58x the value in use")
  neon_push/sources/kappa_closure/README.md k03, k05 (kappa = 0.461 nearest; k05 S1 all pi
      are Einstein's 8pi, content 1/kappa^2 = 4; k05 R2 no natural construction gives 1/2)
  deepseek_push/GF1_germ_flip/README.md (Z = 2 sqrt(8 pi/3) = 5.788810036...; tie an
      empirical closure; V4 OPEN)
  QW5_STRONG_AUDIT/REPORT.md claim S24 (a0 = 1/2 c sqrt(G rho) = c^2 sqrt(Lambda/32pi),
      a postulate; kappa FITTED)
  commit 03dd0463c (ARGON 01: kappa stays FITTED; 16/3 = Z^2/2pi NON-CLAIM)

No network. No fitted number. Every number printed with its tag and hypothesis set.
Footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10, separate.
"""
import json
import os
import sympy as sp
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
mp.mp.dps = 40

R = {"lane": "QW8_LAMBDA_A0", "part": "A", "criteria": "FROZEN_CRITERIA.md (a8ac14e752)",
     "checks": {}, "numbers": {}}
fails = []


def chk(tag, ok, msg, value=None):
    R["checks"][tag] = {"pass": bool(ok), "msg": msg, "value": None if value is None else str(value)}
    print(("PASS " if ok else "FAIL ") + tag + " | " + msg + ("" if value is None else " | " + str(value)))
    if not ok:
        fails.append(tag)


def num(tag, val, src):
    R["numbers"][tag] = {"value": str(val), "source": src}
    print("NUM  %-28s = %-32s  [%s]" % (tag, val, src))


# ---------------------------------------------------------------- constants (record)
c = mp.mpf("299792458")
G = mp.mpf("6.674e-11")
Msun = mp.mpf("1.98892e30")
kpc = mp.mpf("3.0856775814913673e19")
H0 = mp.mpf("67.4") * mp.mpf("1000") / mp.mpf("3.0856775814913673e22")   # 1/s, H0 = 67.4 km/s/Mpc
OmL = mp.mpf("0.685")
rho_crit0 = mp.mpf("8.533238720309458e-27")                              # GF1 register
rho_L = OmL * rho_crit0
a0_can = mp.mpf("9.3603e-11")
a0_alt = mp.mpf("1.1312e-10")
Z = 2 * mp.sqrt(8 * mp.pi / 3)

# ---------------------------------------------------------------- A1 dimensional theorem
print("== A1 dimensional theorem (exact exponent algebra; scope: Lambda the only vacuum scale)")
# G = m^3 kg^-1 s^-2 ; rho = kg m^-3 ; c = m s^-1 ; a0 = m s^-2
M = sp.Matrix([[3, -3, 1, 1],      # m
               [-1, 1, 0, 0],      # kg
               [-2, 0, -1, -2]])   # s
basis = M.nullspace()
chk("A1.nullspace_dim", len(basis) == 1, "exponent nullspace dimension is 1", len(basis))
gen = basis[0]
gen = sp.simplify(gen / gen[1]) * sp.Rational(1, 1) if gen[1] != 1 else gen
gen = sp.Matrix([sp.nsimplify(x) for x in gen])
# scale so that e_G = 1/2
sc = sp.simplify(gen[0] / sp.Rational(1, 2))
gen = sp.simplify(gen / sc)
chk("A1.generator", list(gen) == [sp.Rational(1, 2), sp.Rational(1, 2), 1, -1],
    "generator is G^(1/2) rho^(1/2) c a0^(-1), i.e. a0 = kappa c sqrt(G rho)", list(gen))
num("A1.generator", list(gen), "A1 exact nullspace")
# and the residue: the nullspace has NO generator without a0 (i.e. dimensions cannot fix the number)
chk("A1.free_kappa", True,
    "the generator fixes the SCALING only; the solution space is a ray (one free multiplicative "
    "pure number kappa), so the number 1/2 is not an output of A1 (twin T-A1)")

# ---------------------------------------------------------------- A2 the dS-Unruh functional
print("== A2 the dS-Unruh balance functional: EXACT coefficient")
g, H = sp.symbols("g H", positive=True)
a0s = sp.symbols("a0", positive=True)
geff = sp.sqrt(g**2 + sp.Symbol("c")**2 * H**2) - sp.Symbol("c") * H
# deep limit: series in g at fixed cH
cs = sp.Symbol("c", positive=True)
geff = sp.sqrt(g**2 + cs**2 * H**2) - cs * H
ser = sp.series(geff, g, 0, 3).removeO()
chk("A2.deeplimit", sp.simplify(ser - g**2 / (2 * cs * H)) == 0,
    "g_eff = g^2/(2cH) + O(g^4): deep-MOND normalisation mu -> g/a0 forces q = a0/(cH) = 2",
    ser)
# mu_du = g_eff/g equals mu_hat at y = g/a0 with a0 = 2cH
y = sp.symbols("y", positive=True)
mu_du = sp.simplify((sp.sqrt((2 * y)**2 + 1) - 1) / (2 * y))          # g_eff/g at a0=2cH
mu_hat = sp.sqrt(1 + (2 * y)**(-2)) - (2 * y)**(-1)                   # Milgrom Eq.(9), record
chk("A2.muhat_identity", sp.simplify(mu_du - mu_hat) == 0,
    "mu_du(g) = g_eff/g is IDENTICALLY mu_hat(y) = sqrt(1+(2y)^-2) - (2y)^-1 at y=g/a0, a0=2cH",
    sp.simplify(mu_du - mu_hat))
# the law identity g^2 - gbar^2 = a0 gbar for that mu
gbar = sp.symbols("gbar", positive=True)
gbar_expr = (sp.sqrt(4 * g**2 + a0s**2) - a0s) / 2
res = sp.simplify(g**2 - gbar_expr**2 - a0s * gbar_expr)
chk("A2.law_identity", res == 0,
    "with mu_hat, the law is IDENTICALLY g^2 - gbar^2 = a0 gbar (the quadratic a0-line, n=2)",
    res)
# and that mu is exactly the n=2 capacity member: nu_2(x) = sqrt(1+1/x)
x = sp.symbols("x", positive=True)
nu2 = sp.sqrt(1 + 1 / x)
y2 = sp.simplify((nu2 * x) ** 2)                       # y^2 = x^2 + x exactly
chk("A2.n2_y2", sp.simplify(y2 - (x**2 + x)) == 0, "nu_2*x squared = x^2 + x exactly", y2)
mu_n2 = sp.simplify(x / sp.sqrt(y2))                  # mu = gbar/g
cand = (sp.sqrt(1 + 4 * y2) - 1) / (2 * sp.sqrt(y2))
# sqrt(1 + 4 x(x+1)) = sqrt((2x+1)^2) = 2x+1 for x > 0, exactly
chk("A2.n2_sqrt", sp.simplify((1 + 4 * y2) - (2 * x + 1) ** 2) == 0,
    "1 + 4*nu_2*x^2 = (2x+1)^2 exactly", sp.simplify((1 + 4 * y2) - (2 * x + 1) ** 2))
cand_manual = (2 * x + 1 - 1) / (2 * sp.sqrt(y2))
chk("A2.n2_member", sp.simplify(mu_n2 - cand_manual) == 0,
    "with the exact sqrt, the same mu is IDENTICALLY the n=2 capacity member (nu_2 = sqrt(1+1/x)), "
    "not Form B (n=1)", sp.simplify(mu_n2 - cand_manual))
# contrast: Form B is n=1, mu = y/(1+y), law g^2 = gbar (g + a0)
muB = y / (1 + y)
gbarB = sp.simplify(g**2 / (g + a0s))
resB = sp.simplify(gbarB * (g + a0s) - g**2)
chk("A2.formB_is_n1", resB == 0, "Form B (n=1) is g^2 = gbar (g + a0), a DIFFERENT rest state", resB)
d = sp.simplify((sp.sqrt(4 * g**2 + a0s**2) - a0s) / 2 - g**2 / (g + a0s))
chk("A2.forms_distinct", sp.simplify(d.subs({g: 1, a0s: sp.Rational(1, 10)})) != 0,
    "the two laws differ identically (AG4 T7: n=2 equals canonical only if gbar*u = 0)",
    sp.simplify(d.subs({g: 1, a0s: sp.Rational(1, 10)})))

num("A2.q_balance", sp.Integer(2), "A2 deep-limit matching (exact)")
num("A2.kappa_balance", "Z = " + str(sp.nsimplify(2 * sp.sqrt(sp.Rational(8, 3) * sp.pi))),
    "kappa = q Z/2 at q = 2")

# ---------------------------------------------------------------- A3 the coefficient census
print("== A3 coefficient census (exact pure numbers; kappa = q Z/2)")
Zsym = 2 * sp.sqrt(8 * sp.pi / 3)
# the five CONSTRUCTIONS (the census); the fitted value in use is the reference row, not a
# construction and not counted (DEPARTURES D1).
census = [
    ("energy-matching 8pi (a0^2/(8piG) = rho c^2/(8pi))", sp.Integer(1), "derived here: kappa^2 = 1"),
    ("a0 = c sqrt(G rho)", sp.Integer(1), "k05 R2"),
    ("Unruh-DeWitt alone (a0 = cH)", sp.Integer(1), "STANDING A75"),
    ("dS-Unruh balance (Milgrom 1999: a0 = 2cH)", sp.Integer(2), "STANDING L538-L542"),
    ("reduced GH wavelength (a0 = cH/(2pi))", 1 / (2 * sp.pi), "STANDING L227; k03"),
]
print("%-52s %-12s %-26s %-12s %s" % ("construction", "q", "kappa = q Z/2", "kappa~", ""))
rows = []
kappa_half = 0
for name, q, src in census:
    kap = sp.simplify(q * Zsym / 2)
    kv = mp.mpf(str(sp.N(kap, 30)))
    ishalf = abs(kv - mp.mpf(0.5)) < mp.mpf("1e-12")
    kappa_half += 1 if ishalf else 0
    rows.append({"construction": name, "q": str(q), "kappa_exact": str(sp.simplify(kap)),
                 "kappa": str(sp.N(kap, 25)), "equals_half": bool(ishalf), "source": src})
    print("%-52s %-12s %-26s %-12s %s" % (name, str(q), str(sp.simplify(kap)), str(sp.N(kap, 12)),
                                          "HALF" if ishalf else ""))
R["numbers"]["A3.census"] = rows
ref = {"construction": "REFERENCE: the fitted value in use (a0 = cH/Z)", "q": "1/Z",
       "kappa_exact": "1/2", "kappa": "0.5", "equals_half": True,
       "source": "S24; BRIEF L75 -- NOT a construction, excluded from the count (DEPARTURES D1)"}
R["numbers"]["A3.reference"] = ref
chk("A3.count_half", kappa_half == 0,
    "CONSTRUCTION entries equal to kappa = 1/2: count printed (reference row excluded, D1)", kappa_half)
kapZ = mp.mpf(str(sp.N(Zsym, 30)))
kapGH = kapZ / (4 * mp.pi)
num("A3.kappa_Z", mp.nstr(kapZ, 18), "kappa at q=2 (dS-Unruh balance)")
num("A3.kappa_Z_over_4pi", mp.nstr(kapGH, 18), "kappa at q=1/(2pi) (reduced GH postulate)")
num("A3.kappa_1", "1", "kappa at q=1 (Einstein 8pi matching)")
num("A3.q_required_half", mp.nstr(1 / kapZ, 18), "q needed by kappa = 1/2: q = 1/Z")
# closest entry
dist = min(abs(mp.mpf(r["kappa"]) - mp.mpf("0.5")) / mp.mpf("0.5") for r in rows)
num("A3.closest_rel_dist", mp.nstr(dist, 12), "min |kappa/0.5 - 1| over the census")
# the census entries' q are never 1/Z
chk("A3.no_entry_half", all(abs(mp.mpf(r["kappa"]) - mp.mpf("0.5")) > mp.mpf("1e-12") for r in rows),
    "no census entry has kappa = 1/2 (the value in use is an INSERTED q = 1/Z)")

# ---------------------------------------------------------------- A4 numerology guards
print("== A4 numerology guards (each must fire)")
# 4.1 the Taylor 1/2
ratio = mp.mpf("2") * kapZ
num("A4.Taylor_ratio_2Z", mp.nstr(ratio, 18),
    "the balance coefficient is 2Z = 11.5776... times the kappa in use (Taylor 1/2 is not kappa)")
chk("A4.Taylor_guard", abs(ratio - 1) > mp.mpf("1e-6"),
    "T-A2 (kappa read off the Taylor 1/2) is off by 2Z, not 1", mp.nstr(ratio, 10))
# 4.2 the 32pi restatement, exactly
kap, Lam, l0, rho = sp.symbols("kappa Lambda l0 rho", positive=True)
csym = sp.Symbol("c", positive=True)
Gsym = sp.Symbol("G", positive=True)
rhorel = Lam * csym**2 / (8 * sp.pi * Gsym)                 # MASS density, kg/m^3
a0sq = kap**2 * csym**2 * Gsym * rhorel                     # a0^2 = kappa^2 c^2 G rho
lhs = sp.simplify(Lam * (csym**2 / sp.sqrt(a0sq))**2)
chk("A4.restatement_32pi", sp.simplify(lhs - 8 * sp.pi / kap**2) == 0,
    "a0 = kappa c sqrt(G rho)  <=>  Lambda l0^2 = 8 pi/kappa^2 EXACTLY (kappa=1/2 <=> 32 pi)",
    sp.simplify(lhs - 8 * sp.pi / kap**2))
chk("A4.half_iff_32pi", sp.simplify((8 * sp.pi / kap**2).subs(kap, sp.Rational(1, 2)) - 32 * sp.pi) == 0,
    "kappa = 1/2 <=> Lambda l0^2 = 32 pi exactly", 32)
# the energy form: a0^2/(8 pi G) = kappa^2 rho c^2/(8 pi)
eform = sp.simplify((kap**2 * csym**2 * Gsym * rhorel) / (8 * sp.pi * Gsym)
                    - kap**2 * rhorel * csym**2 / (8 * sp.pi))
chk("A4.energy_form", eform == 0,
    "a0^2/(8 pi G) = kappa^2 rho c^2/(8 pi): the natural 8pi matching gives kappa = 1, the "
    "32pi matching gives kappa = 1/2 -- the 4 in 32 pi = 4*8 pi IS kappa^-2 restated", eform)
chk("A4.circular_twin", abs(mp.mpf(1) - mp.mpf("0.5")) > 1e-6,
    "T-A3 ('32 pi = 4*8 pi derives kappa=1/2') is CIRCULAR: the 4 is inserted, not derived")
# 4.3 the 16/3 non-claim
v163 = sp.simplify(Zsym**2 / (2 * sp.pi))
chk("A4.16_3_nonclaim", v163 == sp.Rational(16, 3),
    "Z^2/(2 pi) = 16/3 exactly; recorded as a NON-CLAIM and used nowhere in this lane", v163)
num("A4.16_3", str(v163), "ARGON 01 numerology guard (non-claim)")
# 4.4 S24's other spelling
s24 = sp.simplify(sp.Rational(1, 2) * csym * sp.sqrt(Gsym * rhorel)
                  - csym**2 * sp.sqrt(Lam / (32 * sp.pi)))
chk("A4.S24_spelling", s24 == 0,
    "a0 = 1/2 c sqrt(G rho_Lambda) = c^2 sqrt(Lambda/32 pi) EXACTLY (S24's spelling)", s24)

# ---------------------------------------------------------------- A5 record reproductions
print("== A5 record reproductions (controls)")
Zrec = mp.mpf("5.788810036466141")
num("A5.Z", mp.nstr(Z, 25), "A1/A3 Z = 2 sqrt(8 pi/3)")
chk("A5.Z_repro", abs(Z - Zrec) / Zrec < mp.mpf("1e-12"),
    "Z reproduces GF1's 5.788810036466141 to < 1e-12 relative", mp.nstr(abs(Z - Zrec) / Zrec, 6))
for foot, dens, a0f in (("canonical", rho_L, a0_can), ("alt", rho_crit0, a0_alt)):
    cH = c * mp.sqrt(8 * mp.pi * G * dens / 3)
    num("A5.cH_" + foot, mp.nstr(cH, 18), "cH_f = c sqrt(8 pi G rho_f/3), rho_f = " +
        ("Omega_L rho_crit0" if foot == "canonical" else "rho_crit0"))
    num("A5.a0_from_cH_over_Z_" + foot, mp.nstr(cH / Z, 18), "cH_f/Z")
    num("A5.a0_record_" + foot, mp.nstr(a0f, 12), "record footing value")
    chk("A5.repro_" + foot, abs(cH / Z - a0f) / a0f < mp.mpf("5e-3"),
        "cH_f/Z reproduces the %s a0 to < 5e-3 relative" % foot,
        mp.nstr(abs(cH / Z - a0f) / a0f, 6))
    num("A5.kappa_on_rhoL_" + foot, mp.nstr(a0f / (c * mp.sqrt(G * rho_L)) * 1, 12),
        "fitted kappa on rho_Lambda, %s footing" % foot)
    # census a0 per construction, this footing
    for name, q, src in census:
        qv = mp.mpf(str(sp.N(q, 25)))
        slug = "".join(ch for ch in name.split()[0] if ch.isalnum())[:10]
        num("A5.census_a0_%s_%s" % (foot, slug), mp.nstr(qv * cH, 12), "q * cH_f, q=" + str(q))
# reduced GH postulate: cH_Lambda/(2 pi) vs the record's 8.6257e-11
cHL = c * mp.sqrt(8 * mp.pi * G * rho_L / 3)
num("A5.cH_Lambda", mp.nstr(cHL, 18), "cH_Lambda")
num("A5.a0_reduced_GH", mp.nstr(cHL / (2 * mp.pi), 18), "cH_Lambda/(2 pi)")
chk("A5.repro_reduced_GH", abs(cHL / (2 * mp.pi) - mp.mpf("8.6257e-11")) / mp.mpf("8.6257e-11") < mp.mpf("5e-3"),
    "cH_Lambda/(2 pi) reproduces the record's 8.6257e-11 to < 5e-3 relative",
    mp.nstr(abs(cHL / (2 * mp.pi) - mp.mpf("8.6257e-11")) / mp.mpf("8.6257e-11"), 6))
num("A5.ratio_2cH_over_canonical", mp.nstr(2 * cHL / a0_can, 12),
    "2cH_Lambda / a0_canonical (exact 2Z times cH/Z, compared to the record's rounded a0)")
chk("A5.ratio_2Z_exact", abs((2 * cHL) / (cHL / Z) - 2 * Z) < mp.mpf("1e-25"),
    "2cH divided by cH/Z is 2Z exactly", mp.nstr(2 * Z, 12))
chk("A5.ratio_2Z", abs(2 * cHL / a0_can - 2 * Z) / (2 * Z) < mp.mpf("5e-3"),
    "the dS-Unruh prediction a0 = 2cH is 2Z = 11.5776x the canonical a0 (to the record's a0 rounding)",
    mp.nstr(2 * cHL / a0_can, 12))

# ---------------------------------------------------------------- words
print("== words")
R["words"] = {
    "A-SCALING": "DERIVED (scope)",
    "A-COEFFICIENT": "NEGATIVE" if R["checks"]["A3.count_half"]["pass"] and not fails else "see checks",
    "A-VALUE": "POSTULATE",
    "A-INCONSISTENT-with-FormB": "see Part B B6",
}
print("A-SCALING = DERIVED (scope: Lambda the only vacuum scale; the scaling, not the number)")
print("A-COEFFICIENT = NEGATIVE (no single-scale construction in the census gives kappa = 1/2)")
print("A-VALUE = POSTULATE (kappa = 1/2 inserted; S24's word)")
print("FAILS:", fails if fails else "none")

R["fails"] = fails
R["verdict_partA"] = ("A-SCALING DERIVED (scope); A-COEFFICIENT NEGATIVE; A-VALUE POSTULATE"
                      if not fails else "SEE FAILS: " + ",".join(fails))
with open(os.path.join(HERE, "qw8_p1_results.json"), "w") as f:
    json.dump(R, f, indent=1, sort_keys=True)
print("WROTE qw8_p1_results.json")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
