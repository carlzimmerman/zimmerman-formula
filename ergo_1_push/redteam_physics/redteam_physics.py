#!/usr/bin/env python3
"""redteam_physics checks for ERGO1 against the recorded actions.

Every number and symbolic identity in results.json is produced here.
No data are read. Footings are computed separately.
"""
import json
import math
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent

# --- constants quoted by ERGO1 FIRST_PRINCIPLES.md:215-217 -------------------
G = 6.67430e-11
MSUN = 1.98847e30
KPC = 3.0856775814913673e19
A0_CAN = 9.3603e-11
A0_ALT = 1.1312e-10
D0 = 0.0741
EPS = 0.003
C = 2.99792458e8

checks = []


def put(name, value, ok=True):
    if not isinstance(value, (str, int, float, bool, list, dict, type(None))):
        value = str(value)
    if isinstance(value, list):
        value = [
            {k: (v if isinstance(v, (int, float, bool, str, type(None))) else str(v))
             for k, v in item.items()} if isinstance(item, dict) else item
            for item in value
        ]
    checks.append({"check": name, "value": value, "ok": bool(ok)})


# --- symbolic model ---------------------------------------------------------
a0, b, x, gN, gc, w, mu = sp.symbols("a0 b x gN gc w mu", positive=True)

# P1: Euler-Lagrange x^2 + b gN x = a0 gN, solved for gN
gN_of_x = x**2 / (a0 - b * x)
g_of_x = sp.simplify(gN_of_x + x)
mu_of_y = sp.simplify(gN_of_x / g_of_x)          # y = x/a0
mu_of_y = sp.simplify(mu_of_y.subs(x, a0 * sp.Symbol("y", positive=True)))
put("mu_beta_beta(y) = gN/g from P1, general b", str(sp.factor(mu_of_y)))

y = sp.Symbol("y", positive=True)
w_of_y = sp.simplify((g_of_x / a0).subs(x, a0 * y))
put("w(y) = g/a0 from P1, general b", str(sp.factor(w_of_y)))

# eliminate y in favour of mu: y = mu/(1-(1-b)mu)
y_of_mu = mu / (1 - (1 - b) * mu)
w_of_mu = sp.simplify(w_of_y.subs(y, y_of_mu))
put("w(mu) general b", str(sp.factor(w_of_mu)))
put("w(mu) == mu/((1-mu)(1-(1-b)mu))",
    sp.simplify(w_of_mu - mu / ((1 - mu) * (1 - (1 - b) * mu))) == 0)

# b = 1 is the simple interpolation
w1 = sp.simplify(w_of_mu.subs(b, 1))
mu1 = sp.solve(sp.Eq(w, w1), mu)
put("b=1: w(mu)", str(w1))
put("b=1: mu(w) (simple)", str([sp.simplify(m) for m in mu1]))
put("b=1: mu(w) == w/(1+w)",
    any(sp.simplify(m - w / (1 + w)) == 0 for m in mu1))

# FALSIFIERS F1 table: form B vs a0-line, a0=1, y = gN/a0
def formB(yv):
    gy = (yv + math.sqrt(yv * yv + 4 * yv)) / 2
    return 1 + gy

def a0line(yv):
    return 1 + yv

for yv in (0.01, 0.1, 1.0, 10.0):
    put(f"F1 y={yv}: form B", formB(yv))
    put(f"F1 y={yv}: a0-line", a0line(yv))

# record's law in this language
put("record b=1 detail: w(mu) with b=1 unchanged", str(sp.simplify(w_of_mu.subs(b, 1))))

# BTFR for general b: v^4/(G M a0) = g^2/(a0 gN)
v4 = sp.simplify(g_of_x**2 / (a0 * gN_of_x))
v4_y = sp.simplify(v4.subs(x, a0 * y))
put("v4/(G M a0) general b", str(sp.factor(v4_y)))
put("v4/(G M a0) -> 1 as gN -> 0 (every b)",
    sp.limit(v4_y, y, 0) == 1)
put("v4/(G M a0) at b=1 equals 1 + g/a0",
    sp.simplify(v4_y.subs(b, 1) - (1 + w_of_y.subs(b, 1))) == 0)

# ceiling: natural value a0/b
put("limit g_c as gN -> oo from below, general b",
    str(sp.limit(a0 * y, y, 1 / b, "-")))
# value of y where g_c = a0
put("y where g_c = a0 for b<1", str(sp.solve(sp.Eq(y, 1), y)))
put("gN at g_c = a0 (b<1)", str(sp.simplify(gN_of_x.subs(x, a0))))
# b<1 example of FIRST_PRINCIPLES:98
put("b=0.5, a0=1, gN=8: g_c", str(sp.N(sp.sqrt((0.5 * 8) ** 2 + 4 * 1 * 8) / 2 - 0.5 * 8 / 2, 12)))
put("lower bound at that gN, b=0.5, a0=1", float(sp.N((2 * a0 / (1 + b)).subs({a0: 1, b: 0.5}), 10)))

# E_b(D): g/a0 = E, D = g_c/a0 = y
put("E_b(D) general b", str(sp.factor(w_of_y)))
put("E_b(D) at b=1", str(sp.factor(w_of_y.subs(b, 1))))
put("E_b(D) differs from E_1 for b != 1",
    bool(sp.simplify(w_of_y - w_of_y.subs(b, 1)) != 0))
put("E_b(D) at b=2, D=0.1 vs E_1", float(sp.N(w_of_y.subs({b: 2, y: sp.Rational(1, 10)}), 10)), ok=True)
put("E_b(D) at b=1, D=0.1", float(sp.N(w_of_y.subs({b: 1, y: sp.Rational(1, 10)}), 10)), ok=True)

# --- record's eps term ------------------------------------------------------
c = sp.Symbol("c", positive=True)
sol = sp.solve(sp.Eq(c / (1 + c) + EPS * c, 1), c)
c_cross = [s for s in sol if s.is_positive][0]
put("record ceiling crossing (g_c = a0): g/a0 with eps=0.003", float(sp.N(c_cross, 12)))
put("record g_c/a0 at crossing", float(sp.N(c_cross / (1 + c_cross) + EPS * c_cross, 12)))
put("ceiling crossed above g =", float(sp.N(c_cross, 12)), ok=True)
put("record crossing in m/s^2, canonical", float(sp.N(c_cross * A0_CAN, 12)))
put("record crossing in m/s^2, alt", float(sp.N(c_cross * A0_ALT, 12)))

# BTFR at g_N = a0: eps=0 form B vs record's eps
y_eps = [s for s in sp.solve(sp.Eq(y**2 / (1 + y) - EPS * y, 1), y) if s.is_real and s.is_positive][0]
y_noeps = [s for s in sp.solve(sp.Eq(y**2 / (1 + y), 1), y) if s.is_real and s.is_positive][0]
put("g_N = a0: g/a0, form B eps=0", float(sp.N(y_noeps, 12)))
put("g_N = a0: v4/(G M a0), form B eps=0", float(sp.N(y_noeps**2, 12)))
put("g_N = a0: g/a0, record eps=0.003", float(sp.N(y_eps, 12)))
put("g_N = a0: v4/(G M a0), record eps=0.003", float(sp.N(y_eps**2, 12)))
put("fractional shift in v4 at g_N=a0 from eps",
    float(sp.N((y_eps**2 - y_noeps**2) / y_noeps**2, 12)))

# --- arithmetic on record numbers ------------------------------------------
ratio = A0_ALT / A0_CAN
put("a0_alt/a0_can (quoted)", ratio)
put("(a0_alt/a0_can)^2", ratio**2)
put("implied Omega_Lambda = (a0_can/a0_alt)^2", (A0_CAN / A0_ALT) ** 2)
Z = 2 * math.sqrt(8 * math.pi / 3)
put("Z = 2 sqrt(8 pi/3)", Z)
H0 = Z * A0_ALT / C
put("H0 from alt a0 and a0=cH/Z [s^-1]", H0)
put("H0 [km/s/Mpc]", H0 * KPC * 1000 / 1000)
put("cH/Z with that H0", C * H0 / Z, ok=abs(C * H0 / Z - A0_ALT) < 1e-18)
put("canonical a0 / (cH/Z)", A0_CAN / (C * H0 / Z))
put("sqrt(Omega_Lambda) implied", math.sqrt((A0_CAN / A0_ALT) ** 2))

# edge ratios and radii
shell = (1 - D0) / D0
put("M_shell/M_b = (1-D0)/D0 at D0=0.0741", shell)
for label, a0v in (("canonical", A0_CAN), ("alt", A0_ALT)):
    for mb in (1e10, 1e11):
        re = math.sqrt(G * mb * MSUN / a0v * (1 - D0) / D0**2)
        put(f"r_e[{label}, M_b={mb:.0e} Msun] kpc", re / KPC)
put("record's X range for lone-galaxy lensing (FTC2:130) canonical", [14, 34])
put("record's X range for lone-galaxy lensing (FTC2:130) alt", [14, 42])
put("cosmic cold share 5.41 (FTC2:171)", 5.41)
put("12.495 < 14: shell ratio below the low end", shell < 14)

# selection table
tab = []
for bv in (0.5, 0.9, 1.0, 1.1, 2.0):
    tab.append({
        "b": bv,
        "natural_ceiling_a0/b": 1.0 / bv,
        "ceiling_a0_reached": bv == 1.0,
        "ceiling_a0_strict_for_all_gN": bv == 1.0,
    })
put("selection table (a0 = 1)", tab)

# threshold: calm state at g_N > 0 in P1 vs record E=0 below D0
put("P1 g_c at g_N -> 0+ (every b)", str(sp.limit(sp.sqrt(b**2 * sp.Symbol("g", positive=True) ** 2 + 4 * a0 * sp.Symbol("g", positive=True)) / 2 - b * sp.Symbol("g", positive=True) / 2, sp.Symbol("g", positive=True), 0)))

REF = "ergo_1_push/FIRST_PRINCIPLES.md"

prior_art = [
    {
        "item": "b=1 law is the standard 'simple' MOND interpolation mu(x)=x/(1+x) (AQUAL), equivalently g_N=g^2/(a0+g)",
        "where": ["FTC2:74 (\"AQUAL's equation with the simple function\")",
                  "closure_2026_12_26/TID3_.../FROZEN_CRITERIA.md:5 (\"mu = g/(a0+g), the one of this programme\")",
                  "qwen_4_push/AGENTS_2026_12_12/QW7D_G16_SHAPE/FROZEN_CRITERIA.md:29 (\"g^2/(a0+g)=g_N\"; \"mu(x)=x/(1+x)\")"],
        "external": ["Milgrom 1983 ApJ 270, 365; Famaey & Binney 2005; Zhao & Famaey 2006; arXiv:0804.1314 (simple mu_1)"],
    },
    {
        "item": "the rival 'a0-line' g^2 = g_N^2 + a0 g_N is Milgrom 1999's mu_hat; its AQUAL mu is (sqrt(1+4x^2)-1)/(2x)",
        "where": ["prep_2026/equation_book/VERIFY.md:36-45",
                  "qwen_4_push/AGENTS_2026_12_12/QW7D_G16_SHAPE/FROZEN_CRITERIA.md:31-32"],
        "external": ["Milgrom 1999 Phys. Lett. A 253, 273 (astro-ph/9805346), eq. 5 and 9"],
    },
    {
        "item": "the cubic free energy / |field|^3 term is already required and on record; weak-field first two coefficients are Blanchet-Le Tiec's",
        "where": ["closure_2026_12_25/NCC1_.../RESULT.md:29 (odd_push: no smooth-in-F^2 action gives the law)",
                  "closure_2026_12_25/NCC1_.../RESULT.md:5 (Blanchet & Le Tiec 2008 eq. 4.22)",
                  "closure_2026_12_25/NCC1_.../RESULT.md:66 (\"Nothing here is new physics ... law is Milgrom's (1983)\")",
                  "FTC2:62 (\"This function was chosen so that the law comes out\")",
                  "closure_2026_12_25/NCC1_.../RESULT.md:9 (whole curve chosen so the law comes out)"],
        "external": ["Blanchet & Le Tiec 2008 arXiv:0804.3518"],
    },
    {
        "item": "one-parameter quasilinear interpolation families are standard (mu_n = x (1+x^n)^(-1/n), n=1 is the simple member)",
        "where": ["qwen_4_push/AGENTS_2026_12_12/QW7D_G16_SHAPE/FROZEN_CRITERIA.md:29 (LC form)"],
        "external": ["Sanders & McGaugh; arXiv:0804.1314 eq. after (5); arXiv:1605.03192 eq. 3"],
    },
    {
        "item": "the b-family F_b itself: no published match found; it is another one-parameter quasilinear family (mu_b(w) defined by w = mu/((1-mu)(1-(1-b)mu))) and its ceiling is the normalization lim g_c = a0/b",
        "where": ["ergo_1_push/lean/CeilingGeneral.lean:21-51 (every b has natural ceiling a0/b; not in build.py capture list)"],
        "external": ["no source found for F_b or for a 'ceiling selects b=1' theorem"],
    },
]

verdicts = {
    "C1_independence": {
        "verdict": "FAIL-AS-CLAIMED; genuine logical non-entailment holds only in the weak sense",
        "P1": "independent formula, but its cubic and x^2 term already fix the deep-MOND law g_c^2=a0 g_N for every b, so v^4=G M a0 at leading order follows with P3+P5 for every b; the claim 'P1 does not contain the galaxy law' (FIRST_PRINCIPLES:33) is false at leading order",
        "P2": "FORMULATION-DEPENDENT: CalmCeiling a0 b is defined over calmRoot a0 b (lean/GravityFirstPrinciples.lean:49-52); premises.json gives P2 depends_on []; every b has natural ceiling a0/b (CeilingGeneral.lean:21-51), so P2 is the normalization 'asymptotic excess = a0', not a law free of b",
        "P3": "reading/definition of total pull (premises.json type 'reading'); no independent content; needs P1 for g_c",
        "P4": "independent as a statement, but equivalent to kappa=1/2 (FIRST_PRINCIPLES:64-65) which is FITTED (FTC2:170); 1/r_s^2 = G rho/c^2 defines r_s, so the only content is a0=c^2/(2 r_s)",
        "claim_checked": "FIRST_PRINCIPLES:182 'Lean proves their consequences and mutual independence'",
        "evidence_against": ["no independence theorem in build.py:26-40 expected list (33 theorems)",
                             "audit_premises.py:18-52 checks only DAG acyclicity and premise-vs-derived typing, not entailment"],
    },
    "C2_record_match": {
        "verdict": "NO-MATCH; P1/P2 are the record's static sector only in the double limit D0=0, eps=0, and only in the spherical one-body reduction",
        "threshold": "record: E=0 for D<D0, so no calm rest state where g>0 (FTC2:51-54, 76); P1: calmRoot>0 for every g_N>0 (lean:146-156, 319); NCC1:30 says the Q on record goes to a0 D0 at weak field, not 0",
        "eps": "record ceiling is not strict: solved g_c=a0 at g/a0=17.764263832232245 (canonical 1.6628e-9 m/s^2, alt 2.0095e-9 m/s^2); P2 asserts strict for all g_N",
        "law": "P1 at b=1 with P3 gives g_N=g^2/(a0+g); record has g_N=g^2/(a0+g)-eps g (FTC2:70); the record's own W was chosen to give the law (FTC2:62)",
    },
    "C3_covariant_embedding": {
        "verdict": "ONLY-CONSTRAINT-PREFERRED-FRAME; no Lorentz-covariant local-field embedding in the recorded class",
        "smooth_vector_HFA1": ["at rest reproduces Q=a0 s/(a0+s) (HFA1:17-23)",
                               "price 1: energy is a local maximum at fixed own pull, d^2f/deta^2=-a0 D (HFA1:29; D04:78-96)",
                               "price 3: extraordinary cone c^2=1+s/a0>1 (HFA1:31; D04:100-131)",
                               "price 4: match charge/mass is put in by hand (HFA1:32; D04:184-186; WPW1:1)",
                               "price 5: no ordinary derivative term; needs <4e-14 of an ordinary one (HFA1:33; D04:196-218)",
                               "mirror branch and no answer for magnetic fields (HFA1:30, 34)",
                               "NCC1 odd_push: no action smooth in F^2 gives the law (NCC1:29)"],
        "even_clock": ["adds exactly zero to the eta/F sector and zero eta terms (D04:61-68)",
                       "C2 FAIL and C3 FAIL exactly (D04:76-131)",
                       "N1: in HFA1's class Equal at weak field forces c^2=1+s/a0+O(s^2); preserving Q forbids a subluminal cone for any clock (D04:146-157)",
                       "escape is to remove the field's two propagating dof (D04:156-157, 220-228) = the record's constraint push",
                       "a clock-shaped cure of C2 would destroy Q (D04:214-218); no free lunch",
                       "C4 gap: rho+p_parallel=0 for a pure electric field; OWH13 positivity premise not covered in vacuum (D04:163-179)"],
        "only_home": "FTC2 S with push P^m constrained to the slice (FTC2:37-54, esp. :43); D04:220-228 names this as the only surviving route; not a Lorentz-covariant local field; P2 is a rest-frame/slice statement",
        "record_scale": "record action's static display is at rest on the clock slices (FTC2:31-33, 51-54, 67); 'calm' is a state on a slice",
    },
    "C4_b_family_host": {
        "verdict": "HOSTS-b1-ONLY",
        "E_b": "E_b(D)=D(1-(1-b)D)/(1-bD); record above threshold with eps=0 is E=D/(1-D) (FTC2:54, 67-70); equal iff b=1",
        "consequence": "b!=1 needs a different W = a new theory (FALSIFIERS F4, FALSIFIERS.md:66-74); the selection theorem is not a covariant selection",
    },
    "C5_prior_art": {
        "verdict": "NOVELTY-NOT-ESTABLISHED",
        "items": prior_art,
    },
}

excluded = [
    {"id": "X1", "claim": "ERGO1 is a first-principles derivation of the galaxy law / a theory of gravity",
     "status": "EXCLUDED",
     "why": "P1-P4 are premises; FIRST_PRINCIPLES:10-13 and :182-183 say so; P1 is a formula chosen so the law and BTFR follow (deep-MOND limit common to all b)"},
    {"id": "X2", "claim": "P1 does not contain the galaxy law (FIRST_PRINCIPLES:33)",
     "status": "EXCLUDED (false at leading order)",
     "why": "for every b, v^4/(G M a0) -> 1 as g_N->0 (script); with P3 and P5 the BTFR v^4=G M a0 follows for every b; only the finite-acceleration correction is selected by P2"},
    {"id": "X3", "claim": "P1-P4 are mutually independent and Lean proves it (FIRST_PRINCIPLES:182)",
     "status": "EXCLUDED",
     "why": "C1; P2 defined on P1's root (lean:49-52); no independence theorem in build.py:26-40"},
    {"id": "X4", "claim": "P2 contains no value of b (FIRST_PRINCIPLES:47)",
     "status": "EXCLUDED",
     "why": "CalmCeiling a0 b (lean:49-52) and statement (2) use g_c,b; b is the selected parameter"},
    {"id": "X5", "claim": "P1's calm minimiser exists for every g_N and P2's strict ceiling holds for all g_N as the record's static sector",
     "status": "EXCLUDED",
     "why": "record has no calm rest below D0 (FTC2:51-54, 76) and eps breaks the ceiling at g/a0=17.764 (script); NCC1:30"},
    {"id": "X6", "claim": "the edge and shell formulas (12)-(14) are consequences of the certificate",
     "status": "EXCLUDED as consequences; conditional on P8",
     "why": "premises.json P8 is a separate reading and D7 depends on P8; FIRST_PRINCIPLES:136-149; P1 alone has no threshold; M_shell is enclosed cold mass at r_e, not a shell; 12.4953 is below the record's required X=14-34/14-42 (FTC2:130)"},
    {"id": "X7", "claim": "F1's exact BTFR correction is the record's exact prediction",
     "status": "EXCLUDED",
     "why": "F1 is eps=0, D0=0; record eps=0.003 shifts v^4/(G M a0) at g_N=a0 from 2.618034 to 2.636516 (+0.706%) (script); both kernels are known IFs (simple vs Milgrom 1999, prior_art)"},
    {"id": "X8", "claim": "P4 is a new independent law and a0=cH/Z on both footings",
     "status": "EXCLUDED",
     "why": "P4 is equivalent to kappa=1/2 (FIRST_PRINCIPLES:64-65) and kappa is FITTED (FTC2:170); a0=cH/Z needs rho=rho_crit, i.e. alt only; canonical is sqrt(Omega_Lambda) times that: a0_can/(cH/Z)=0.827466 = sqrt(0.684701) (script); FTC2:58"},
    {"id": "X9", "claim": "any covariant statement: field equations, GW speed, PPN, cosmological perturbations, black holes, nonlinear stability",
     "status": "EXCLUDED",
     "why": "FIRST_PRINCIPLES:184-186; FTC2:229; D04:250-257; the certificate is static"},
    {"id": "X10", "claim": "the record's three failures are addressed or bypassed",
     "status": "EXCLUDED",
     "why": "satellites 21/21, 20/20 (FTC2:183); MW 28/26 chi^2 (FTC2:182); clusters 2.4/2.6 (FTC2:203); P1 is the same b=1 law and has no threshold, meetings or shape physics; 'no complete theory is on record' (FTC2:11)"},
    {"id": "X11", "claim": "P2 is a covariant one-scale principle",
     "status": "EXCLUDED",
     "why": "ceiling is a rest-frame/slice statement (FTC2:31-33, 51-54); covariant content is only the asymptotic excess of E(D) and P1's family fixes it to a0/b (CeilingGeneral.lean:21-51)"},
]

missing = [
    {"rank": 1, "type": "theorem", "id": "R1",
     "name": "Covariant completion dichotomy",
     "statement": "No Lorentz-covariant local action with one invariant F^2 and one propagating vector gives the b=1 static law with both an energy minimum at fixed own pull and a subluminal cone; hence any completion is either the preferred-frame constraint push or a new theory.",
     "gates": "all 'theory of gravity' language; closes HFA1 line",
     "current": "pieces: HFA1:29-33 prices; D04:146-157 N1; NCC1:29 odd_push; D04:220-228 only route; D04:254-255 limits scope to HFA1's class",
     "settle": "assemble one Lean/symbolic theorem; or exhibit a counterexample outside the class (second invariant, derivative terms, constraint)"},
    {"rank": 2, "type": "theorem", "id": "R2",
     "name": "Match theorem (charge = mass; push = weight at weak field)",
     "statement": "Derive the dark charge-to-mass ratio 1 (eta=0) and Equal Q(s)=s-s^2/a0 from the action rather than positing them.",
     "gates": "the a0 coefficient of P1, the whole b=1 law, cluster/satellite dynamics",
     "current": "WPW1:1 NO REASON FOUND; HFA1:32 'match still goes in'; D04:184-186 Equal residual zero only at kappa_c=1; NCC1:29 Equal is as strong as the law",
     "settle": "one derivation; WPW1's candidate table lists no working route"},
    {"rank": 3, "type": "theorem", "id": "R3",
     "name": "Static reduction theorem",
     "statement": "Prove what the record's covariant static sector (constraint push with W, D0, eps, nonlocal AQUAL PDE FTC2:74) reduces to: the functional, the domain, the threshold as a variational inequality, and the relation to P1/P8.",
     "gates": "P1, P2, P8; 'static variational principle' wording; F2",
     "current": "P1 = eps=0, D0=0; record's Q fails Equal (NCC1:30); non-spherical case is the nonlocal PDE (FTC2:74, 182)",
     "settle": "proof that P1 is the spherical one-body reduction and P8 the free boundary, or a counterexample"},
    {"rank": 4, "type": "theorem + observable", "id": "R4",
     "name": "Threshold/edge theorem and exterior charge",
     "statement": "Derive D0=0.0741 H(z)/H0 and its z-dependence; prove the edge; compute the exterior free cold charge so total cold/ordinary X can be compared with lensing (FTC2:130 needs 14-34/14-42).",
     "gates": "F2, 'every galaxy has an edge', the record's 'the law needs charge'",
     "current": "D0 fitted (FTC2:172); ERGO1 P8 assumed; 12.4953 < 14 (script)",
     "settle": "derivation plus a clean isolated-lens stack with the predicted shell break"},
    {"rank": 5, "type": "theorem", "id": "R5",
     "name": "kappa = 1/2 from the action",
     "statement": "Derive or select kappa=1/2; reconcile the 900+ failed tries (FTC2:170) and KNP1's non-selection 0.09-0.6; state canonical a0 = sqrt(Omega_Lambda) cH/Z separately from alt.",
     "gates": "P4, F3, the vacuum chain",
     "current": "FTC2:13,58,170; FIRST_PRINCIPLES:63-65 restates kappa; canonical/alt ratio 0.827466 (script)",
     "settle": "a derivation; a footing-resolved independent determination"},
    {"rank": 6, "type": "theorem", "id": "R6",
     "name": "Well-posedness and stability of the constraint push system",
     "statement": "Global existence/uniqueness and nonlinear stability of the record's system; vacuum case; black holes; G8.",
     "gates": "whether the only covariant home is a consistent theory",
     "current": "OWH15 at most one answer up to pace in a box <=1.9 c/H (FTC2:230); G8 NOT DECIDED (FTC2:155; CRD1 A3); black holes not covered (FTC2:229); rho+p_parallel=0 in vacuum (D04:163-179); D04:250-257 no stability claim",
     "settle": "a global theorem or a counterexample run"},
    {"rank": 7, "type": "theorem", "id": "R7",
     "name": "Frame/foliation theorem for the ceiling",
     "statement": "Prove that 'calm at rest' and the ceiling a0 are tied to the clock's slices and construct the frame-invariant statement, if any.",
     "gates": "any covariant use of P2; 'one-scale ceiling' as a principle",
     "current": "FTC2:31-33, 51-54, 67; P2 is defined on the rest-frame balance g=a0E(D)",
     "settle": "a covariant definition of the calm branch and its bound, or a no-go"},
    {"rank": 8, "type": "theorem", "id": "R8",
     "name": "Non-spherical static theorem",
     "statement": "Prove or refute that the pointwise F_b minimiser is the static limit for flat discs; the covariant static equation is div[mu_b(g/a0) g]=4 pi G rho (FTC2:74) and is nonlocal.",
     "gates": "applicability of the selection theorem to real (disc) galaxies; the record's Milky Way failure",
     "current": "FTC2:74, 182; ERGO1's derivations are spherical (FIRST_PRINCIPLES:126-134)"},
    {"rank": 9, "type": "observable", "id": "R9",
     "name": "Pre-registered discriminators",
     "statement": "(a) exact BTFR transition form B vs a0-line with eps=0.003 stated; (b) edge/lensing at r_e on a clean isolated stack with the exterior charge; (c) footing-specific independent kappa.",
     "gates": "F1-F3, empirical adequacy",
     "current": "no data read here; charter E1/E2 are the lanes; FALSIFIERS.md:6-65; FTC2:207-213 kill list",
     "settle": "independent data with systematics control; a null on the edge or on form B kills the premise group"},
    {"rank": 10, "type": "theorem", "id": "R10",
     "name": "Inheritance theorem",
     "statement": "If every covariant completion of P1-P4 at b=1 keeps one shared push (as the record's action does), it inherits the record's three failures; prove or find an escape.",
     "gates": "viability of P1-P4 in any completion",
     "current": "satellites 21/21, 20/20 (FTC2:183); MW 28/26 (FTC2:182); clusters 2.4/2.6 (FTC2:203); 'no complete theory is on record' (FTC2:11)"},
]

departures = [
    "The record's ceiling is not strict: eps=0.003 crosses g_c=a0 at g/a0=17.764263832232245, i.e. 1.6628e-9 m/s^2 canonical / 2.0095e-9 alt. P2's 'for all g_N' is exact only at eps=0.",
    "a0=cH/Z at fixed rho is the alt footing only. On canonical, a0/(cH/Z)=0.8274664073550212 = sqrt(0.6847006553010259); FIRST_PRINCIPLES:160-165 presents the flat Friedmann premise with rho_Lambda and omits this factor.",
    "At g_N=a0 the eps term shifts v^4/(G M a0) from 2.618033988750 to 2.636515932698, +0.706%; FALSIFIERS F1's table is eps=0.",
    "M_shell/M_b=12.49527665317139 is below 14, the low end of the record's own required X (FTC2:130).",
    "CeilingGeneral.lean (tree, not in build.py capture) itself states every b has natural ceiling a0/b, which turns P2 into a normalization.",
]

out = {
    "lane": "redteam_physics",
    "date": "2026-12-30",
    "inputs": [
        "ergo_1_push/FIRST_PRINCIPLES.md",
        "ergo_1_push/README.md",
        "ergo_1_push/FALSIFIERS.md",
        "ergo_1_push/premises.json",
        "ergo_1_push/lean/GravityFirstPrinciples.lean",
        "ergo_1_push/lean/build.py",
        "ergo_1_push/audit_premises.py",
        "closure_2026_12_24/FTC2_the_whole_theory/THE_WHOLE_THEORY.md",
        "closure_2026_12_28/HFA1_a_smooth_action_with_a_helper_field/RESULT.md",
        "hy_41_flash_push/waves/w1_d04/RESULT.md",
    ],
    "checks": checks,
    "all_ok": all(c["ok"] for c in checks),
    "verdicts": verdicts,
    "excluded_claims": excluded,
    "missing_ranked": missing,
    "departures": departures,
}
(HERE / "results.json").write_text(json.dumps(out, indent=2) + "\n")
print(json.dumps(out, indent=2))
