#!/usr/bin/env python3
"""DRV1 addendum A1 regressions (FROZEN_CRITERIA_A1.md section 2): the record's numerics and printed equations
against the closed forms of the A1 Lean theorems. Relative tolerance 1e-12 wherever a closed form exists.

  R1 S14b  GTL3 gtl3_sympy_g8a.json strings (Kin_eta0_zz, Gy, Vss, effective coefficient, tensor) vs DRV1.Health's
           closed forms (kin_entries, sigma_eliminated / kinEff, tensor_minkowski): symbolic difference 0 and
           numerical agreement on a random grid.
  R2 S12d  KM3 stored rows alpha_1, alpha_2, eta_N vs -4 alpha_c, alpha2BPS, nordtvedt's right side.
  R3 S12d  KM3's printed O(e^2) equations E_n, E_z (KM3_chk_one_pn.out) vs m^2/r^2 eqN / eqZ, symbolically and at
           random points; KM3's P1 (G_N/G, gamma) and P2 (b, d, beta) strings vs static_linear / beta_one.
  R4 S12d  alpha2_bps_vs_fj: Solar's FJ formula at the clock map minus BPS = alpha_c^2 (alpha_c + 3 c_2)/(2 c_2 (2 - alpha_c)).
  R5 S10c  slab_exact / cylinder_exact: g obtained by integrating the QUMOND equation g' = (nu g_N)' (slab, from
           g(0) = 0) and (R g)' = (R nu g_N)' (cylinder, from the axis) at 30 digits equals the algebraic law, each
           footing; lawField equals PD1's grader law.
  R6 S13d  eds_growing / eds_decaying: t^(2/3) and t^(-1) annihilated by the EdS operator (30-digit derivatives).
  R7 S13d  CO1's stored B2 best fit omega_d / omega_b against X = 5.41: INFORMATION ONLY (X is fitted and the ratio
           is a fit's output; no 1e-12 closed form exists for the Boltzmann numerics).

    python3 drv1_a1_regress.py   -> drv1_a1_regress.out ; exit 0 iff every graded test passes
"""
import ast, json, math, os, random, re, sys
import numpy as np
import sympy as sp
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
TOL = 1e-12
out, fails = [], []
random.seed(20261210)
mp.mp.dps = 30


def P(s=""):
    print(s, flush=True); out.append(s)


def check(tag, err, tol=TOL):
    ok = err <= tol
    P(f"  {tag:<64s} max rel err {float(err):.3e}  {'PASS' if ok else 'FAIL'}")
    if not ok:
        fails.append(tag)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


# ---------------------------------------------------------------- R1 S14b
P("R1 S14b: GTL3 G8a sympy strings vs DRV1.Health closed forms")
g8a = json.load(open(os.path.join(REPO, "closure_2026_12_04/GTL3_every_passing_row_in_lean/gtl3_sympy_g8a.json")))
a, K, Nb, H, k, Kq2, gL, mu, eta = sp.symbols("a_ K Nb_ H k Kq2 gamma_L mu eta", real=True)
loc = {"a_": a, "K": K, "Nb_": Nb, "H": H, "k": k, "Kq2": Kq2, "gamma_L": gL, "eta": eta}
S = {key: sp.sympify(g8a[key], locals=loc) for key in
     ("Kin_eta0_zz", "Gy_eta0", "Vss_eta0", "effective_kinetic_x2_after_sigma", "tensor_kin", "tensor_grad")}
lean = {  # DRV1.Health, transcribed: KQ2 = 2 mu^2 is substituted where the record keeps Kq2 symbolic
    "Kin_eta0_zz": Kq2 * a ** 3 / (4 * H ** 2 * K * Nb ** 3),
    "Gy_eta0": a * k ** 2 / (4 * H),
    "Vss_eta0": Nb * k ** 2 * (K * a ** 2 + gL * k ** 2) / (2 * a),
    "effective_kinetic_x2_after_sigma": a ** 3 * (K * Kq2 * a ** 2 + 2 * K * Nb ** 2 * k ** 2 + Kq2 * gL * k ** 2)
                                         / (4 * H ** 2 * K * Nb ** 3 * (K * a ** 2 + gL * k ** 2)),
    "tensor_kin": 1 / (16 * K),
    "tensor_grad": k ** 2 / (16 * K),
}
elim = lean["Kin_eta0_zz"] + 4 * lean["Gy_eta0"] ** 2 / lean["Vss_eta0"]
P(f"  symbolic: sigma_eliminated identity (Kin_zz + 4 Gy^2/Vss - kinEff) simplifies to "
  f"{sp.simplify(elim - lean['effective_kinetic_x2_after_sigma'])}")
if sp.simplify(elim - lean["effective_kinetic_x2_after_sigma"]) != 0:
    fails.append("R1 sigma identity")
P(f"  symbolic: tensor omega^2/k^2 = {sp.simplify(lean['tensor_grad'] / lean['tensor_kin'] / k ** 2)}"
  f" (record {g8a['tensor_omega2_over_k2']})")
for key in lean:
    d = sp.simplify(S[key] - lean[key])
    P(f"  symbolic: {key}: record - Lean = {d}")
    if d != 0:
        fails.append(f"R1 symbolic {key}")
    f1 = sp.lambdify((a, K, Nb, H, k, Kq2, gL), S[key], "mpmath")
    f2 = sp.lambdify((a, K, Nb, H, k, Kq2, gL), lean[key], "mpmath")
    err = 0
    for _ in range(200):
        args = [mp.mpf(random.uniform(0.1, 3)) for _ in range(7)]
        args[5] = 2 * mp.mpf(random.uniform(0, 2)) ** 2  # Kq2 = 2 mu^2
        err = max(err, rel(f1(*args), f2(*args)))
    check(f"{key} on 200 random points", err)

# ---------------------------------------------------------------- R2 S12d
P("R2 S12d: KM3 stored rows vs -4 alpha_c, alpha2BPS, nordtvedt")
km3 = json.load(open(os.path.join(REPO, "real_research/khronon_momentum_2026/KM3_chk_one_pn_results.json")))
rows = km3["numbers"]["P3_P5"]["rows"]
e1 = e2 = e3 = 0.0
for key, v in rows.items():
    ac, c2 = (float(x) for x in re.match(r"alpha_c=([^/]+)/c2=(.+)", key).groups())
    e1 = max(e1, rel(v["alpha1"], -4 * ac))
    e2 = max(e2, rel(v["alpha2"], ac * (ac - c2) / (2 * c2)))
    e3 = max(e3, rel(v["eta_N"], 4 * ac + ac * (ac - c2) / (3 * c2)))
check(f"alpha_1 = -4 alpha_c ({len(rows)} rows)", e1)
check(f"alpha_2 = alpha2BPS ({len(rows)} rows)", e2)
check(f"eta_N = 4 alpha_c + alpha_c (alpha_c - c2)/(3 c2) ({len(rows)} rows)", e3)
check("Mercury factor (2 + 2 gamma - beta)/3 = 1", rel(km3["numbers"]["P3_P5"]["mercury_factor"], 1.0))

# ---------------------------------------------------------------- R3 S12d
P("R3 S12d: KM3 printed O(e^2) equations and P1/P2 strings vs DRV1.PPN")
txt = open(os.path.join(REPO, "real_research/khronon_momentum_2026/KM3_chk_one_pn.out")).read()
acs, b, d, c1, m, r = sp.symbols("alpha_c b d c1 m r", real=True)
L3 = {"alpha_c": acs, "b": b, "d": d, "c1": c1, "m": m, "r": r}
eqN = -4 * acs * b + 2 * acs * c1 - acs - 2 * c1 ** 2 - 8 * d
eqZ = acs - 8 * b - 2 * c1 ** 2 + 4 * c1 - 8 * d - 4
for tag, lean_e in (("E_n", eqN), ("E_z", eqZ)):
    mm = re.search(tag + r":\s+O\(e\) = 0;\s+O\(e\^2\) = (.+)", txt)
    rec = sp.sympify(mm.group(1).strip(), locals=L3)
    dd = sp.simplify(rec - m ** 2 / r ** 2 * lean_e)
    P(f"  symbolic: {tag}: record - m^2/r^2 * Lean = {dd}")
    if dd != 0:
        fails.append(f"R3 symbolic {tag}")
    f1 = sp.lambdify((acs, b, d, c1, m, r), rec, "mpmath")
    f2 = sp.lambdify((acs, b, d, c1, m, r), m ** 2 / r ** 2 * lean_e, "mpmath")
    err = 0
    for _ in range(200):
        args = [mp.mpf(random.uniform(-2, 2)) for _ in range(4)] + [mp.mpf(random.uniform(0.1, 3)) for _ in range(2)]
        err = max(err, rel(f1(*args), f2(*args)) if abs(f2(*args)) > 1e-20 else abs(f1(*args)))
    check(f"{tag} on 200 random points", err)
p1, p2 = km3["numbers"]["P1"], km3["numbers"]["P2"]
dd = sp.simplify(sp.sympify(p1["GN_over_G"], locals=L3) - 1 / (1 - acs / 2))
P(f"  symbolic: P1 GN_over_G - 1/(1 - alpha_c/2) = {dd}; gamma {p1['gamma']} (static_linear: psi = phi)")
if dd != 0 or p1["gamma"] != "1":
    fails.append("R3 P1")
dd = sp.simplify(sp.sympify(p2["d"], locals=L3) - (acs - 2) / 8)
P(f"  symbolic: P2 d - (alpha_c - 2)/8 = {dd}; b {p2['b']}, beta {p2['beta']}, gamma used {p2['gamma_used']} (beta_one)")
if dd != 0 or p2["b"] != "0" or p2["beta"] != "1" or p2["gamma_used"] != "1":
    fails.append("R3 P2")
sol = sp.solve([eqN.subs(c1, 1), eqZ.subs(c1, 1)], [b, d], dict=True)
sol2 = sp.solve([eqN.subs(c1, 2), eqZ.subs(c1, 2)], [b, d], dict=True)
P(f"  sympy solve, gamma = 1: {sol}; gamma = 2 control: {sol2} (beta = 1 + b = {1 + sol2[0][b]})")
if sol != [{b: 0, d: acs / 8 - sp.Rational(1, 4)}] or sol2[0][b] != sp.Rational(1, 2):
    fails.append("R3 solve")

# ---------------------------------------------------------------- R4 S12d
P("R4 S12d: alpha2_bps_vs_fj with Solar's FJ formula at the clock map")
def alpha1FJ(c1_, c3, c4):
    return -8 * (c3 ** 2 + c1_ * c4) / (2 * c1_ - c1_ ** 2 + c3 ** 2)
def alpha2FJ(c1_, c2_, c3, c4):
    return alpha1FJ(c1_, c3, c4) / 2 - (c1_ + 2 * c3 - c4) * (2 * c1_ + 3 * c2_ + c3 + c4) / ((c1_ + c2_ + c3) * (2 - c1_ - c4))
err = 0
for _ in range(200):
    KB, ac, c2v = (mp.mpf(random.uniform(0.01, 0.9)) for _ in range(3))
    lhs = alpha2FJ(KB, c2v, -KB, ac - KB) - ac * (ac - c2v) / (2 * c2v)
    err = max(err, rel(lhs, ac ** 2 * (ac + 3 * c2v) / (2 * c2v * (2 - ac))))
check("FJ(clock map) - BPS = ac^2 (ac + 3 c2)/(2 c2 (2 - ac)), 200 points", err)

# ---------------------------------------------------------------- R5 S10c
P("R5 S10c: slab and cylinder: integrated QUMOND equation vs the algebraic law (30 digits)")
# ERRATUM (DRV1 A12, FROZEN_CRITERIA_A12.md section 2): the two values were swapped against the record
# (canonical = Omega_L rho_crit footing 9.360324825027975e-11, alt = rho_crit footing 1.1312035414413022e-10;
# drv1_regress.py line 63, PD1). Both footings were looped, so only the printed labels were wrong.
A0 = {"canonical": mp.mpf("9.360324825027975e-11"), "alt": mp.mpf("1.1312035414413022e-10")}

def nuB(y):
    return mp.mpf(1) / 2 + mp.sqrt(mp.mpf(1) / 4 + 1 / y)

def lawField(a0, x):
    return nuB(abs(x) / a0) * x if x != 0 else mp.mpf(0)

for foot, a0 in A0.items():
    gN = lambda z: -3 * a0 * mp.tanh(z)            # odd slab profile, gN(0) = 0
    h = lambda z: lawField(a0, gN(z))
    err = 0
    for z in (mp.mpf("0.05"), mp.mpf("0.3"), mp.mpf(1), mp.mpf(2.5), mp.mpf(-1.7)):
        g = mp.quad(lambda t: mp.diff(h, t), [0, z])   # g(z) = g(0) + int_0^z g'  with g' = (nu gN)'
        err = max(err, rel(g, h(z)))
    check(f"slab, footing {foot}: g(z) from g(0)=0 and g' = (nu gN)'", err)
    gNc = lambda R: -2 * a0 * R / (1 + R ** 2)      # cylinder profile, regular on the axis
    hc = lambda R: R * lawField(a0, gNc(R))
    err = 0
    for R in (mp.mpf("0.1"), mp.mpf(1), mp.mpf(4)):
        Rg = mp.quad(lambda t: mp.diff(hc, t), [0, R])
        err = max(err, rel(Rg / R, lawField(a0, gNc(R))))
    check(f"cylinder, footing {foot}: g(R) from (R g)' = (R nu gN)'", err)


def extract(relpath, name):
    tree = ast.parse(open(os.path.join(REPO, relpath)).read())
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name == name:
            ns = {"np": np, "math": math}
            exec(compile(ast.Module(body=[node], type_ignores=[]), relpath, "exec"), ns)
            return ns[name]
    raise KeyError(name)

glaw = extract("closure_2026_11_09/PD1_phantom_is_dust/pd1.py", "glaw")
Y = np.logspace(-8, 3, 400)
for foot, a0 in A0.items():
    a0f = float(a0)
    lf = np.array([float(lawField(a0, mp.mpf(y * a0f))) for y in Y[::10]])
    check(f"lawField == pd1.py:glaw (gN > 0), footing {foot}", float(np.max(np.abs(lf - glaw(Y[::10] * a0f, a0f)) / lf)))

# ---------------------------------------------------------------- R6 S13d
P("R6 S13d: Einstein-de Sitter modes")
for name, p in (("t^(2/3)", mp.mpf(2) / 3), ("t^(-1)", mp.mpf(-1))):
    err = 0
    for t in (mp.mpf("0.01"), mp.mpf("0.7"), mp.mpf(3), mp.mpf(40)):
        f = lambda s: s ** p
        d0, d1, d2 = f(t), mp.diff(f, t), mp.diff(f, t, 2)
        resid = d2 + 4 / (3 * t) * d1 - 2 / (3 * t ** 2) * d0
        err = max(err, abs(resid) / abs(d2))
    check(f"edsOp({name}) / |delta''|", err)

# ---------------------------------------------------------------- R7 S13d (information)
P("R7 S13d (INFORMATION ONLY, not graded): CO1 B2 best fit omega_d / omega_b vs X = 5.41")
co1 = open(os.path.join(REPO, "closure_2026_11_09/CO1_form_b_cosmology_computed/co1_linear.out")).read()
for foot in ("canonical", "alt"):
    mm = re.search(r"\[%s\] B2 best fit: .*?omega_b ([0-9.]+), omega_d ([0-9.]+)" % foot, co1)
    ob, od = float(mm.group(1)), float(mm.group(2))
    P(f"  {foot}: omega_b {ob}, omega_d {od}: ratio {od / ob:.4f}; X = 5.41; ratio - X = {od / ob - 5.41:+.4f}"
      f" (stored to 4 significant digits; the fit, not a closed form)")

P()
P(f"A1 REGRESSION VERDICT: {'ALL PASS' if not fails else 'FAIL: ' + ', '.join(fails)}")
open(os.path.join(HERE, "drv1_a1_regress.out"), "w").write("\n".join(out) + "\n")
sys.exit(0 if not fails else 1)
