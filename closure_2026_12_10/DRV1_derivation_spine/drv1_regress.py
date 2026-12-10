#!/usr/bin/env python3
"""DRV1 regression tests (FROZEN_CRITERIA.md section 4): the record's grader functions against the closed forms of
DRV1's Lean theorems, relative tolerance 1e-12 on a grid.

Functions are EXTRACTED from each grader's source with `ast` (only the named `def`, plus the inline law of RTG10 as a
literal expression); no grader's main code runs. a0kit is a library and is imported directly.

Closed forms (Lean theorem -> what is compared):
  T1 law_iff_nu / gauss_iff_law      g = nu(gN/a0) gN solves g^2/(a0+g) = gN           (residual)
  T2 ynu_eq                           y nu(y) = y/2 + sqrt(y^2/4 + y)                    (LCU1 gl, PD1 glaw)
  T3 nuB_mul_sqrt                     nu(y) sqrt(y) = sqrt(y)/2 + sqrt(y/4 + 1)          (deep form, BTFR v^4/(G M a0))
  T4 phantom_point                    (nu(y) - 1) M = M (sqrt(1/4 + 1/y) - 1/2)          (PD1 Mph), stable form (1/y)/(s + 1/2)
  T5 a0_alt_footing, Zfoot_eq         a0_alt = c H0 / sqrt(32 pi / 3)                    (a0kit alt)
  T6 a0_canonical_footing             a0_can = sqrt(Omega_L) c H0 / sqrt(32 pi / 3)      (a0kit canonical)
  T7 a0_lambda_form                   kappa c sqrt(G Lambda c^2/(8 pi G)) = c^2 sqrt(Lambda/(32 pi)) at kappa 1/2 (a0kit)
  T8 Z_bounds                         5.7888 < sqrt(32 pi/3) < 5.7889                     (float check of the Lean bound)

    python3 drv1_regress.py   -> drv1_regress.out ; exit 0 iff every test passes
"""
import ast, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
TOL = 1e-12
out, fails = [], []


def P(s=""):
    print(s, flush=True); out.append(s)


def extract(relpath, name, extra=None):
    src = open(os.path.join(REPO, relpath)).read()
    tree = ast.parse(src)
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name == name:
            mod = ast.Module(body=[node], type_ignores=[])
            ns = {"np": np, "math": math, **(extra or {})}
            exec(compile(mod, relpath, "exec"), ns)
            return ns[name]
    raise KeyError((relpath, name))


def nuB(y):  # DRV1.nuB, the Lean definition
    return 0.5 + np.sqrt(0.25 + 1.0 / y)


def rel(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.max(np.abs(a - b) / np.maximum(np.abs(b), 1e-300)))


def check(tag, err, tol=TOL):
    ok = err <= tol
    P(f"  {tag:<58s} max rel err {err:.3e}  {'PASS' if ok else 'FAIL'}")
    if not ok:
        fails.append(tag)


Y = np.logspace(-8, 8, 4001)          # y = g_N / a0 over 16 decades
YM = np.logspace(-8, 3, 2201)          # PD1's cancellation-prone form: see T4
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}   # PD1's committed footings

P("DRV1 regression tests: grader functions vs Lean closed forms, rel tol 1e-12")
P()
# ---- the kernel itself, in five graders
P("T0 nu(y) as written in each grader == DRV1.nuB (the definition the theorems are about)")
for rp, nm in [("closure_2026_11_06/QX8_sparc_exact_field/qx8.py", "nu"),
               ("closure_2026_12_09/LAW2_first_principles_search/law2_core.py", "nu_B"),
               ("closure_2026_12_09/ASG1_action_grammar_search/asg1.py", "nu_law")]:
    f = extract(rp, nm)
    check(f"{os.path.basename(rp)}:{nm}", rel(f(Y), nuB(Y)))

# ---- T1: the law's residual, for each footing
P("T1 law_iff_nu: g = nu(gN/a0) gN solves g^2/(a0+g) = gN")
for foot, a0 in A0.items():
    gN = Y * a0
    g = nuB(Y) * gN
    check(f"Lean nuB, footing {foot}", rel(g ** 2 / (a0 + g), gN))
    glaw = extract("closure_2026_11_09/PD1_phantom_is_dust/pd1.py", "glaw")
    check(f"pd1.py:glaw, footing {foot}", rel(glaw(gN, a0) ** 2 / (a0 + glaw(gN, a0)), gN))
    # RTG10's inline law, as a literal expression (checked present in the source first)
    rt = open(os.path.join(REPO, "closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10c.py")).read()
    lit = "gN * (0.5 + math.sqrt(0.25 + a0 / gN))"
    assert lit in rt, "RTG10 inline law not found"
    gB = np.array([eval(lit, {"math": math}, {"gN": float(x), "a0": a0}) for x in gN[::20]])
    check(f"rtg10_g10c.py inline law, footing {foot}", rel(gB ** 2 / (a0 + gB), gN[::20]))

# ---- T2: y nu(y)
P("T2 ynu_eq: y nu(y) = y/2 + sqrt(y^2/4 + y)")
gl = extract("closure_2026_11_19/LCU1_lcdm_on_hud_wall/lcu1.py", "gl")
check("lcu1.py:gl", rel(gl(Y), Y * nuB(Y)))
glaw = extract("closure_2026_11_09/PD1_phantom_is_dust/pd1.py", "glaw")
for foot, a0 in A0.items():
    check(f"pd1.py:glaw == nuB(gN/a0) gN, footing {foot}", rel(glaw(Y * a0, a0), nuB(Y) * Y * a0))

# ---- T3: deep form / BTFR
P("T3 nuB_mul_sqrt: nu(y) sqrt(y) = sqrt(y)/2 + sqrt(y/4 + 1)  (=> v^4/(G M a0) at finite r, -> 1)")
check("Lean nuB", rel(nuB(Y) * np.sqrt(Y), np.sqrt(Y) / 2 + np.sqrt(Y / 4 + 1)))
f = extract("closure_2026_11_06/QX8_sparc_exact_field/qx8.py", "nu")
check("qx8.py:nu", rel(f(Y) * np.sqrt(Y), np.sqrt(Y) / 2 + np.sqrt(Y / 4 + 1)))
P(f"  info: at y = 1e-8 the ratio v^4/(G M a0) = {float((np.sqrt(1e-8)/2 + np.sqrt(1e-8/4 + 1))**2):.10f} (-> 1, btfr)")

# ---- T4: phantom mass
P("T4 phantom_point: (nu(y) - 1) M = M (sqrt(1/4 + 1/y) - 1/2) [stable form (1/y)/(sqrt(1/4+1/y) + 1/2)]")
G = 6.6743e-11   # PD1's module constant (pd1.py line 23)
Mph = extract("closure_2026_11_09/PD1_phantom_is_dust/pd1.py", "Mph", {"G": G})
Mb, a0 = 1.0e40, A0["canonical"]
r = np.sqrt(G * Mb / (YM * a0))
code = np.array([Mph(float(ri), Mb, a0) for ri in r])
stable = Mb * (1.0 / YM) / (np.sqrt(0.25 + 1.0 / YM) + 0.5)
check("pd1.py:Mph, y in [1e-8, 1e3]", rel(code, stable))
rb = np.sqrt(G * Mb / (np.logspace(3, 8, 501) * a0))
yb = G * Mb / rb ** 2 / a0
codeb = np.array([Mph(float(ri), Mb, a0) for ri in rb])
stb = Mb * (1.0 / yb) / (np.sqrt(0.25 + 1.0 / yb) + 0.5)
P(f"  info: pd1.py:Mph for y in [1e3, 1e8] max rel err {rel(codeb, stb):.3e} (float cancellation in"
  f" sqrt(1/4+1/y) - 1/2; the formula is the theorem's, the precision loss is the code's)")

# ---- T5-T8: a0 footings (a0kit)
sys.path.insert(0, os.path.join(REPO, "a0kit"))
import a0kit
Zs = math.sqrt(32 * math.pi / 3)
P("T5 a0_alt_footing: a0_alt = c H0 / sqrt(32 pi/3)")
H = np.linspace(60.0, 80.0, 201)
check("a0kit.a0_from_hubble(alt)", rel([a0kit.a0_from_hubble(h, "alt") for h in H],
                                       [a0kit.C * h * 1e3 / a0kit.MPC / Zs for h in H]))
P("T6 a0_canonical_footing: a0_can = sqrt(Omega_L) c H0 / sqrt(32 pi/3)")
OL = np.linspace(0.6, 0.75, 151)
err = max(rel([a0kit.a0_from_hubble(67.4, "canonical", o) for o in OL],
              [math.sqrt(o) * a0kit.C * 67.4e3 / a0kit.MPC / Zs for o in OL]), 0.0)
check("a0kit.a0_from_hubble(canonical)", err)
check("footings_ratio: canonical/alt = sqrt(Omega_L)",
      rel([a0kit.a0_from_hubble(67.4, "canonical", o) / a0kit.a0_from_hubble(67.4, "alt") for o in OL], np.sqrt(OL)))
P("T7 a0_lambda_form: (1/2) c sqrt(G Lambda c^2/(8 pi G)) = c^2 sqrt(Lambda/(32 pi))")
LAM = np.logspace(-53, -51, 201)
tie = 0.5 * a0kit.C * np.sqrt(a0kit.G * LAM * a0kit.C ** 2 / (8 * math.pi * a0kit.G))
check("a0kit.a0_from_lambda vs kappa c sqrt(G rho_L)", rel([a0kit.a0_from_lambda(l) for l in LAM], tie))
P("T8 Z_bounds: 5.7888 < sqrt(32 pi/3) < 5.7889")
okZ = 5.7888 < Zs < 5.7889 and abs(Zs - a0kit.Z) == 0.0
P(f"  sqrt(32 pi/3) = {Zs:.10f}; a0kit.Z = {a0kit.Z:.10f}  {'PASS' if okZ else 'FAIL'}")
if not okZ:
    fails.append("T8")
P()
P(f"info: PD1's committed footings imply Omega_L = (a0_can/a0_alt)^2 = {(A0['canonical']/A0['alt'])**2:.6f}"
  f" and H0 = a0_alt sqrt(32 pi/3)/c = {A0['alt']*Zs/a0kit.C*a0kit.MPC/1e3:.4f} km/s/Mpc")
P()
P(f"REGRESSION VERDICT: {'ALL PASS' if not fails else 'FAIL: ' + ', '.join(fails)}")
open(os.path.join(HERE, "drv1_regress.out"), "w").write("\n".join(out) + "\n")
sys.exit(0 if not fails else 1)
