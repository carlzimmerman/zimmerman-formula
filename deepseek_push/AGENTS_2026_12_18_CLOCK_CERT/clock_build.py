#!/usr/bin/env python3
"""CL1 build: writes CL1.lean and the negated twin CL1_MUTATE.lean from clock_facts.json,
compiles both with the repo's Lean project, reads the #print axioms lines, and ends
"BUILD: READY" only when CL1.lean exits 0 with clean axioms and every MUTATE theorem errors.

  python3 clock_build.py

Information only; no gate word; kappa = 1/2, 5.41 and L* FITTED.
"""
import json, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
LEAN_DIR = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
REL = os.path.relpath(HERE, LEAN_DIR)
F = json.load(open(os.path.join(HERE, "clock_facts.json")))

ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
LOG = []


def P(s=""):
    print(s, flush=True)
    LOG.append(s)


# ------------------------------------------------------------------ items
# each item: name, binders, conclusion, proof
items = []


def add(name, binders, concl, proof):
    items.append(dict(name=name, binders=binders, concl=concl, proof=proof))


# structural: the implied-a0 identity (SB1/SB4 estimator)
add("implied_a0_identity",
    "(a0 gbar gobs glaw R y : ℝ) (ha0 : a0 ≠ 0) (hy0 : y ≠ 0)\n"
    "    (hy : gbar = y * a0) (hR : gobs = R * glaw) (hg : glaw ^ 2 = gbar ^ 2 + a0 * gbar)",
    "(gobs ^ 2 - gbar ^ 2) / gbar = a0 * (R ^ 2 * (1 + y) - y)",
    "by\n  have hgbar : gbar ≠ 0 := by rw [hy]; exact mul_ne_zero hy0 ha0\n"
    "  subst hR\n  have h1 : (R * glaw) ^ 2 = R ^ 2 * (gbar ^ 2 + a0 * gbar) := by rw [mul_pow, hg]\n"
    "  rw [h1, hy]\n  field_simp\n  ring")
# the exponent-half identities
add("exp_half_sq", "(z : ℝ)", "(Real.exp (z / 2)) ^ 2 = Real.exp z",
    "by\n  rw [sq, ← Real.exp_add]\n  congr 1\n  ring")
add("log_local", "(a0 z : ℝ) (ha0 : 0 < a0)",
    "Real.log (a0 * Real.exp (z / 2)) = Real.log a0 + z / 2",
    "by\n  rw [Real.log_mul (ne_of_gt ha0) (ne_of_gt (Real.exp_pos _)), Real.log_exp]")
add("sqrt_local", "(z : ℝ)", "Real.sqrt (Real.exp z) = Real.exp (z / 2)",
    "by rw [← Real.exp_half]")
add("a0_local_density", "(κ c G ρΛ z : ℝ) (h : 0 ≤ G * ρΛ)",
    "κ * c * Real.sqrt (G * (ρΛ * Real.exp z)) =\n"
    "      κ * c * Real.sqrt (G * ρΛ) * Real.exp (z / 2)",
    "by\n  have h2 : G * (ρΛ * Real.exp z) = (G * ρΛ) * Real.exp z := by ring\n"
    "  rw [h2, Real.sqrt_mul h, ← Real.exp_half]\n  ring")
add("four_beta_ln10", "",
    "(4 : ℝ) * (1 / (8 * Real.log 10)) * Real.log 10 = 1 / 2",
    "by\n  have h : Real.log 10 ≠ 0 := ne_of_gt (Real.log_pos (by norm_num))\n"
    "  field_simp\n  ring")

# numeric facts: record rows SBeff slope (both footings)
s = F["sparc_sbeff"]
add("sbeff_slope_over_three", "", f"(3 : ℝ) * {s['se']} < {s['slope']}", "by norm_num")
add("sbeff_slope_under_four", "", f"({s['slope']} : ℝ) < 4 * {s['se']}", "by norm_num")
add("sbeff_alt_matches", "", f"|({s['alt_slope']} : ℝ) - {s['slope']}| < 0.001", "by norm_num [abs_lt]")
# T, fg, MHI/L, lSig
t = F["sparc_type"]
add("type_slope_below_minus_three", "", f"({t['slope']} : ℝ) < -3 * {t['se']}", "by norm_num")
add("type_slope_abs_under_four", "", f"-({t['slope']} : ℝ) < 4 * {t['se']}", "by norm_num")
add("type_alt_matches", "", f"|({t['alt_slope']} : ℝ) - {t['slope']}| < 0.001", "by norm_num [abs_lt]")
fg = F["sparc_fg"]
add("fg_slope_over_two", "", f"2 * {fg['se']} < -({fg['slope']} : ℝ)", "by norm_num")
add("fg_slope_under_three", "", f"-({fg['slope']} : ℝ) < 3 * {fg['se']}", "by norm_num")
mh = F["sparc_mhil"]
add("mhil_slope_over_two", "", f"2 * {mh['se']} < -({mh['slope']} : ℝ)", "by norm_num")
ls = F["sparc_lsig"]
add("lsig_ns", "", f"|({ls['slope']} : ℝ)| < 2 * {ls['se']}", "by norm_num [abs_lt]")
gr = F["sparc_gasrich"]
add("gasrich_over_two", "", f"(2 : ℝ) * {gr['se']} < {gr['slope']}", "by norm_num")
st = F["sparc_starich"]
add("starich_within_two", "", f"({st['slope']} : ℝ) < 2 * {st['se']}", "by norm_num")
q1 = F["sparc_q1"]
add("q1_over_two", "", f"(2 : ℝ) * {q1['se']} < {q1['slope']}", "by norm_num")
fd = F["sparc_fd4"]
add("uma_reverses_ns", "", f"|({fd['slope']} : ℝ)| < 2 * {fd['se']}", "by norm_num [abs_lt]")
jt = F["sparc_joint_sbeff_t"]
add("joint_sbeff_ns", "", f"|({jt['beta']} : ℝ)| < 2 * {jt['se']}", "by norm_num [abs_lt]")
add("joint_t_ns", "", f"|({jt['t']} : ℝ)| < 2 * {jt['t_se']}", "by norm_num [abs_lt]")
q = F["sparc_quartiles"]["mean_a0eff"]
add("quartiles_monotone", "",
    f"({q[0]} : ℝ) < {q[1]} ∧ ({q[1]} : ℝ) < {q[2]} ∧ ({q[2]} : ℝ) < {q[3]}",
    "by norm_num")
f1 = F["sparc_formula_F1"]
add("zeropoint_near_one", "", f"|({f1['a0eff_at_mean']} : ℝ) - 1| < 0.05", "by norm_num [abs_lt]")
add("intercept_ns", "", f"|({f1['intercept']} : ℝ)| < 2 * {f1['intercept_se']}", "by norm_num [abs_lt]")
bv = F["rb3_bv"]
add("bv_over_one_under_two", "",
    f"({bv['se']} : ℝ) < {bv['slope']} ∧ ({bv['slope']} : ℝ) < 2 * {bv['se']}", "by norm_num")
add("bv_no_extra", "", f"|({bv['with_sbeff_bv']} : ℝ)| < {bv['with_sbeff_bv_se']}", "by norm_num [abs_lt]")
sb2 = F["sb2"]
add("sb2_beta_over_three", "", f"(3 : ℝ) * {sb2['corr_se']} < {sb2['corr_beta']}", "by norm_num")
add("sb2_corr_below_indep", "", f"(2 : ℝ) * {sb2['corr_sigint']} < {sb2['indep_sigint']}", "by norm_num")
add("sb2_sigint_near_paper", "",
    f"|({sb2['corr_sigint']} : ℝ) - {sb2['paper_corr_sigint']}| < 0.02", "by norm_num [abs_lt]")
gq = F["gqs1"]
add("gqs1_exponent_half", "", f"|({gq['exp4beta']} : ℝ) - 1 / 2| < {gq['exp4beta_se']}", "by norm_num [abs_lt]")
add("gqs1_beta_implied", "", f"|({gq['beta']} : ℝ) - {gq['beta_half']}| < 0.001", "by norm_num [abs_lt]")

HEAD = """/-
CL1: Lean certificate for the arithmetic and algebra of the a0_eff (clock) anomaly, and nothing
else. Numbers come from clock_facts.json (SB2/SB4/SB5 record rows, QW11 pinned data_v3.json;
GQS1 Diag 4). Certified: the implied-a0 identity (one SPARC row), the exponential/square-root
identities behind the exponent-1/2 reading, the exact 1/(8 ln 10) value of the half exponent
beta, and numerical inequalities on the quoted slopes and z-values. NOT certified: the physics
(that the anomaly is real, that a0 is a clock quantity, that the fits are right) — those are
data statements. Information only; no gate word; kappa = 1/2, 5.41 and L* FITTED.
-/
import Mathlib

namespace {ns}

"""


def body(neg):

    out = []
    for it in items:
        concl = it["concl"]
        if neg:
            c = concl.strip()
            concl = f"¬ ({c})"
        bind = it["binders"]
        if bind:
            out.append(f"theorem {it['name']} {bind} :\n    {concl} := {it['proof']}\n")
        else:
            out.append(f"theorem {it['name']} :\n    {concl} := {it['proof']}\n")
    return "\n".join(out)


ax = "\n".join(f"#print axioms CL1.{it['name']}" for it in items)
open(os.path.join(HERE, "CL1.lean"), "w").write(
    HEAD.format(ns="CL1") + body(False) + "\nend CL1\n\n" + ax + "\n")
open(os.path.join(HERE, "CL1_MUTATE.lean"), "w").write(
    HEAD.format(ns="CL1_MUTATE") + body(True) + "\nend CL1_MUTATE\n")
P(f"Lean: {len(items)} theorems written, and the negated twin")


def run(cmd, cwd, out):
    r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    txt = (r.stdout + r.stderr).replace(os.path.expanduser("~"), "~")
    open(out, "w").write(txt + f"exit {r.returncode}\n")
    return r.returncode


rl = run(["lake", "env", "lean", f"{REL}/CL1.lean"], LEAN_DIR, os.path.join(HERE, "compile.txt"))
rm = run(["lake", "env", "lean", f"{REL}/CL1_MUTATE.lean"], LEAN_DIR, os.path.join(HERE, "compile_MUTATE.txt"))
ctxt = open(os.path.join(HERE, "compile.txt")).read()
merr = open(os.path.join(HERE, "compile_MUTATE.txt")).read().count("error")
P(f"Lean: CL1.lean exit {rl} (must be 0); CL1_MUTATE.lean exit {rm} with {merr} errors (must be >= {len(items)})")

# read the #print axioms lines
bad = []
seen = 0
for line in ctxt.splitlines():
    if "depends on axioms:" in line or "does not depend on any axioms" in line:
        seen += 1
        if "sorryAx" in line:
            bad.append(line)
        if "depends on axioms:" in line:
            axs = [x.strip() for x in line.split("[")[-1].rstrip("]").split(",")]
            for a in axs:
                if a not in ALLOWED:
                    bad.append(line)
P(f"axioms: {seen} theorem lines, bad: {len(bad)}")
for b in bad:
    P("  BAD " + b)
ok = (rl == 0) and (rm != 0) and (merr >= len(items)) and (seen >= len(items)) and not bad
P("BUILD: READY" if ok else "BUILD: NOT-READY")
open(os.path.join(HERE, "clock_build.out"), "w").write("\n".join(LOG) + "\n")
sys.exit(0 if ok else 1)
