#!/usr/bin/env python3
"""
DSR1 build: turns DSR1_draft.lean into the certified library DSR1.lean and the
negated twin DSR1_MUTATE.lean, compiles both with the repo's Lean project,
checks the #print axioms lines, and ends "BUILD: READY" only when
  * DSR1.lean exits 0 with clean axioms (no sorryAx, only propext/Classical.choice/Quot.sound),
  * DSR1_MUTATE.lean exits nonzero with at least one error per mutated theorem.

Information only; no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
"""
import os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
LEAN_DIR = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
REL = os.path.relpath(HERE, LEAN_DIR)

ALLOWED = {"propext", "Classical.choice", "Quot.sound"}

# helpers that stay TRUE in the mutant (so each physics theorem is falsified on its own)
KEEP = {
    "sqrt_83_mul_sqrt_38", "sqrt_83_mul_sqrt_38'", "iso_div", "sqrt_83_eq",
    "kms_kappa_key", "two_parameter_injective", "sinh_sq_form", "sqrt_83_gt_two",
}
# theorems whose conclusions are negated in the mutant
MUTATE = [
    "kappa_branch", "half_iff_xi", "kms_temperature_general", "kms_temperature_d3",
    "kms_acceleration", "kms_kappa", "kms_gap", "kms_ne_half", "gaussian_completion",
    "kms_half_iff_ratio", "robust_gap", "kCasimir_period", "dsr_acceleration_scale",
    "dsr_acceleration_scale_d3", "kms_equiv_tvpt", "surface_gravity_ne_half",
    "temperature_root_ne_half", "pi_ne_half", "dsr_branches_ne_half", "hierarchy_ratio",
    "hierarchy_at_horizon", "two_parameter_family", "radius_branch_ne_half", "pmax_energy",
    "radius_branch_kappa", "q_d3",
]

HEAD = r'''/-
DSR1: Lean certificate for the quantum-group / kappa-Poincare audit of the
deformation-parameter route to kappa = 1/2.

Certified algebra (no physics assumption is smuggled into the arithmetic):
  * branch identity        a0 = xi c H,  H^2 = 8 pi G rho/3  =>  kappa = xi sqrt(8 pi/3);
  * exact target branch    kappa = 1/2  <=>  xi = 1/sqrt(32 pi/3) = 1/Z;
  * KMS temperature        T = kappa c^2/(d k_B), kappa = d hbar H/(2 pi c^2)  =>  T = hbar H/(2 pi k_B);
  * TVP-T                  a_T = c k_B T/hbar  =>  a_T = c H/(2 pi);
  * DSR-KMS alone          kappa = sqrt(2/(3 pi)) = 0.460659 < 1/2, gap > 1/100;
  * Maxwellian completion  a0 = (c H/(2 pi)) sqrt(3 pi/8) = (1/2) c sqrt(G rho);
  * necessity              kappa = 1/2  <=>  the moment ratio is exactly sqrt(3 pi/8);
  * robustness             any correction |delta| <= 1/100 cannot reach 1/2 from the KMS branch;
  * two parameters         kappa^{-1} = R log q is injective in q at fixed R (Lambda does not fix kappa);
  * Casimir period         the kappa-Poincare Casimir has imaginary period 2 pi i kappa;
  * DSR acceleration scale a_kappa = kappa c^3/hbar = d c H/(2 pi) for that kappa;
  * hierarchy              a0/a_kappa = hbar H/(Z kappa c^2) generally, = 2 pi/(d Z) at the horizon;
  * exclusion              kappa c^2 = hbar H (the maximum momentum energy is the dS scale);
  * natural branches       surface gravity, KMS circumference, and temperature root are all != 1/2.

NOT certified: that the kappa-Minkowski algebra is the correct horizon algebra, that
T = kappa c^2/(2 pi k_B) is the physical KMS temperature, that the velocity ensemble is
Maxwellian, or any measured number.  Those are physics/model statements.  Information only;
no gate word; frozen v3s kappa = 1/2 FITTED; footings never pooled.
-/
'''

BODY = open(os.path.join(HERE, "DSR1_draft.lean")).read()

# strip the draft's own leading comment (keep import/namespace/defs/theorems)
body = BODY
if body.startswith("/-"):
    body = body[body.index("import Mathlib"):]

# theorem blocks
pat = re.compile(r"(?ms)^theorem ([\w']+)(.*?)\s*:= by\n(.*?)(?=^theorem |^noncomputable def |^end )")

def split_concl(stmt):
    depth = 0
    last = None
    for i, ch in enumerate(stmt):
        if ch in "([{":
            depth += 1
        elif ch in ")]}":
            depth -= 1
        elif ch == ":" and depth == 0:
            last = i
    return stmt[:last], stmt[last + 1:]

names = [m.group(1) for m in pat.finditer(body)]
assert len(names) == 34, names

mut = body
for m in list(pat.finditer(body)):
    name = m.group(1)
    if name not in MUTATE:
        continue
    stmt, proof = m.group(2), m.group(3)
    head, concl = split_concl(stmt)
    repl = f"theorem {name}{head}: ¬ (\n  {concl.strip()}\n    ) := by\n{proof}"
    mut = mut.replace(m.group(0), repl)

open(os.path.join(HERE, "DSR1.lean"), "w").write(
    HEAD + "\n" + body + "\n" + "\n".join(f"#print axioms DSR1.{n}" for n in names) + "\n")
open(os.path.join(HERE, "DSR1_MUTATE.lean"), "w").write(
    HEAD.replace("DSR1:", "DSR1_MUTATE (negated twin):") + "\n" + mut)

def run(cmd, out):
    r = subprocess.run(cmd, cwd=LEAN_DIR, capture_output=True, text=True)
    txt = (r.stdout + r.stderr).replace(os.path.expanduser("~"), "~")
    open(os.path.join(HERE, out), "w").write(txt + f"\nexit {r.returncode}\n")
    return r.returncode, txt

print(f"theorems: {len(names)}; mutated: {len(MUTATE)}; kept true: {sorted(KEEP)}")
rc1, t1 = run(["lake", "env", "lean", f"{REL}/DSR1.lean"], "compile.txt")
rc2, t2 = run(["lake", "env", "lean", f"{REL}/DSR1_MUTATE.lean"], "compile_MUTATE.txt")
errs = t2.count("error")
bad = []
seen = 0
for line in t1.splitlines():
    if "depends on axioms:" in line or "does not depend on any axioms" in line:
        seen += 1
        if "sorryAx" in line:
            bad.append(line)
        if "depends on axioms:" in line:
            axs = [x.strip() for x in line.split("[")[-1].rstrip("]").split(", ")]
            bad += [line for a in axs if a not in ALLOWED]
# per-theorem mutation check: every mutated theorem must contain at least one error line
mut_text = open(os.path.join(HERE, "DSR1_MUTATE.lean")).read()
line_of = lambda pos: mut_text.count("\n", 0, pos) + 1
ranges = {}
for m in pat.finditer(mut_text):
    name = m.group(1)
    if name in MUTATE:
        ranges[name] = (line_of(m.start()), line_of(m.end()))
err_lines = []
for line in t2.splitlines():
    mm = re.search(r"DSR1_MUTATE\.lean:(\d+):\d+: error", line)
    if mm:
        err_lines.append(int(mm.group(1)))
missing = [n for n, (a, b) in ranges.items() if not any(a <= L <= b for L in err_lines)]
print(f"DSR1.lean exit {rc1} (must be 0); DSR1_MUTATE.lean exit {rc2} with {errs} errors "
      f"(must be >= {len(MUTATE)}); mutated with no error line: {missing}")
print(f"axioms: {seen} lines, bad: {len(bad)}")
for b in bad:
    print("  BAD " + b)
ok = (rc1 == 0 and rc2 != 0 and errs >= len(MUTATE) and seen >= len(names)
      and not bad and not missing)
print("BUILD: READY" if ok else "BUILD: NOT-READY")
sys.exit(0 if ok else 1)
