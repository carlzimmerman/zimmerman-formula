#!/usr/bin/env python3
"""GTL2: compile GTL2.lean and GTL2_MUTATE.lean as KFP1 does (`lake env lean <relative path>` from
fable_independent_2026/lean_2026, nothing in that folder edited), write lean_run.txt (commands, sha256, full output),
and map every compiler error in the twin file to its twin declaration (gtl2_twins.out / gtl2_twins.json).
Run: python3 gtl2_lean_run.py
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import subprocess, hashlib, json, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
LEAN_DIR = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
REL = "closure_2026_12_04/GTL2_uncertified_passing_gates"
FILES = [("GTL2.lean", "certificate"), ("GTL2_MUTATE.lean", "twins")]
names = json.load(open(os.path.join(HERE, "gtl2_theorems.json")))


def run(rel):
    p = subprocess.run(["nice", "-n", "15", "lake", "env", "lean", f"../../{rel}"], cwd=LEAN_DIR, capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


ver = subprocess.run(["lake", "env", "lean", "--version"], cwd=LEAN_DIR, capture_output=True, text=True).stdout.strip()
tc = open(os.path.join(LEAN_DIR, "lean-toolchain")).read().strip()
log = ["GTL2 Lean run log. A theorem is certified under its stated hypotheses; it does not certify the inputs.",
       "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.",
       f"Toolchain: {ver}", f"lean-toolchain: {tc}; project folder fable_independent_2026/lean_2026 used unchanged "
       "(no edit, no lake update, no lake clean).", "",
       "Commands (run from fable_independent_2026/lean_2026), one at a time, under nice -n 15:"]
for f, _ in FILES:
    log.append(f"  lake env lean ../../{REL}/{f}")
log += ["", "sha256 of each .lean file:"]
for f, role in FILES:
    log.append(f"  {hashlib.sha256(open(os.path.join(HERE, f), 'rb').read()).hexdigest()}  {REL}/{f}  [{role}]")
results = {}
for f, role in FILES:
    code, out = run(f"{REL}/{f}")
    results[f] = (code, out)
    log += ["", f"=== {REL}/{f} [{role}] exit {code} ===", out.rstrip()]
open(os.path.join(HERE, "lean_run.txt"), "w").write("\n".join(log) + "\n")

# certificate checks: exit 0, every theorem's axioms printed and free of sorryAx
code, out = results["GTL2.lean"]
ax = dict(re.findall(r"'GTL2\.([A-Za-z0-9_]+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)", out))
cert_ok = code == 0 and "error" not in out and all(n in ax and "sorryAx" not in ax[n] for n in names["theorems"])

# twin mapping: declaration line ranges in the twin file
src = open(os.path.join(HERE, "GTL2_MUTATE.lean")).read().split("\n")
starts = [(i + 1, m.group(1)) for i, l in enumerate(src) for m in [re.match(r"theorem (TWIN_[A-Za-z0-9_]+)", l)] if m]
bounds = []
for k, (ln, nm) in enumerate(starts):
    end = starts[k + 1][0] - 1 if k + 1 < len(starts) else len(src)
    bounds.append((ln, end, nm))
code_m, out_m = results["GTL2_MUTATE.lean"]
errs = [int(m.group(1)) for m in re.finditer(r"GTL2_MUTATE\.lean:(\d+):\d+: error", out_m)]
hit, stray = {nm: 0 for _, _, nm in bounds}, []
for e in errs:
    owner = [nm for a, b, nm in bounds if a <= e <= b]
    if owner:
        hit[owner[0]] += 1
    else:
        stray.append(e)
lines = ["GTL2 twins: each twin must fail inside its own declaration.",
         f"certificate file: exit {code}, every theorem free of sorryAx: {cert_ok}"]
for nm in names["twins"]:
    lines.append(f"  {nm:34s} errors {hit.get(nm, 0)}  -> {'FAILS (bites)' if hit.get(nm, 0) else 'COMPILES (NOT BITING)'}")
biting = sum(1 for nm in names["twins"] if hit.get(nm, 0))
lines.append(f"stray errors outside any twin: {stray}")
lines.append(f"{biting} of {len(names['twins'])} twins fail; twin file exit {code_m}")
open(os.path.join(HERE, "gtl2_twins.out"), "w").write("\n".join(lines) + "\n")
json.dump(dict(certificate_exit=code, certificate_ok=cert_ok, axioms=ax, twin_errors=hit, stray=stray,
               biting=biting, total=len(names["twins"])), open(os.path.join(HERE, "gtl2_twins.json"), "w"), indent=1)
print("\n".join(lines))
