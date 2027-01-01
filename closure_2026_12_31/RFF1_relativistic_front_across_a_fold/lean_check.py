"""RFF1: compile RFF1.lean with the Lean toolchain and Mathlib build of fable_independent_2026/lean_2026 (as RCL1
does), list the axioms of every theorem, and compile the twin RFF1_TWIN.lean, in which each theorem has one sign or
inequality turned; every twin theorem must fail.

    python3 -B lean_check.py
"""
import os, pathlib, re, subprocess, sys

HERE = pathlib.Path(__file__).resolve().parent
KIT = HERE.parents[1] / "fable_independent_2026" / "lean_2026"
STANDARD = {"propext", "Classical.choice", "Quot.sound"}


def run(path):
    libs = sorted((KIT / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    lean = subprocess.check_output(["elan", "which", "lean"], cwd=KIT, text=True).strip()
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    r = subprocess.run([lean, str(path)], env=env, capture_output=True, text=True, cwd=path.parent)
    return r.returncode, (r.stdout + r.stderr).strip()


code, out = run(HERE / "RFF1.lean")
flat = re.sub(r"\s+", " ", out)
named = re.findall(r"'([^']+)' depends on axioms: \[([^\]]*)\]", flat)
free = re.findall(r"'([^']+)' does not depend on any axioms", flat)
axioms = sorted({a.strip() for _, l in named for a in l.split(",") if a.strip()})
bad = [l for l in out.splitlines() if "error" in l or "sorry" in l]
nthm = len(re.findall(r"^theorem ", (HERE / "RFF1.lean").read_text(), flags=re.M))
print("RFF1.lean: theorems", nthm, "| audited for axioms", len(named) + len(free), "| exit", code,
      "| lines with error or sorry", len(bad), "| axioms", axioms)
for l in bad[:20]:
    print("  ", l[:240])
ok_main = code == 0 and not bad and set(axioms) <= STANDARD and len(named) + len(free) == nthm
code2, out2 = run(HERE / "RFF1_TWIN.lean")
twin_names = re.findall(r"^theorem (\S+)", (HERE / "RFF1_TWIN.lean").read_text(), flags=re.M)
failed = set()
for l in out2.splitlines():
    m = re.match(r".*RFF1_TWIN\.lean:(\d+):\d+: error", l)
    if m:
        failed.add(int(m.group(1)))
lines = (HERE / "RFF1_TWIN.lean").read_text().splitlines()
starts = [i + 1 for i, l in enumerate(lines) if l.startswith("theorem ")] + [len(lines) + 1]
per = []
for k, nm in enumerate(twin_names):
    hit = any(starts[k] <= ln < starts[k + 1] for ln in failed)
    per.append((nm, hit))
print("RFF1_TWIN.lean: exit", code2, "| twins failing", sum(h for _, h in per), "of", len(per))
for nm, h in per:
    print("   ", nm, "fails" if h else "COMPILES (bad)")
ok_twin = code2 != 0 and all(h for _, h in per) and len(per) == nthm
print("PASS" if ok_main and ok_twin else "FAIL")
sys.exit(0 if ok_main and ok_twin else 1)
