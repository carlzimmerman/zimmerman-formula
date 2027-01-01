"""PRG1 (copied from ODF1): compile PRG1.lean with the Lean toolchain and the Mathlib build of
fable_independent_2026/lean_2026, and check which axioms its theorems rest on.

    python3 -B closure_2027_01_01/PRG1_sealed_predictions_for_coming_g16_data/lean_check.py [FILE.lean]

Passes only if Lean accepts the file, no line says error or sorry, and no theorem rests on
anything but Lean's three standard axioms. FILE.lean: another file, for the altered copies."""
import os, pathlib, re, subprocess, sys

HERE = pathlib.Path(__file__).resolve().parent
KIT = HERE.parents[1] / "fable_independent_2026" / "lean_2026"
STANDARD = {"propext", "Classical.choice", "Quot.sound"}


def run(path):
    libs = sorted((KIT / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    lean = subprocess.check_output(["elan", "which", "lean"], cwd=KIT, text=True).strip()
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    r = subprocess.run([lean, str(path)], env=env, capture_output=True, text=True, cwd=path.parent)
    out = (r.stdout + r.stderr).strip()
    flat = re.sub(r"\s+", " ", out)
    named = re.findall(r"'([^']+)' depends on axioms: \[([^\]]*)\]", flat)
    free = re.findall(r"'([^']+)' does not depend on any axioms", flat)
    axioms = sorted({a.strip() for _, l in named for a in l.split(",") if a.strip()})
    bad = [l for l in out.splitlines() if "error" in l or "sorry" in l]
    return r.returncode, out, bad, axioms, len(named) + len(free)


if __name__ == "__main__":
    path = pathlib.Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else HERE / "PRG1.lean"
    code, out, bad, axioms, n = run(path)
    lines = out.splitlines()
    for i, l in enumerate(lines):
        if "error" in l or "sorry" in l:
            print("\n".join(x[:240] for x in lines[i:i + 12]))
            print("--")
    print("warnings (old tactic names, unused fallbacks):", sum(": warning:" in l for l in lines))
    text = path.read_text()
    print("theorems in the file:", len(re.findall(r"^theorem ", text, flags=re.M)), "| audited for axioms:", n)
    print("exit code", code, "| lines with error or sorry:", len(bad), "| axioms used:", axioms)
    ok = code == 0 and not bad and set(axioms) <= STANDARD and n > 0
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)
