"""LCC26: compile the Lean files of this folder, one after the other, with the Lean toolchain and the
Mathlib build of fable_independent_2026/lean_2026, and check what every theorem rests on.

    nice -n 10 python3 -B closure_2026_12_31/LCC26_the_halo_formula_is_the_only_one/check.py          (about 7 minutes)
    nice -n 10 python3 -B closure_2026_12_31/LCC26_the_halo_formula_is_the_only_one/check.py --all    (with the sabotage and the numbers, about 25 minutes)

Passes only if Lean accepts all files without an error or a warning, no file uses a shortcut (sorry,
native_decide, a new axiom), every theorem AND every other constant of these files rests on nothing but
Lean's three standard axioms, and the frozen page is the one that was stamped. One Lean process at a time.
The compiled files go to a temporary folder and are removed; nothing is written to this folder."""
import hashlib, os, pathlib, re, subprocess, sys, tempfile

HERE = pathlib.Path(__file__).resolve().parent
KIT = HERE.parents[1] / "fable_independent_2026" / "lean_2026"
STANDARD = {"propext", "Classical.choice", "Quot.sound"}
FILES = ["LCC26_Motion", "LCC26_Halos", "LCC26_OneHalo", "LCC26_EnergyAlone", "LCC26_NoDemandToSpare",
         "LCC26_Density", "LCC26_Direction", "LCC26_AllFive", "LCC26_TheRule", "LCC26_Colours", "LCC26_ColoursMet", "LCC26_Touch",
         "LCC26_FalseVariants", "LCC26_Main"]
SHORTCUTS = r"\b(sorry|admit|native_decide|implemented_by|unsafe|opaque|maxHeartbeats|debug\.skipKernelTC)\b|^\s*axiom\b"


def lean(path, folder, out=None):
    """Compile one file against Mathlib and the compiled files in `folder`; give exit code and text."""
    libs = sorted((KIT / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    exe = subprocess.check_output(["elan", "which", "lean"], cwd=KIT, text=True).strip()
    env = dict(os.environ, LEAN_PATH=os.pathsep.join([str(folder)] + [str(p) for p in libs]))
    cmd = ["nice", "-n", "10", exe] + (["-o", str(out)] if out else []) + [str(path)]
    r = subprocess.run(cmd, env=env, capture_output=True, text=True, cwd=pathlib.Path(path).parent)
    return r.returncode, (r.stdout + r.stderr).replace(str(HERE) + "/", "").strip()


def code(text):
    """The file without its comments."""
    return re.sub(r"--[^\n]*", "", re.sub(r"/-.*?-/", "", text, flags=re.S))


def theorems(name):
    return re.findall(r"^theorem ([A-Za-z0-9_'.]+)", code((HERE / (name + ".lean")).read_text()), flags=re.M)


def compile_all(folder, say=True):
    ok = True
    for f in FILES:
        rc, out = lean(HERE / (f + ".lean"), folder, pathlib.Path(folder) / (f + ".olean"))
        errors, warnings = len(re.findall(r": error", out)), len(re.findall(r": warning", out))
        short = re.findall(SHORTCUTS, code((HERE / (f + ".lean")).read_text()), flags=re.M)
        good = rc == 0 and not out and not short
        ok = ok and good
        if say:
            print("%-24s theorems %2d | errors %d, warnings %d, shortcuts %d | %s" % (
                f, len(theorems(f)), errors, warnings, len(short), "ok" if good else "NOT OK"), flush=True)
            if not good:
                print(out[:2000])
        if rc != 0:
            return False
    return ok


AUDIT = """import LCC26_Main
import Lean
open Lean Elab Command
%s
run_cmd do
  let env ← getEnv
  let std : List Name := [``propext, ``Classical.choice, ``Quot.sound]
  let mut n : Nat := 0
  let mut bad : List Name := []
  for m in ([%s] : List Name) do
    if let some i := env.getModuleIdx? m then
      for c in env.header.moduleData[i.toNat]!.constNames do
        n := n + 1
        if let some (.axiomInfo _) := env.find? c then bad := c :: bad
        if (← liftCoreM (collectAxioms c)).any (fun a => !std.contains a) then bad := c :: bad
    else bad := m :: bad
  logInfo m!"ALL CONSTANTS {n} BAD {bad.length} {bad}"
"""


def audit(folder):
    names = [t for f in FILES for t in theorems(f)]
    p = pathlib.Path(folder) / "Audit.lean"
    p.write_text(AUDIT % ("\n".join("#print axioms LCC26.%s" % t for t in names), ", ".join("`" + f for f in FILES)))
    rc, out = lean(p, folder)
    flat = re.sub(r"\s+", " ", out)
    seen = {k: {a.strip() for a in v.split(",")} for k, v in
            re.findall(r"'(LCC26\.\S+)' depends on axioms: \[([^\]]*)\]", flat)}
    seen.update({k: set() for k in re.findall(r"'(LCC26\.\S+)' does not depend on any axioms", flat)})
    used = sorted(set().union(*seen.values())) if seen else []
    m = re.search(r"ALL CONSTANTS (\d+) BAD (\d+)", flat)
    n, nbad = (int(m.group(1)), int(m.group(2))) if m else (0, -1)
    print("theorems written: %d | audited one by one: %d | axioms used: %s" % (len(names), len(seen), ", ".join(used)))
    print("all constants of these files, hidden ones too: %d | resting on any other axiom: %d" % (n, nbad))
    for t in ["LCC26." + t for t in theorems("LCC26_Main")]:
        print("  %-28s %s" % (t, ", ".join(sorted(seen.get(t, {"MISSING"})))))
    ok = rc == 0 and len(seen) == len(names) and set(used) <= STANDARD and nbad == 0 and n > len(names)
    if not ok:
        print("\n".join(l for l in out.splitlines() if "axioms" not in l)[:3000])
    return ok


def frozen():
    want = re.search(r"([0-9a-f]{64})\s+FROZEN_CRITERIA\.md", (HERE / "FREEZE_STAMP.txt").read_text()).group(1)
    have = hashlib.sha256((HERE / "FROZEN_CRITERIA.md").read_bytes()).hexdigest()
    print("frozen page as stamped:", "yes" if want == have else "NO")
    return want == have


if __name__ == "__main__":
    good = frozen()
    with tempfile.TemporaryDirectory(prefix="lcc26-") as folder:
        good = compile_all(folder) and good
        good = (audit(folder) if good else False) and good
    print("PASS" if good else "FAIL", flush=True)
    if "--all" in sys.argv[1:]:
        for s in ("mutate.py", "attack.py"):
            r = subprocess.run([sys.executable, "-B", str(HERE / s)], text=True, capture_output=True)
            print("\n== %s, exit code %d\n%s" % (s, r.returncode, (r.stdout + r.stderr).strip()), flush=True)
            good = good and r.returncode == 0
        print("\nALL PASS" if good else "\nNOT ALL PASS")
    sys.exit(0 if good else 1)
