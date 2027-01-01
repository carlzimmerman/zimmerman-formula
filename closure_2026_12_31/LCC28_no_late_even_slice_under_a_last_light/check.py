"""LCC28: compile the Lean files of this folder from source, one at a time, with the Lean toolchain and the
Mathlib build of fable_independent_2026/lean_2026, and check what their theorems rest on. Looks first whether the
frozen page is still the one of the stamp.

    python3 -B closure_2026_12_31/LCC28_no_late_even_slice_under_a_last_light/check.py     (check.out)

Passes only if Lean accepts every file, no line says error or sorry, no source holds a forbidden word, and
every theorem rests on nothing but Lean's three standard axioms. The compiled files go to build/ in this
folder and are removed at the end. Nothing is written anywhere else."""
import hashlib, os, pathlib, re, shutil, subprocess, sys, time

HERE = pathlib.Path(__file__).resolve().parent
KIT = HERE.parents[1] / "fable_independent_2026" / "lean_2026"
BUILD = HERE / "build"
STANDARD = {"propext", "Classical.choice", "Quot.sound"}
FORBIDDEN = r"\b(sorry|admit|axiom|native_decide|unsafe|implemented_by|extern|opaque|set_option|debug\.\w+|maxHeartbeats|maxRecDepth)\b"
# what the theorems speak of, printed in full
ASKS = ["Zone", "Slice", "far", "ray", "slope2", "A0", "H1", "H2", "H3", "H4", "H5", "H6", "H7", "H8", "EvenSlice", "H4'", "H5'", "EvenEnough",
        "phi", "q", "leanN", "Unsteady", "LowBeyond", "frameBound", "Settles", "SlowFrom", "mean", "floor", "level", "G", "reach", "hangH", "hang",
        "hollowH", "hollow", "lor", "Seen"]
MAIN = {"T1": ["q_slope", "q_rate", "A_sq", "sum_of_q_all", "sum_of_q"],
        "T2": ["frame_sum", "frameBound_log", "frameBound_zero"],
        "T2, the shorter way": ["settles_last"],
        "T3": ["slope_sq", "mean_close", "means_level"],
        "T4": ["near_low", "always_low"],
        "T5": ["above_floor", "floor_holds"],
        "T6": ["no_late_even_slice"],
        "T6 with fewer hypotheses": ["no_late_slice"],
        "T7": ["hypotheses_can_be_met", "Tstar_ge"],
        "T8": ["last_light_is_needed", "mass_is_needed", "energy_must_be_fixed", "no_time_for_all_energies"],
        "each of the six is needed": ["each_is_needed", "hollow_bending"],
        "T9": ["lor_slope", "bending_size", "lean_and_slope_from_lorentz", "hang_seen"],
        "T10": ["explicit_time"]}

LEAN = subprocess.check_output(["elan", "which", "lean"], cwd=KIT, text=True).strip()
LIBS = sorted((KIT / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
ENV = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, [BUILD] + LIBS)), LEAN_NUM_THREADS="2")


def lean(path, keep=False):
    """compile one file; (exit code, output, seconds)"""
    cmd = ["nice", "-n", "10", LEAN, "-R", str(path.parent)]
    if keep:
        cmd += ["-o", str(BUILD / (path.stem + ".olean"))]
    t = time.time()
    r = subprocess.run(cmd + [path.name], env=ENV, capture_output=True, text=True, cwd=path.parent)
    return r.returncode, (r.stdout + r.stderr).strip(), time.time() - t


def clean(text):
    """the source without its comments"""
    return re.sub(r"--[^\n]*", "", re.sub(r"/-.*?-/", "", text, flags=re.S))


def order(names):
    """all files, each after what it imports"""
    out = []
    def put(n):
        for i in re.findall(r"^import (LCC28\S+)", (HERE / f"{n}.lean").read_text(), re.M):
            put(i)
        if n not in out:
            out.append(n)
    for n in names:
        put(n)
    return out


def theorems(name):
    """full names of the theorems written in a file"""
    space, out = [], []
    for l in clean((HERE / f"{name}.lean").read_text()).splitlines():
        if m := re.match(r"namespace (\S+)", l):
            space.append(m[1])
        elif m := re.match(r"end (\S+)", l):
            if space and space[-1] == m[1]:
                space.pop()
        elif m := re.match(r"\s*(?:private |protected )?(?:theorem|lemma) (\S+)", l):
            out.append(".".join(space + [m[1]]))
    return out


def flaws(code, out):
    return ([f"exit code {code}"] if code else []) + [l[:200] for l in out.splitlines() if "error" in l or "sorry" in l]


def axioms(out):
    flat = re.sub(r"\s+", " ", out)
    named = dict(re.findall(r"'([^ ]+)' depends on axioms: \[([^\]]*)\]", flat))
    named.update({n: "" for n in re.findall(r"'([^ ]+)' does not depend on any axioms", flat)})
    return {n: {a.strip() for a in l.split(",") if a.strip()} for n, l in named.items()}


EVERYTHING = """
open Lean Elab Command in
run_cmd do
  let env ← getEnv
  let mut all : Nat := 0
  let mut bad : List Name := []
  for i in [0:env.header.moduleNames.size] do
    if (env.header.moduleNames[i]!.toString).startsWith "LCC28" then
      for n in env.header.moduleData[i]!.constNames do
        all := all + 1
        let ax ← liftCoreM (collectAxioms n)
        unless ax.all fun a => a == ``propext || a == ``Classical.choice || a == ``Quot.sound do bad := n :: bad
  logInfo m!"declarations of these files, the machine's own included: {all}; resting on anything else: {bad.length} {bad}"
"""


def audit(names):
    """ask Lean itself which axioms each theorem rests on, and print the main statements as Lean reads them"""
    want = [t for n in names for t in theorems(n)]
    f = BUILD / "Audit.lean"
    f.write_text("".join(f"import {n}\n" for n in names) + EVERYTHING + "".join(f"#print axioms {t}\n" for t in want))
    code, out, _ = lean(f)
    got = axioms(out)
    every = re.findall(r"declarations of these files[^\n]*", out)
    print(every[0] if every else "the count of all declarations is missing")
    missing = [t for t in want if t not in got]
    for l in flaws(code, out)[:8] + [f"no answer for {t}" for t in missing[:8]]:
        print("    ", l)
    used = sorted(set().union(*got.values()))
    print(f"theorems asked: {len(want)} | answered: {len(want) - len(missing)} | axioms used: {used}")
    main = [t for l in MAIN.values() for t in l]
    lost = [t for t in main if f"LCC28.{t}" not in want]
    ok2 = not lost
    for t in lost:
        print("     not among the theorems:", t)
    show = [(None, f"#print {t}") for t in ASKS] + [(k, f"#check @{t}") for k, l in MAIN.items() for t in l]
    g = BUILD / "Show.lean"
    g.write_text("".join(f"import {n}\n" for n in names) + "open LCC28\n" + "".join(f'{t}\nrun_cmd Lean.logInfo "@@"\n' for _, t in show))
    code2, out2, _ = lean(g)
    print("\nwhat the theorems speak of, and the main statements, as Lean reads them:\n")
    for (k, _), t in zip(show, out2.split("@@")):
        print((f"[{k}] " if k else "") + t.split("\nconstructor:")[0].strip() + "\n")
    return ok2 and not flaws(code, out) and not flaws(code2, out2) and not missing and set(used) <= STANDARD and bool(every) and "anything else: 0 " in every[0]


def compile_all(names):
    ok, total = True, 0
    print(f"{'file':28s} theorems  warnings  seconds")
    for n in names:
        src = clean((HERE / f"{n}.lean").read_text())
        bad = sorted(set(re.findall(FORBIDDEN, src)))
        code, out, sec = lean(HERE / f"{n}.lean", keep=True)
        fl = flaws(code, out) + [f"forbidden word: {b}" for b in bad]
        total += sec
        print(f"{n:28s} {len(theorems(n)):8d} {sum(': warning' in l for l in out.splitlines()):9d} {sec:8.0f}  {'ok' if not fl else 'FAILS'}", flush=True)
        for l in fl[:8]:
            print("    ", l)
        ok = ok and not fl
    print(f"{'in all':28s} {sum(len(theorems(n)) for n in names):8d} {'':9s} {total:8.0f}")
    return ok


def self_test():
    """the check must refuse a hole, an axiom of one's own, the theorem without the last light, and a false number.
    The third differs from the last by one hypothesis only. The fourth is false: with om = 0 a level slice at T = 2 R1
    lies above the last light just outside R1."""
    head = "import LCC28_Level\nopen LCC28\n"
    says = "∃ Tstar : ℝ, ∀ T, Tstar ≤ T → ∀ S : Slice, ¬ EvenSlice Z T S"
    def spelled(light):
        return ("theorem t (Z : Zone) : ∃ Tstar : ℝ, ∀ T, Tstar ≤ T → ∀ S : Slice, H1 Z T S → H2 Z S → H3 Z S → H4 Z S → H5 Z S → "
                + ("H6 Z S → " if light else "") + "H7 Z S → H8 Z S → False := by\n  obtain ⟨T0, h⟩ := no_late_even_slice Z\n"
                + "  refine ⟨T0, fun T hT S => ?_⟩\n  intros\n  exact h T hT S ⟨" + ", ".join(["by assumption"] * 8) + "⟩\n")
    tests = {
        "a hole": f"theorem t (Z : Zone) : {says} := by sorry\n",
        "an axiom of one's own": f"axiom mine (Z : Zone) : {says}\ntheorem t (Z : Zone) : {says} := mine Z\n",
        "without the last light": spelled(False),
        "a false number": "theorem t (Z : Zone) {T : ℝ} (h0 : 0 ≤ T) (h : T ≤ 2 * Z.R1) : EvenSlice Z T (level T) := hypotheses_can_be_met Z h0 h\n",
        "the right theorem": spelled(True)}
    ok = True
    print("self-test of this check:")
    for k, (what, text) in enumerate(tests.items()):
        f = BUILD / f"Test{k}.lean"
        f.write_text(head + text + "#print axioms t\n")
        code, out, _ = lean(f)
        ax = set().union(*axioms(out).values()) if axioms(out) else set()
        refused = bool(flaws(code, out)) or not ax <= STANDARD
        right = refused == (what != "the right theorem")
        ok = ok and right
        why = next((l.split("error: ", 1)[1] for l in out.splitlines() if "error: " in l), "rests on " + ", ".join(sorted(ax)))
        print(f"  {what:24s} {'refused' if refused else 'accepted'}  {'as it must be' if right else 'WRONG'}  ({why[:90]})")
    return ok


def frozen():
    """is the frozen page still the one of the stamp?"""
    now = hashlib.sha256((HERE / "FROZEN_CRITERIA.md").read_bytes()).hexdigest()
    same = f"{now}  FROZEN_CRITERIA.md" in (HERE / "FREEZE_STAMP.txt").read_text()
    print("frozen page:", "as stamped" if same else "NOT THE ONE OF THE STAMP")
    return same


if __name__ == "__main__":
    shutil.rmtree(BUILD, ignore_errors=True)
    BUILD.mkdir()
    try:
        mathlib = re.search(r'"rev": "([0-9a-f]{40})"[^{}]*"name": "mathlib"|"name": "mathlib"[^{}]*"rev": "([0-9a-f]{40})"', (KIT / "lake-manifest.json").read_text())
        print("Lean", re.search(r"version (\S+?),", subprocess.check_output([LEAN, "--version"], text=True))[1], "| Mathlib", next(filter(None, mathlib.groups())) if mathlib else "?")
        names = order(sorted(f.stem for f in HERE.glob("LCC28_*.lean")))
        ok = frozen()
        ok = compile_all(names) and ok
        ok = ok and audit(names)
        ok = ok and self_test()
        print("\nPASS" if ok else "\nFAIL")
    finally:
        shutil.rmtree(BUILD, ignore_errors=True)
    sys.exit(0 if ok else 1)
