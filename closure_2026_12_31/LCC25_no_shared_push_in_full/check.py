"""LCC25: compile the Lean files of this folder from source, one at a time, with the Lean toolchain and the
Mathlib build of fable_independent_2026/lean_2026, and check what their theorems rest on.

    python3 -B closure_2026_12_31/LCC25_no_shared_push_in_full/check.py            the proofs (check.out)
    python3 -B closure_2026_12_31/LCC25_no_shared_push_in_full/check.py sabotage   what is wrong on purpose (sabotage.out)

Passes only if Lean accepts every file, no line says error or sorry, no source holds a forbidden word, and
every theorem rests on nothing but Lean's three standard axioms. The compiled files go to build/ in this
folder and are removed at the end. Nothing is written anywhere else."""
import os, pathlib, re, shutil, subprocess, sys, time

HERE = pathlib.Path(__file__).resolve().parent
KIT = HERE.parents[1] / "fable_independent_2026" / "lean_2026"
BUILD = HERE / "build"
STANDARD = {"propext", "Classical.choice", "Quot.sound"}
SABOTAGE = ["LCC25_Counterexamples", "LCC25_SlowFallOff"]
FORBIDDEN = r"\b(sorry|admit|axiom|native_decide|unsafe|implemented_by|extern|opaque|debug\.\w+|maxHeartbeats|maxRecDepth)\b"
MAIN = ["stress_divergence", "remainder_bound", "net_push", "no_shared_push", "no_shared_push_continuous_curve",
        "no_shared_push_any_curve", "no_shared_push_partly_calm", "no_shared_push_not_empty", "setting_for_every_energy", "push_fields_not_empty",
        "record_fields_not_empty", "net_push_many", "host_push_gone_iff", "no_push_by_labels_alone", "net_push_in_a_cube", "net_push_exact"]
ASKS = ["Setting", "PushFields", "Curve", "CurveFields"]   # what the theorems ask of the fields, printed in full
WRONG = ["wrong_sign_is_false", "with_a_curl_it_is_false", "slow_fall_off_keeps_a_push"]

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


def needs(name):
    return [i for i in re.findall(r"^import (\S+)", (HERE / f"{name}.lean").read_text(), re.M) if i.startswith("LCC25")]


def order(names):
    """these files and all they rest on, each after what it imports"""
    out = []
    def put(n):
        for i in needs(n):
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
    named = dict(re.findall(r"'([^' ]+)' depends on axioms: \[([^\]]*)\]", flat))
    named.update({n: "" for n in re.findall(r"'([^' ]+)' does not depend on any axioms", flat)})
    return {n: {a.strip() for a in l.split(",") if a.strip()} for n, l in named.items()}


EVERYTHING = """
open Lean Elab Command in
run_cmd do
  let env ← getEnv
  let mut all : Nat := 0
  let mut bad : List Name := []
  for i in [0:env.header.moduleNames.size] do
    if (env.header.moduleNames[i]!.toString).startsWith "LCC25" then
      for n in env.header.moduleData[i]!.constNames do
        all := all + 1
        let ax ← liftCoreM (collectAxioms n)
        unless ax.all fun a => a == ``propext || a == ``Classical.choice || a == ``Quot.sound do bad := n :: bad
  logInfo m!"declarations of these files, the machine's own included: {all}; resting on anything else: {bad.length} {bad}"
"""


def audit(names, show):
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
    g = BUILD / "Show.lean"
    g.write_text("".join(f"import {n}\n" for n in names) + "open LCC25\n" + "".join(f'{t}\nrun_cmd Lean.logInfo "@@"\n' for t in show))
    code2, out2, _ = lean(g)
    print("\nthe main statements, as Lean reads them:\n")
    print("\n\n".join(t.split("\nconstructor:")[0].strip() for t in out2.split("@@")).strip())
    return not flaws(code, out) and not flaws(code2, out2) and not missing and set(used) <= STANDARD and bool(every) and "anything else: 0 " in every[0]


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


def self_test(names):
    """the check must refuse a hole, an axiom of one's own, and a false number"""
    head = "".join(f"import {n}\n" for n in names) + "open LCC25 MeasureTheory\n"
    setting = "{Ψ : V → ℝ} {U : Set V} {P : V → V} {ρ : V → ℝ} {P0 : V} {K : ℝ} (h : Setting Ψ U P ρ P0 K) (i : Fin 3)"
    tests = {
        "a hole": head + "theorem t : (1 : ℕ) = 2 := by sorry\n#print axioms t\n",
        "an axiom of one's own": head + "axiom mine : (1 : ℕ) = 2\ntheorem t : (1 : ℕ) = 2 := mine\n#print axioms t\n",
        "twice the push": head + f"theorem t {setting} : ∫ x, ρ x * push Ψ P x i = 2 * D i Ψ P0 * ∫ x, ρ x := net_push h i\n#print axioms t\n",
        "the right push": head + f"theorem t {setting} : ∫ x, ρ x * push Ψ P x i = D i Ψ P0 * ∫ x, ρ x := net_push h i\n#print axioms t\n"}
    ok = True
    print("\nself-test of this check:")
    for k, (what, text) in enumerate(tests.items()):
        f = BUILD / f"Test{k}.lean"
        f.write_text(text)
        code, out, _ = lean(f)
        ax = set().union(*axioms(out).values()) if axioms(out) else set()
        refused = bool(flaws(code, out)) or not ax <= STANDARD
        right = refused == (what != "the right push")
        ok = ok and right
        print(f"  {what:24s} {'refused' if refused else 'accepted'}  {'as it must be' if right else 'WRONG'}")
    return ok


if __name__ == "__main__":
    wrong = sys.argv[1:] == ["sabotage"]
    shutil.rmtree(BUILD, ignore_errors=True)
    BUILD.mkdir()
    try:
        mathlib = re.search(r'"rev": "([0-9a-f]{40})"[^{}]*"name": "mathlib"|"name": "mathlib"[^{}]*"rev": "([0-9a-f]{40})"', (KIT / "lake-manifest.json").read_text())
        print("Lean", re.search(r"version (\S+?),", subprocess.check_output([LEAN, "--version"], text=True))[1], "| Mathlib", next(filter(None, mathlib.groups())) if mathlib else "?")
        every = sorted(f.stem for f in HERE.glob("LCC25_*.lean"))
        names = order(SABOTAGE if wrong else [n for n in every if n not in SABOTAGE])
        ok = compile_all(names)
        if ok:
            show = [f"#check @{t}" for t in WRONG] if wrong else [f"#print {t}" for t in ASKS] + [f"#check @{t}" for t in MAIN]
            ok = audit([n for n in names if not wrong or n in SABOTAGE], show)
        if ok and not wrong:
            ok = self_test(["LCC25_NetPush"])
        print("\nPASS" if ok else "\nFAIL")
    finally:
        shutil.rmtree(BUILD, ignore_errors=True)
    sys.exit(0 if ok else 1)
