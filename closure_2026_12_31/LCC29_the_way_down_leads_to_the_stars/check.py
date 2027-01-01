"""Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

LCC29: compile the Lean files of this folder from source, one after the other, with the Lean toolchain and the
Mathlib build of fable_independent_2026/lean_2026, and check what every theorem rests on.

    nice -n 10 python3 -B closure_2026_12_31/LCC29_the_way_down_leads_to_the_stars/check.py > check.out

Passes only if Lean accepts all files without an error or a warning, no file uses a shortcut (sorry, native_decide,
a new axiom), every theorem AND every other constant of these files rests on nothing but Lean's three standard
axioms, the frozen page is the one that was stamped, and the self-test bites: a copy with a hole, one with an axiom
of its own and one with a false number must each be refused. One Lean process at a time. The compiled files go to a
temporary folder and are removed; nothing is written to this folder.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import hashlib, os, pathlib, re, subprocess, sys, tempfile

HERE = pathlib.Path(__file__).resolve().parent
KIT = HERE.parents[1] / "fable_independent_2026" / "lean_2026"
LINE = ("Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; "
        "footings never pooled.")
STANDARD = {"propext", "Classical.choice", "Quot.sound"}
FILES = ["LCC29_Ways", "LCC29_Bodies", "LCC29_ToTheStars", "LCC29_NoTestNearby", "LCC29_TheMark", "LCC29_MarkMore",
         "LCC29_FalseVariants", "LCC29_Main"]
SHORTCUTS = (r"\b(sorry|admit|native_decide|implemented_by|unsafe|opaque|maxHeartbeats|debug\.skipKernelTC)\b"
             r"|^\s*(?:private\s+|protected\s+)?axiom\b")


def lean(path, folder, out=None):
    """Compile one file against Mathlib and the compiled files in `folder`; give exit code and text."""
    libs = sorted((KIT / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    exe = subprocess.check_output(["elan", "which", "lean"], cwd=KIT, text=True).strip()
    env = dict(os.environ, LEAN_PATH=os.pathsep.join([str(folder)] + [str(p) for p in libs]))
    cmd = ["nice", "-n", "10", exe] + (["-o", str(out)] if out else []) + [pathlib.Path(path).name]
    r = subprocess.run(cmd, env=env, capture_output=True, text=True, cwd=pathlib.Path(path).parent)
    return r.returncode, (r.stdout + r.stderr).strip()


def code(text):
    """The file without its comments."""
    return re.sub(r"--[^\n]*", "", re.sub(r"/-.*?-/", "", text, flags=re.S))


def theorems(text):
    return re.findall(r"^(?:private |protected )?theorem ([A-Za-z0-9_'.]+)", code(text), flags=re.M)


def full_names(name):
    """Names with the namespaces they stand in (only `namespace Piece` inside `namespace LCC29` is used)."""
    out, space = [], []
    for l in code((HERE / (name + ".lean")).read_text()).splitlines():
        if m := re.match(r"namespace (\S+)", l):
            space.append(m.group(1))
        elif (m := re.match(r"end (\S+)", l)) and space and space[-1] == m.group(1):
            space.pop()
        elif m := re.match(r"(?:@\[simp\] )?theorem ([A-Za-z0-9_'.]+)", l):
            out.append(".".join(space + [m.group(1)]))
    return out


def judge(path, folder, out):
    """What the program thinks of one file: (good, errors, warnings, shortcuts, text)."""
    rc, text = lean(path, folder, out)
    errors, warnings = len(re.findall(r": error", text)), len(re.findall(r": warning", text))
    short = re.findall(SHORTCUTS, code(pathlib.Path(path).read_text()), flags=re.M)
    return rc == 0 and not text and not short, errors, warnings, len(short), text


def compile_all(folder, say=True):
    ok = True
    for f in FILES:
        good, errors, warnings, short, text = judge(HERE / (f + ".lean"), folder, pathlib.Path(folder) / (f + ".olean"))
        ok = ok and good
        if say:
            print("%-22s theorems %2d | errors %d, warnings %d, shortcuts %d | %s" % (
                f, len(full_names(f)), errors, warnings, short, "ok" if good else "NOT OK"), flush=True)
            if not good:
                print(text[:2000])
        if errors:
            return False
    return ok


AUDIT = """import %s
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


def constants(folder, modules, last, names=()):
    """Axioms of each name, and how many constants of the modules there are and rest on anything else."""
    p = pathlib.Path(folder) / "Audit.lean"
    p.write_text(AUDIT % (last, "\n".join("#print axioms %s" % t for t in names), ", ".join("`" + f for f in modules)))
    rc, out = lean(p, folder)
    flat = re.sub(r"\s+", " ", out)
    seen = {k: {a.strip() for a in v.split(",")} for k, v in
            re.findall(r"'(LCC29\.\S+)' depends on axioms: \[([^\]]*)\]", flat)}
    seen.update({k: set() for k in re.findall(r"'(LCC29\.\S+)' does not depend on any axioms", flat)})
    m = re.search(r"ALL CONSTANTS (\d+) BAD (\d+)", flat)
    return rc, seen, (int(m.group(1)), int(m.group(2))) if m else (0, -1), out


def audit(folder):
    names = [t for f in FILES for t in full_names(f)]
    rc, seen, (n, nbad), out = constants(folder, FILES, "LCC29_Main", names)
    used = sorted(set().union(*seen.values())) if seen else []
    print("theorems written: %d | audited one by one: %d | axioms used: %s" % (len(names), len(seen), ", ".join(used)))
    print("all constants of these files, hidden ones too: %d | resting on any other axiom: %d" % (n, nbad))
    for t in full_names("LCC29_Main"):
        print("  %-34s %s" % (t, ", ".join(sorted(seen.get(t, {"MISSING"})))))
    ok = rc == 0 and len(set(names)) == len(names) == len(seen) and set(used) <= STANDARD and nbad == 0 and n > len(names)
    if not ok:
        print("missing:", sorted(set(names) - set(seen))[:10])
        print("\n".join(l for l in out.splitlines() if "axioms" not in l)[:3000])
    return ok


def self_test(folder):
    """Three copies of one file that must be refused, each by the guard that is meant for it."""
    text = (HERE / "LCC29_ToTheStars.lean").read_text()
    end = "\nend\nend LCC29\n"
    assert text.count(end) == 1
    hole = text.replace(end, "\ntheorem a_hole (p : Piece) : 0 < p.mass := by\n  sorry\n" + end)
    own = text.replace(end, "\naxiom handy (p : Piece) : 0 < p.mass\n\ntheorem from_handy (p : Piece) : 0 < p.mass := handy p\n" + end)
    number = text.replace("(eightieth : massOf (stars ++ near) ≤ 80 * q.mass)", "(eightieth : massOf (stars ++ near) ≤ 82 * q.mass)")
    assert number != text
    ok = True
    for i, (what, t) in enumerate((("a hole", hole), ("an axiom of its own", own), ("a false number", number)), 1):
        name = "SelfTest%d" % i
        p = pathlib.Path(folder) / (name + ".lean")
        p.write_text(t)
        good, errors, warnings, short, _ = judge(p, folder, pathlib.Path(folder) / (name + ".olean"))
        bad = constants(folder, [name], name)[2][1] if not errors else None
        said = ["Lean: %d errors" % errors] if errors else []
        said += ["Lean: %d warnings" % warnings] if warnings else []
        said += ["shortcut in the text"] if short else []
        said += ["%d constants rest on another axiom" % bad] if bad else []
        # the hole and the axiom must be seen by the audit itself, the number by Lean
        bites = not good and ((errors > 0) if i == 3 else (bad is not None and bad > 0 and short > 0))
        ok = ok and bites
        print("self-test, %-20s %s | %s" % (what + ":", "REFUSED" if bites else "NOT REFUSED", "; ".join(said)), flush=True)
    return ok


def pages():
    """First and last line of every page, the stamp of the frozen page, and no home path, no address."""
    ok = True
    for p in sorted(HERE.glob("*.md")):
        lines = p.read_text().strip().splitlines()
        if lines[0] != LINE or lines[-1] != LINE:
            ok = False
            print("first or last line missing:", p.name)
    for p in sorted(HERE.glob("*")):
        if p.is_file() and re.search(r"/Users" + r"/|/private" + r"/|[A-Za-z0-9._]+@[a-z]+\.[a-z]+", p.read_text(errors="replace")):
            ok = False
            print("home path or address in:", p.name)
    want = re.search(r"([0-9a-f]{64})\s+FROZEN_CRITERIA\.md", (HERE / "FREEZE_STAMP.txt").read_text()).group(1)
    same = want == hashlib.sha256((HERE / "FROZEN_CRITERIA.md").read_bytes()).hexdigest()
    print("frozen page as stamped: %s | first and last lines, no paths, no addresses: %s" % (
        "yes" if same else "NO", "yes" if ok else "NO"))
    return ok and same


if __name__ == "__main__":
    print(LINE)
    good = pages()
    with tempfile.TemporaryDirectory(prefix="lcc29-") as folder:
        good = compile_all(folder) and good
        good = (audit(folder) if good else False) and good
        good = (self_test(folder) if good else False) and good
    print("PASS" if good else "FAIL")
    print(LINE)
    sys.exit(0 if good else 1)
