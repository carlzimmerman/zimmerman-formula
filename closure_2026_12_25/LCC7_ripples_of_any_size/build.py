#!/usr/bin/env python3
"""Compiles LCC1 to LCC3 and LCC7 from source into a new empty folder and judges LCC7. Usage: python3 -I build.py [folder with the Lean packages] [files at a time, 3]
Needs elan and a built Mathlib at the pin of fable_independent_2026/lean_2026 (Lean v4.34.0-rc2). Reads that folder, writes nothing into it.
Each file starts as soon as the files it imports are done; nothing that was compiled before is used.
Then the frozen text is changed in one place at a time, in a copy, and the proofs are offered to the changed text: the named one must be refused."""
import os, re, subprocess, sys, tempfile, threading
from pathlib import Path
here = Path(__file__).resolve().parent
old = here.parent.parent / "closure_2026_12_24"
kit = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else (here / "../../fable_independent_2026/lean_2026").resolve()
jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 3
lean = subprocess.run(["elan", "which", "lean"], cwd=kit, capture_output=True, text=True, check=True).stdout.strip()
libs = sorted(str(p) for p in kit.glob(".lake/packages/*/.lake/build/lib/lean"))
top = Path(tempfile.mkdtemp())
AX = "depends on axioms: [propext, Classical.choice, Quot.sound]"

def needs(text): return [i for i in re.findall(r"^import (\S+)", text, re.M) if i.startswith("LCC")]

def compile_all(batches):
    """batches: list of (folder for the output, folders searched after it, {name: source file}); returns {(batch, name): (exit code, text)}"""
    done, running, lock = {}, set(), threading.Condition()
    work_list = [(b, n) for b, (_, _, src) in enumerate(batches) for n in src]
    need = {(b, n): [(b, i) for i in needs(batches[b][2][n].read_text()) if i in batches[b][2]] for b, n in work_list}
    def work():
        while True:
            with lock:
                while True:
                    todo = [w for w in work_list if w not in done and w not in running]
                    if not todo: return
                    dead = [w for w in todo if any(i in done and done[i][0] != 0 for i in need[w])]
                    for w in dead: done[w] = (-1, "not tried: an import failed")
                    if dead: lock.notify_all(); continue
                    ready = [w for w in todo if all(i in done for i in need[w])]
                    if ready: w = ready[0]; running.add(w); break
                    lock.wait()
            out, more, src = batches[w[0]]
            r = subprocess.run([lean, "-R", str(src[w[1]].parent), "-o", str(out / (w[1] + ".olean")), str(src[w[1]])], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                               env={**os.environ, "LEAN_PATH": ":".join([str(out)] + [str(m) for m in more] + libs), "LEAN_NUM_THREADS": "2"})
            with lock: done[w] = (r.returncode, r.stdout); running.discard(w); lock.notify_all()
    crew = [threading.Thread(target=work) for _ in range(jobs)]
    [t.start() for t in crew]; [t.join() for t in crew]
    return done

# 1. everything from source
src = {f.stem: f for lane in ("LCC1", "LCC2", "LCC3") for d in old.glob(lane + "_*") for f in sorted(d.glob(lane + "_*.lean"))}
src.update({f.stem: f for f in sorted(here.glob("LCC7_*.lean"))})
missing = [(n, i) for n, f in src.items() for i in needs(f.read_text()) if i not in src]
assert not missing, missing
whole = top / "whole"; whole.mkdir()
got = {n: v for (_, n), v in compile_all([(whole, [], src)]).items()}
ok, count = True, 0
for f in src:
    if f.endswith("_MUTATE"): continue
    s = sum("sorry" in l for l in got[f][1].splitlines()); count += 1
    print(f"{f}: exit {got[f][0]}, lines with sorry {s}"); ok &= got[f][0] == 0 and s == 0
for lane, (a, b) in {"LCC2": (17, 6), "LCC3": (14, 6), "LCC7": (18, 6)}.items():
    ax = [l for l in re.sub(r",\n\s*", ", ", got[lane + "_Main"][1]).splitlines() if "axioms" in l]
    good = sum(l.endswith(AX) for l in ax)
    print(f"{lane}: theorems printed {len(ax)}, on the three standard axioms alone {good}"); ok &= len(ax) == good == a
    code, m = got[lane + "_MUTATE"]; bad, hole = m.count("error: Type mismatch"), m.count("sorryAx")
    print(f"{lane}: wrong proofs refused {bad} of {b}, hole seen {hole} of 1"); ok &= bad == b and hole == 1 and code != 0

# 2. one place of the frozen text changed at a time; the file that must be refused
text = (here / "LCC7_Statement.lean").read_text()
changes = [
    ("S2, S3: lam with the other sign in the clock's equation", "dt F.y t z + lam", "dt F.y t z - lam", 1, "dt F.y t z' + lam", "dt F.y t z' - lam", "LCC7_Rise"),
    ("S1, S2: twice lam in the action", "- lam / (16 * Real.pi * c.G) * dz (fun", "- lam / (8 * Real.pi * c.G) * dz (fun", 1, None, None, "LCC7_Equations"),
    ("S1: a ripple made shorter without making it slower", "T t z := d ^ 2 * F.T (t / d ^ 2) (z / d)", "T t z := d ^ 2 * F.T (t / d) (z / d)", 1, None, None, "LCC7_First"),
    ("S5: half the time", "ℝ := 32 * Real.pi", "ℝ := 16 * Real.pi", 1, None, None, "LCC7_Last"),
    ("S5: lam = 0 let in", "def S5 : Prop := ∀ (c : Par) (lam : ℝ) (b : Space) (J : Set ℝ) (F : Plane) (L Q S t0 t1 : ℝ), IsOpen J → 0 < lam", "def S5 : Prop := ∀ (c : Par) (lam : ℝ) (b : Space) (J : Set ℝ) (F : Plane) (L Q S t0 t1 : ℝ), IsOpen J → 0 ≤ lam", 1, None, None, "LCC7_Last"),
    ("S7: theta with the other sign in the cells", "((Q / p (x t (i + 1)) - 2 * (Q / p (x t i)) + Q / p (x t (i - 1))) / h ^ 2) t", "(-(Q / p (x t (i + 1)) - 2 * (Q / p (x t i)) + Q / p (x t (i - 1))) / h ^ 2) t", 1, None, None, "LCC7_Cells"),
]
batches = []
def closure(n, got_):
    for i in needs((here / (n + ".lean")).read_text()):
        if i.startswith("LCC7_"): closure(i, got_)
    got_.setdefault(n, here / (n + ".lean")); return got_
for k, (_, a, b, n, a2, b2, target) in enumerate(changes):
    assert text.count(a) == n, (a, text.count(a))
    new = text.replace(a, b)
    if a2: assert text.count(a2) == 1, a2; new = new.replace(a2, b2)
    d = top / f"changed{k}"; d.mkdir(); (d / "LCC7_Statement.lean").write_text(new)
    files = closure(target, {}); files["LCC7_Statement"] = d / "LCC7_Statement.lean"
    batches.append((d, [whole], files))
res = compile_all(batches)
for k, ch in enumerate(changes):
    target = ch[-1]; before = [n for n in batches[k][2] if n != target]
    fine = all(res[(k, n)][0] == 0 for n in before); refused = res[(k, target)][0] == 1
    print(f"changed text {k + 1} ({ch[0]}): {target} {'refused' if refused else 'NOT refused'}, the files before it {'compile' if fine else 'FAIL'}"); ok &= refused and fine
print("\n".join(l for l in got["LCC7_Main"][1].splitlines() if "axioms" in l))
print(f"ACCEPTED: {count} files" if ok else "REJECTED"); sys.exit(0 if ok else 1)
