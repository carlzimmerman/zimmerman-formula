#!/usr/bin/env python3
"""Compiles LCC12 and every file it rests on (LCC1 to LCC6, LCC8, LCC9, LCC11's statements) from source into a new empty folder and judges LCC12. Usage: python3 -I build.py [folder with the Lean packages] [files at a time, 3]
Needs elan and a built Mathlib at the pin of fable_independent_2026/lean_2026 (Lean v4.34.0-rc2). Reads that folder, writes nothing into it.
Each file starts as soon as the files it imports are done; nothing that was compiled before is used.
Then the frozen text is changed in one place at a time, in a copy, and the proofs are offered to the changed text: the named one must be refused."""
import os, re, subprocess, sys, tempfile, threading
from pathlib import Path
here = Path(__file__).resolve().parent
kit = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else (here / "../../fable_independent_2026/lean_2026").resolve()
jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 3
lean = subprocess.run(["elan", "which", "lean"], cwd=kit, capture_output=True, text=True, check=True).stdout.strip()
libs = sorted(str(p) for p in kit.glob(".lake/packages/*/.lake/build/lib/lean"))
top = Path(tempfile.mkdtemp())
AX = "depends on axioms: [propext, Classical.choice, Quot.sound]"
NAMED = 21   # E1 to E14, F1 to F5 false, and the two that collect them
WRONG, HOLES = 14, 1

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

# 1. everything LCC12 rests on, from source
root = here.parent.parent
every = {f.stem: f for d in sorted((root / "closure_2026_12_24").glob("LCC[1-6]_*")) + sorted((root / "closure_2026_12_25").glob("LCC[89]_*")) + sorted((root / "closure_2026_12_26").glob("LCC1[01]_*")) + [here] for f in sorted(d.glob("LCC*.lean"))}
src = {}
def take(n):
    if n in src: return
    for i in needs(every[n].read_text()): take(i)
    src[n] = every[n]
for n in sorted(every):
    if n.startswith("LCC12_"): take(n)
whole = top / "whole"; whole.mkdir()
got = {n: v for (_, n), v in compile_all([(whole, [], src)]).items()}
ok, count = True, 0
for f in src:
    if f.endswith("_MUTATE"): continue
    s = sum("sorry" in l for l in got[f][1].splitlines()); count += 1
    print(f"{f}: exit {got[f][0]}, lines with sorry {s}"); ok &= got[f][0] == 0 and s == 0
ax = [l for l in re.sub(r",\n\s*", ", ", got["LCC12_Main"][1]).splitlines() if "axioms" in l]
good = sum(l.endswith(AX) for l in ax)
print(f"LCC12: theorems printed {len(ax)}, on the three standard axioms alone {good}"); ok &= len(ax) == good == NAMED
code, m = got["LCC12_MUTATE"]; bad, hole = len(re.findall(r"error: (?:Type|Application type) mismatch", m)), m.count("sorryAx")
print(f"LCC12: wrong proofs refused {bad} of {WRONG}, hole seen {hole} of {HOLES}"); ok &= bad == WRONG and hole == HOLES and code != 0

# 2. one place of the frozen text changed at a time; the file that must be refused
text = {n: (here / (n + ".lean")).read_text() for n in ("LCC12_Statement",)}
changes = [
    ("E1: the helper's square counted 5 times, not 6", "- 6 * (vent l x / (LCC11.root (h x) * lapse (h x))) ^ 2", "- 5 * (vent l x / (LCC11.root (h x) * lapse (h x))) ^ 2", 1, "LCC12_Rest"),
    ("E2: no bound on the helper", "(∃ B : ℝ, ∀ x, ‖l x‖ ≤ B) →", "", 1, "LCC12_Helper"),
    ("E4: half the helper's square in the slow limit", "- 6 * vent l x ^ 2", "- 3 * vent l x ^ 2", 1, "LCC12_Slow"),
    ("E5: calm charge counted as a source of the law", "∫ x, rb x * f x", "∫ x, (rb x + rc x) * f x", 1, "LCC12_Slow"),
    ("E6: a pull too small for eps", "c.eps * (c.a0 + g) < g", "c.eps * c.a0 < g", 1, "LCC12_Slow"),
    ("E7: the helper itself zero", "e 0 ∈ T → div L e = 0)", "e 0 ∈ T → L e = 0)", 1, "LCC12_Expand"),
    ("E8: another age of the universe", "Real.sinh (3 / 2 *", "Real.sinh (5 / 2 *", 1, "LCC12_Expand"),
    ("E9: the helper's own equation, 2 for 3", "gain a R z - 3 * puff a l z", "gain a R z - 2 * puff a l z", 1, "LCC12_Ripples"),
    ("E9: the bending of shape twice as strong in the clock's equation", "/ (4 * a (e 0) ^ 2)", "/ (2 * a (e 0) ^ 2)", 1, "LCC12_Ripples"),
    ("E9: the size of space, 2 H for 3 H", "3 * hub a (e 0) * feed a R l e", "2 * hub a (e 0) * feed a R l e", 1, "LCC12_Ripples"),
    ("E10: no bound on how much the helper spreads", " ∧ |div l e| ≤ B", "", 1, "LCC12_Quiet"),
    ("E11: a third of matter's pull in the reading of the clock", "12 * Real.pi * w.c.G * (∑ j, M j) / a (e 0) ^ 3", "4 * Real.pi * w.c.G * (∑ j, M j) / a (e 0) ^ 3", 1, "LCC12_Clock"),
    ("E11: the flux not carried along rightly", "(3 * nu (e 0) * hub a (e 0) / ‖q‖ ^ 2)", "(2 * nu (e 0) * hub a (e 0) / ‖q‖ ^ 2)", 1, "LCC12_Clock"),
    ("E12: another ripple of theta zero", "3 * (deriv ga t - hub a t * al t)", "2 * (deriv ga t - hub a t * al t)", 1, "LCC12_Grow"),
    ("E13: light one way only", "s ^ 2 = 1", "s = 1", 1, "LCC12_Waves"),
    ("E14: rings at twice light's frequency", "Real.cos (‖q‖ * e 0)", "Real.cos (2 * ‖q‖ * e 0)", 1, "LCC12_Else"),
]
batches = []
def closure(n, got_):
    for i in needs((here / (n + ".lean")).read_text()):
        if i.startswith("LCC12_"): closure(i, got_)
    got_.setdefault(n, here / (n + ".lean")); return got_
for k, (_, a, b, n, target) in enumerate(changes):
    f = next(f for f in text if a in text[f]); assert text[f].count(a) == n, (a, text[f].count(a))
    d = top / f"changed{k}"; d.mkdir(); (d / (f + ".lean")).write_text(text[f].replace(a, b))
    files = {n: p for n, p in closure(target, {}).items() if f in closure(n, {})}; files[f] = d / (f + ".lean")
    batches.append((d, [whole], files))
res = compile_all(batches)
for k, ch in enumerate(changes):
    target = ch[-1]; before = [n for n in batches[k][2] if n != target]
    fine = all(res[(k, n)][0] == 0 for n in before); refused = res[(k, target)][0] == 1
    print(f"changed text {k + 1} ({ch[0]}): {target} {'refused' if refused else 'NOT refused'}, the files before it {'compile' if fine else 'FAIL'}"); ok &= refused and fine
print("\n".join(l for l in got["LCC12_Main"][1].splitlines() if "axioms" in l))
print(f"ACCEPTED: {count} files" if ok else "REJECTED"); sys.exit(0 if ok else 1)
