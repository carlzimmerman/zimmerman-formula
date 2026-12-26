#!/usr/bin/env python3
"""Compiles LCC1's base files and LES1 from source into a new empty folder and judges LES1. Usage: python3 -I build.py [folder with the Lean packages] [files at a time, 3]
Needs elan and a built Mathlib at the pin of fable_independent_2026/lean_2026 (Lean v4.34.0-rc2). Reads that folder, writes nothing into it.
Each file starts as soon as the files it imports are done; nothing that was compiled before is used.
Then the frozen text is changed in one place at a time, in a copy, and the proofs are offered to the changed text: the named one must be refused."""
import functools, os, re, subprocess, sys, tempfile, threading
from pathlib import Path; print = functools.partial(print, flush=True)
here = Path(__file__).resolve().parent; old = here.parent.parent / "closure_2026_12_24" / "LCC1_calm_charge_in_lean"
kit = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else (here / "../../fable_independent_2026/lean_2026").resolve()
jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 3
lean = subprocess.run(["elan", "which", "lean"], cwd=kit, capture_output=True, text=True, check=True).stdout.strip()
libs = sorted(str(p) for p in kit.glob(".lake/packages/*/.lake/build/lib/lean")); top = Path(tempfile.mkdtemp())
AX = "depends on axioms: [propext, Classical.choice, Quot.sound]"
def needs(text): return [i for i in re.findall(r"^import (\S+)", text, re.M) if i.startswith(("LCC", "LES"))]
def compile_all(batches):
    """batches: list of (folder for the output, folders searched after it, {name: source file}); returns {(batch, name): (exit code, text)}"""
    done, running, lock = {}, set(), threading.Condition(); every = [(b, n) for b, (_, _, src) in enumerate(batches) for n in src]
    need = {(b, n): [(b, i) for i in needs(batches[b][2][n].read_text()) if i in batches[b][2]] for b, n in every}
    def work():
        while True:
            with lock:
                while True:
                    todo = [w for w in every if w not in done and w not in running]
                    if not todo: return
                    dead = [w for w in todo if any(i in done and done[i][0] != 0 for i in need[w])]
                    for w in dead: done[w] = (-1, "not tried: an import failed")
                    if dead: lock.notify_all(); continue
                    ready = [w for w in todo if all(i in done for i in need[w])]
                    if ready: w = ready[0]; running.add(w); break
                    lock.wait()
            out, more, src = batches[w[0]]
            r = subprocess.run([lean, "-R", str(src[w[1]].parent), "-o", str(out / (w[1] + ".olean")), str(src[w[1]])], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env={**os.environ, "LEAN_PATH": ":".join([str(out)] + [str(m) for m in more] + libs), "LEAN_NUM_THREADS": "2"})
            with lock: done[w] = (r.returncode, r.stdout); running.discard(w); lock.notify_all()
    crew = [threading.Thread(target=work) for _ in range(jobs)]; [t.start() for t in crew]; [t.join() for t in crew]; return done
# 1. everything from source
src = {n: old / (n + ".lean") for n in ("LCC1_Statement", "LCC1_Push", "LCC1_Tools", "LCC1_Action", "LCC1_Round", "LCC1_Body")}; src.update({f.stem: f for f in sorted(here.glob("LES1_*.lean"))})
whole = top / "whole"; whole.mkdir(); got = {n: v for (_, n), v in compile_all([(whole, [], src)]).items()}; ok, count = True, 0
for f in src:
    if f.endswith("_MUTATE"): continue
    s = sum("sorry" in l for l in got[f][1].splitlines()); count += 1; print(f"{f}: exit {got[f][0]}, lines with sorry {s}"); ok &= got[f][0] == 0 and s == 0
ax = [l for l in re.sub(r",\n\s*", ", ", got["LES1_Main"][1]).splitlines() if "axioms" in l]; good = sum(l.endswith(AX) for l in ax)
print(f"theorems printed {len(ax)}, on the three standard axioms alone {good}"); ok &= len(ax) == good == 14
code, m = got["LES1_MUTATE"]; bad, hole = m.count("error: Type mismatch"), m.count("sorryAx"); print(f"wrong proofs refused {bad} of 6, hole seen {hole} of 1"); ok &= bad == 6 and hole == 1 and code != 0
# 2. one place of the frozen text changed at a time; the file that must be refused
text = (here / "LES1_Statement.lean").read_text()
changes = [
    ("the margin without D0", "1 / (1 - c.D0 + c.eps)", "1 / (1 + c.eps)", "LES1_Place"),
    ("the margin twice as good in eps", "1 / (1 - c.D0 + c.eps)", "1 / (1 - c.D0 + c.eps / 2)", "LES1_Place"),
    ("gravity with the other sign", "= -(4 * Real.pi * c.G) * ∫ x, ⟪Q x, gradient f x⟫", "= (4 * Real.pi * c.G) * ∫ x, ⟪Q x, gradient f x⟫", "LES1_Gravity"),
    ("gravity's answer half as strong at most", "∫ x, ‖V x‖ ^ 2 ≤ (4 * Real.pi * c.G) ^ 2", "∫ x, ‖V x‖ ^ 2 ≤ (2 * Real.pi * c.G) ^ 2", "LES1_Gravity"),
    ("the moved charge's own gravity counted twice", "(∫ x, ⟪Q x, V x⟫) / 2", "(∫ x, ⟪Q x, V x⟫)", "LES1_Smooth"),
    ("the same, and L6 changed to agree with it", ("(∫ x, ⟪Q x, V x⟫) / 2", "(∫ x, brought Q x * chi x) / 2"), ("(∫ x, ⟪Q x, V x⟫)", "(∫ x, brought Q x * chi x)"), "LES1_Body"),
    ("a move anywhere, below the edge too", "  edge : ∀ᵐ x, Q x ≠ 0 → c.edge ≤ ‖c.w (P x)‖", "  edge : ∀ᵐ x, Q x ≠ 0 → 0 ≤ ‖c.w (P x)‖", "LES1_Body"),
    ("the charge brought with the other sign", "ℝ := -∑ i : Fin 3", "ℝ := ∑ i : Fin 3", "LES1_Smooth"),
]
def closure(n, g):
    for i in needs((here / (n + ".lean")).read_text()):
        if i.startswith("LES1_"): closure(i, g)
    g.setdefault(n, here / (n + ".lean")); return g
batches = []
for k, (_, a, b, target) in enumerate(changes):
    new = text
    for x, y in zip(*((a, b) if isinstance(a, tuple) else ((a,), (b,)))): assert new.count(x) == 1, (x, new.count(x)); new = new.replace(x, y)
    d = top / f"changed{k}"; d.mkdir(); (d / "LES1_Statement.lean").write_text(new); files = closure(target, {}); files["LES1_Statement"] = d / "LES1_Statement.lean"; batches.append((d, [whole], files))
res = compile_all(batches)
for k, (what, _, _, target) in enumerate(changes):
    fine = all(res[(k, n)][0] == 0 for n in batches[k][2] if n != target); refused = res[(k, target)][0] == 1; print(f"changed text {k + 1} ({what}): {target} {'refused' if refused else 'NOT refused'}, the files before it {'compile' if fine else 'FAIL'}"); ok &= refused and fine
print("\n".join(ax)); print(f"ACCEPTED: {count} files" if ok else "REJECTED"); sys.exit(0 if ok else 1)
