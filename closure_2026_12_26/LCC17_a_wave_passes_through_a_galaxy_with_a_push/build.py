#!/usr/bin/env python3
"""Compiles LCC1 to LCC5, LCC7 to LCC11, LCC14 and LCC16 (as far as LCC17 rests on them) and LCC17 from source into a new empty folder and judges LCC17. Usage: python3 -I build.py [folder with the Lean packages] [files at a time, 3]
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

# 1. everything LCC17 rests on, from source
every = {f.stem: f for d in sorted((here.parent.parent / "closure_2026_12_24").glob("LCC[1-5]_*")) + sorted((here.parent.parent / "closure_2026_12_25").glob("LCC[789]_*")) + sorted(here.parent.glob("LCC1[0146]_*")) + [here] for f in sorted(d.glob("LCC*.lean"))}
src = {}
def take(n):
    if n in src: return
    for i in needs(every[n].read_text()): take(i)
    src[n] = every[n]
for n in sorted(every):
    if n.startswith("LCC17_"): take(n)
whole = top / "whole"; whole.mkdir()
got = {n: v for (_, n), v in compile_all([(whole, [], src)]).items()}
ok, count = True, 0
for f in src:
    if f.endswith("_MUTATE"): continue
    s = sum("sorry" in l for l in got[f][1].splitlines()); count += 1
    print(f"{f}: exit {got[f][0]}, lines with sorry {s}"); ok &= got[f][0] == 0 and s == 0
ax = [l for l in re.sub(r",\n\s*", ", ", got["LCC17_Main"][1]).splitlines() if "axioms" in l]
good = sum(l.endswith(AX) for l in ax)
print(f"LCC17: theorems printed {len(ax)}, on the three standard axioms alone {good}"); ok &= len(ax) == good == 8
code, m = got["LCC17_MUTATE"]; bad, hole = len(re.findall(r"error: (?:Type|Application type) mismatch", m)), m.count("sorryAx")
print(f"LCC17: wrong proofs refused {bad} of 10, hole seen {hole} of 1"); ok &= bad == 10 and hole == 1 and code != 0

# 2. one place of the frozen text changed at a time; the file that must be refused
text = {n: (here / (n + ".lean")).read_text() for n in ("LCC17_Statement",)}
changes = [
    ("galaxy: a small number of the push rule that is not the one on record", ".eps = 3 / 1000 ∧", ".eps = 4 / 1000 ∧", 1, "LCC17_There"),
    ("galaxy: nothing beyond r = 3", "(∀ x, 4 < ‖x‖ →", "(∀ x, 3 < ‖x‖ →", 1, "LCC17_There"),
    ("galaxy: the push three times above its edge", "(w.par S.mu).edge < (w.par S.mu).slope (load S x) ∧ Carried", "3 * (w.par S.mu).edge < (w.par S.mu).slope (load S x) ∧ Carried", 1, "LCC17_There"),
    ("galaxy: a hundred times weaker", "K S Z h (1 / 100000) la", "K S Z h (1 / 10000000) la", 1, "LCC17_There"),
    ("wave: it is zero at all times", "‖place e‖ ≤ R → T ≤ |e 0| → |F e| ≤ q", "‖place e‖ ≤ R → |F e| ≤ q", 1, "LCC17_Leave"),
    ("wave: at some place in the shell the flux ripples and the shape does not", "∧ ‖place e‖ < 2 ∧ G.s e ≠ 0 ∧ G.p e ≠ 0", "∧ ‖place e‖ < 2 ∧ G.s e = 0 ∧ G.p e ≠ 0", 1, "LCC17_S1"),
    ("wave: it stands beyond the shell", "e 0 = 0 ∧ 1 < ‖place e‖ ∧ ‖place e‖ < 2 ∧ G.s e ≠ 0 ∧ G.p e ≠ 0", "e 0 = 0 ∧ 2 < ‖place e‖ ∧ ‖place e‖ < 3 ∧ G.s e ≠ 0 ∧ G.p e ≠ 0", 1, "LCC17_S1"),
    ("wave: the ripple of the clock's rate is 1 everywhere", "rest : ∀ e, G.a e = 0", "rest : ∀ e, G.a e = 1", 1, "LCC17_S1"),
    ("wave: swings of 1 to 3/2 alone", "∫ q in (1 : ℝ)..2, Real.cos", "∫ q in (1 : ℝ)..(3 / 2), Real.cos", 1, "LCC17_S1"),
    ("store: motion less place", "moving c K S G e + holding c K S G e", "moving c K S G e - holding c K S G e", 1, "LCC17_Store"),
    ("S2: a store below zero", "∃ E : ℝ, 0 < E ∧", "∃ E : ℝ, E < 0 ∧", 1, "LCC17_Store"),
    ("S2: what is within a distance goes to 1", "(cocompact ℝ) (𝓝 0)", "(cocompact ℝ) (𝓝 1)", 1, "LCC17_Store"),
    ("S2: matter's motion holds at least a millionth", "≤ E / 1000000", "≥ E / 1000000", 1, "LCC17_Store"),
    ("S2: all of matter's motion, not that against the slices", "* ‖gait G j e‖ ^ 2", "* ‖(rate G).x j e‖ ^ 2", 1, "LCC17_Store"),
    ("F1 turned to the clock, which does not ripple in this wave", "Kept w K S Z univ G → ∀ e, G.s e = 0", "Kept w K S Z univ G → ∀ e, G.a e = 0", 1, "LCC17_S1"),
    ("F2 turned to the push's potential, which does not ripple in this wave", "(load S (place e)) ≠ 0 → G.p e = 0", "(load S (place e)) ≠ 0 → G.u e = 0", 1, "LCC17_S1"),
    ("F3 with no strength asked for, which is then true", "c ≤ ‖G.s e‖", "0 ≤ ‖G.s e‖", 1, "LCC17_S1"),
]
batches = []
def closure(n, got_):
    if n in got_: return got_
    for i in needs((here / (n + ".lean")).read_text()):
        if i.startswith("LCC17_"): closure(i, got_)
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
    why = re.search(r"\.lean:(\d+):\d+: error: ([^\n]*)", res[(k, target)][1]); why = f" (line {why[1]}: {why[2][:90]})" if why else ""
    print(f"changed text {k + 1} ({ch[0]}): {target} {'refused' if refused else 'NOT refused'}{why}, the files before it {'compile' if fine else 'FAIL'}"); ok &= refused and fine
print("\n".join(l for l in got["LCC17_Main"][1].splitlines() if "axioms" in l))
print(f"ACCEPTED: {count} files" if ok else "REJECTED"); sys.exit(0 if ok else 1)
