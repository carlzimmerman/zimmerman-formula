#!/usr/bin/env python3
"""Compiles LCC1 to LCC4, LCC8 and LCC9 (as far as LCC9 rests on them) from source into a new empty folder and judges LCC9. Usage: python3 -I build.py [folder with the Lean packages] [files at a time, 3]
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

# 1. everything LCC9 rests on, from source
every = {f.stem: f for d in sorted((here.parent.parent / "closure_2026_12_24").glob("LCC[1-4]_*")) + [here.parent / "LCC8_the_law_from_the_action_on_record", here] for f in sorted(d.glob("LCC*.lean"))}
src = {}
def take(n):
    if n in src: return
    for i in needs(every[n].read_text()): take(i)
    src[n] = every[n]
for n in sorted(every):
    if n.startswith("LCC9_"): take(n)
whole = top / "whole"; whole.mkdir()
got = {n: v for (_, n), v in compile_all([(whole, [], src)]).items()}
ok, count = True, 0
for f in src:
    if f.endswith("_MUTATE"): continue
    s = sum("sorry" in l for l in got[f][1].splitlines()); count += 1
    print(f"{f}: exit {got[f][0]}, lines with sorry {s}"); ok &= got[f][0] == 0 and s == 0
ax = [l for l in re.sub(r",\n\s*", ", ", got["LCC9_Main"][1]).splitlines() if "axioms" in l]
good = sum(l.endswith(AX) for l in ax)
print(f"LCC9: theorems printed {len(ax)}, on the three standard axioms alone {good}"); ok &= len(ax) == good == 17
code, m = got["LCC9_MUTATE"]; bad, hole = len(re.findall(r"error: (?:Type|Application type) mismatch", m)), m.count("sorryAx")
print(f"LCC9: wrong proofs refused {bad} of 6, hole seen {hole} of 1"); ok &= bad == 6 and hole == 1 and code != 0

# 2. one place of the frozen text changed at a time; the file that must be refused
text = (here / "LCC9_Statement.lean").read_text()
changes = [
    ("Q1, Q2: the new term at half strength", "* lift ", "/ 2 * lift ", None, "LCC9_Flat"),
    ("Q3: the bound twice as strong", "0 < hold c \u2016calm c b\u2016 \u2227 (\u2200 e, e 0 \u2208 J \u2192 hold c \u2016calm c b\u2016 / 2 *", "0 < hold c \u2016calm c b\u2016 \u2227 (\u2200 e, e 0 \u2208 J \u2192 hold c \u2016calm c b\u2016 *", 1, "LCC9_Big"),
    ("Q4: the bound twice as strong", "max 0 (hold c \u2016P0 x\u2016) / 2 *", "max 0 (hold c \u2016P0 x\u2016) *", 1, "LCC9_Galaxy"),
    ("Q5: the clock's rate left out of the push's rule", "(\u2016b\u2016 * D 0 G.T e + stiff c \u2016b\u2016 * \u27eaG.P e, dir b\u27eb) \u2022 dir b", "(stiff c \u2016b\u2016 * \u27eaG.P e, dir b\u27eb) \u2022 dir b", 1, "LCC9_Keep"),
    ("Q6: the bending counted twice in the energy", "+ lam / (16 * Real.pi * c.G) * lap G.T e ^ 2", "+ lam / (8 * Real.pi * c.G) * lap G.T e ^ 2", 1, "LCC9_Keep"),
    ("Q7, Q8: the frequency without the tilt", "* (1 + lam * \u2016q\u2016 ^ 4 /", "* (lam * \u2016q\u2016 ^ 4 /", 1, "LCC9_Wave"),
    ("Q8: the bound without the speeds of the start", "\u221a(A j ^ 2 + B j ^ 2 / om2 c lam b (q j))", "\u221a(A j ^ 2)", 1, "LCC9_Ring"),
]
batches = []
def closure(n, got_):
    for i in needs((here / (n + ".lean")).read_text()):
        if i.startswith("LCC9_"): closure(i, got_)
    got_.setdefault(n, here / (n + ".lean")); return got_
for k, (_, a, b, n, target) in enumerate(changes):
    assert text.count(a) >= 1 and n in (None, text.count(a)), (a, text.count(a))
    d = top / f"changed{k}"; d.mkdir(); (d / "LCC9_Statement.lean").write_text(text.replace(a, b))
    files = closure(target, {}); files["LCC9_Statement"] = d / "LCC9_Statement.lean"
    batches.append((d, [whole], files))
res = compile_all(batches)
for k, ch in enumerate(changes):
    target = ch[-1]; before = [n for n in batches[k][2] if n != target]
    fine = all(res[(k, n)][0] == 0 for n in before); refused = res[(k, target)][0] == 1
    print(f"changed text {k + 1} ({ch[0]}): {target} {'refused' if refused else 'NOT refused'}, the files before it {'compile' if fine else 'FAIL'}"); ok &= refused and fine
print("\n".join(l for l in got["LCC9_Main"][1].splitlines() if "axioms" in l))
print(f"ACCEPTED: {count} files" if ok else "REJECTED"); sys.exit(0 if ok else 1)
