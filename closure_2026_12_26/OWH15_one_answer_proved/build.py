#!/usr/bin/env python3
"""Compiles OWH15 from source into a new empty folder and judges it. Usage: python3 -I build.py [folder with the Lean packages] [files at a time, 4]
Needs elan and a built Mathlib at the pin of fable_independent_2026/lean_2026 (Lean v4.34.0-rc2). Reads that folder, writes nothing into it.
Each file starts as soon as the files it imports are done; nothing that was compiled before is used.
Then the frozen texts are changed in one place at a time, in a copy, and the proofs are offered to the changed text: the named one must be refused."""
import os, re, subprocess, sys, tempfile, threading
from pathlib import Path
here = Path(__file__).resolve().parent
kit = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else (here / "../../fable_independent_2026/lean_2026").resolve()
jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 4
lean = subprocess.run(["elan", "which", "lean"], cwd=kit, capture_output=True, text=True, check=True).stdout.strip()
libs = sorted(str(p) for p in kit.glob(".lake/packages/*/.lake/build/lib/lean"))
top = Path(tempfile.mkdtemp())
AX = "depends on axioms: [propext, Classical.choice, Quot.sound]"

def needs(text): return [i for i in re.findall(r"^import (\S+)", text, re.M) if i.startswith("OWH15")]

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
src = {f.stem: f for f in sorted(here.glob("OWH15_*.lean"))}
missing = [(n, i) for n, f in src.items() for i in needs(f.read_text()) if i not in src]
assert not missing, missing
whole = top / "whole"; whole.mkdir()
got = {n: v for (_, n), v in compile_all([(whole, [], src)]).items()}
ok, count = True, 0
for f in src:
    if f.endswith("_MUTATE"): continue
    s = sum("sorry" in l for l in got[f][1].splitlines()); count += 1
    print(f"{f}: exit {got[f][0]}, lines with sorry {s}", flush=True); ok &= got[f][0] == 0 and s == 0
ax = [l for l in re.sub(r",\n\s*", ", ", got["OWH15_Main"][1]).splitlines() if "axioms" in l]
good = sum(l.endswith(AX) for l in ax)
print(f"theorems printed {len(ax)}, on the three standard axioms alone {good}"); ok &= len(ax) == good == 17
code, m = got["OWH15_MUTATE"]; bad, hole = m.count("error: Type mismatch"), m.count("sorryAx")
print(f"wrong proofs refused {bad} of 5, hole seen {hole} of 1", flush=True); ok &= bad == 5 and hole == 1 and code != 0

# 2. one place of a frozen text changed at a time; the file that must be refused
A, B = "OWH15_Statement", "OWH15_Statement_2"
END1 = "\u2192 theta L m M y (a * L.D0 * S.C) (a * nu * S.C ^ 2) < 1 \u2192\n  (\u2200\u1d50 x \u2202S.vol, (X.N"
MEAN = "\u222b x, (X.N : \u03a9 \u2192 \u211d) x \u2202S.vol = \u222b x, (Z.N : \u03a9 \u2192 \u211d) x \u2202S.vol "
END3 = "SameEnergy X Z \u2192 3 * (a * nu * S.C ^ 2) < 2 * \u221aL.eps \u2192\n  (\u2200\u1d50 x \u2202S.vol, (X.N"
changes = [
    ("the law without its step", A, "max L.D0 (e / (1 + e))", "min L.D0 (e / (1 + e))", "OWH15_Law"),
    ("the charge draws the flux in with the other sign", A, "= -\u222b x, (G.s x - nu)", "= \u222b x, (G.s x - nu)", "OWH15_One"),
    ("the push weighs three times and not twice in the clock", A, "x + 2 * a ^ 2 * (N", "x + 3 * a ^ 2 * (N", "OWH15_One"),
    ("U1: theta may be 1", A, END1, END1.replace("< 1", "\u2264 1"), "OWH15_One"),
    ("U1: without the same mean pace", A, MEAN + END1, MEAN.replace("Z.N", "X.N") + END1, "OWH15_One"),
    ("V3: 3 n may be 2 sqrt(eps)", B, END3, END3.replace("< 2", "\u2264 2"), "OWH15_Deep"),
    ("V3: without the energy condition", B, END3, END3.replace("X Z", "X X"), "OWH15_Deep"),
    ("V3: the even term 4 times and not 3", B, "|b| \u2264 3 \u2192 (\u2203 m > 0, \u2200 x, m \u2264 (X.N : \u03a9 \u2192 \u211d) x \u2227 m \u2264 (Z.N : \u03a9 \u2192 \u211d) x) \u2192 \u222b", "|b| \u2264 4 \u2192 (\u2203 m > 0, \u2200 x, m \u2264 (X.N : \u03a9 \u2192 \u211d) x \u2227 m \u2264 (Z.N : \u03a9 \u2192 \u211d) x) \u2192 \u222b", "OWH15_Deep"),
    ("V4: two horizons today", B, "q \u2264 19 / 10", "q \u2264 2", "OWH15_Deep"),
    ("V5: with no even charge", B, "0 < nu \u2227", "nu \u2264 0 \u2227", "OWH15_Push"),
    ("V6: twice as strong", B, "* S.C ^ 2 < 1 \u2192", "* S.C ^ 2 < 2 \u2192", "OWH15_Kinds"),
    ("V6: the even charges count twice", B, "b * \u2211 i, n i * (Y i", "b * \u2211 i, 2 * n i * (Y i", "OWH15_Kinds"),
]
def reach(n, seen):
    for i in needs(src[n].read_text()): reach(i, seen)
    seen.add(n); return seen
batches = []
for k, (_, frozen, a, b, target) in enumerate(changes):
    text = src[frozen].read_text(); assert text.count(a) == 1, (k + 1, a, text.count(a))
    d = top / f"changed{k}"; d.mkdir(); (d / (frozen + ".lean")).write_text(text.replace(a, b))
    files = {n: src[n] for n in reach(target, set()) if frozen in reach(n, set())}; files[frozen] = d / (frozen + ".lean")   # only what rests on the changed text
    batches.append((d, [whole], files))
res = compile_all(batches)
for k, ch in enumerate(changes):
    target = ch[-1]; before = [n for n in batches[k][2] if n != target]
    fine = all(res[(k, n)][0] == 0 for n in before); refused = res[(k, target)][0] == 1
    print(f"changed text {k + 1} ({ch[0]}): {target} {'refused' if refused else 'NOT refused'}, the files before it {'compile' if fine else 'FAIL'}"); ok &= refused and fine
print("\n".join(ax))
print(f"ACCEPTED: {count} files" if ok else "REJECTED"); sys.exit(0 if ok else 1)
