#!/usr/bin/env python3
"""Compiles OWH16 from source into a new empty folder and judges it. Usage: python3 -I build.py [folder with the Lean packages] [files at a time, 4]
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

def needs(text): return [i for i in re.findall(r"^import (\S+)", text, re.M) if i.startswith(("OWH15", "OWH16"))]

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

# 0. the frozen texts are the ones committed before the proofs
ok = True
for name, commit in (("OWH16_Statement.lean", "62a5a17538"), ("OWH16_Statement_2.lean", "e59469d52a")):
    r = subprocess.run(["git", "show", f"{commit}:./{name}"], cwd=here, capture_output=True)
    same = r.returncode == 0 and r.stdout == (here / name).read_bytes(); ok &= same
    print(f"{name} is the text of {commit}: {'yes' if same else 'NO'}", flush=True)

# 1. everything from source
src = {f.stem: f for f in sorted(here.glob("OWH16_*.lean"))}
older = here.parent / "OWH15_one_answer_proved"
while more := {i for f in src.values() for i in needs(f.read_text()) if i not in src}: src.update({i: older / (i + ".lean") for i in more})   # and what of OWH15 they rest on
missing = [(n, i) for n, f in src.items() for i in needs(f.read_text()) if i not in src]
assert not missing, missing
whole = top / "whole"; whole.mkdir()
got = {n: v for (_, n), v in compile_all([(whole, [], src)]).items()}
count = 0
for f in src:
    if f.endswith("_MUTATE"): continue
    s = sum("sorry" in l for l in got[f][1].splitlines()); count += 1
    print(f"{f}: exit {got[f][0]}, lines with sorry {s}", flush=True); ok &= got[f][0] == 0 and s == 0
ax = [l for l in re.sub(r",\n\s*", ", ", got["OWH16_Main"][1]).splitlines() if "axioms" in l]
good = sum(l.endswith(AX) for l in ax)
print(f"theorems printed {len(ax)}, on the three standard axioms alone {good}"); ok &= len(ax) == good == 19
code, m = got["OWH16_MUTATE"]; bad, hole = m.count("error: Type mismatch"), m.count("sorryAx")
print(f"wrong proofs refused {bad} of 7, hole seen {hole} of 1", flush=True); ok &= bad == 7 and hole == 1 and code != 0

# 2. one place of a frozen text changed at a time; the file that must be refused
A, B = "OWH16_Statement", "OWH16_Statement_2"
changes = [
    ("the push has three quarters of its energy", A, "- (4 * r.a ^ 2 * (\u2016((phi", "- (3 * r.a ^ 2 * (\u2016((phi", "OWH16_Least"),
    ("the clock's slope with the other sign", A, "clock : \u2200 f : S.Fn, 2 * \u222b", "clock : \u2200 f : S.Fn, -2 * \u222b", "OWH16_Least"),
    ("the even charge five times and not six in the clock", A, "+ 6 * r.a * toHeld.nu", "+ 5 * r.a * toHeld.nu", "OWH16_Least"),
    ("the bending sees the matter's momentum differently in the one slice", A, "= -2 * \u222b x, \u27eaG.J x, (Z : \u03a9 \u2192 Vec) x\u27eb \u2202S.vol", "= -2 * \u222b x, \u27eaG.J x, (phi : \u03a9 \u2192 \u211d) x \u2022 (Z : \u03a9 \u2192 Vec) x\u27eb \u2202S.vol", "OWH16_Good"),
    ("the threshold may change twice as fast", A, "* \u03bc \u2264 tau * (\u03bc' - \u03bc) * r.thr \u03bc", "* \u03bc \u2264 2 * tau * (\u03bc' - \u03bc) * r.thr \u03bc", "OWH16_Num"),
    ("W2: the potential may be twice as deep", A, "  shallow : 64 *", "  shallow : 16 *", "OWH16_One"),
    ("W2: matter may only just outweigh", A, "* X.law.D0 ^ 2 / m < m * X.mean", "* X.law.D0 ^ 2 / m \u2264 m * X.mean", "OWH16_One"),
    ("W2: the even charge weighs nothing in the condition", A, "  dense : G.be * (M - m) + (6 + 8 * toll q tau) * (r.a * X.nu * y) +", "  dense : G.be * (M - m) +", "OWH16_One"),
    ("W3: 2 a nu C1^2 and not 3", A, "    3 * (r.a * X.nu * C1 ^ 2) < 2", "    2 * (r.a * X.nu * C1 ^ 2) < 2", "OWH16_One"),
    ("W3: without the same pace", A, "* (Z.N : \u03a9 \u2192 \u211d) x \u2202S.vol \u2192", "* (X.N : \u03a9 \u2192 \u211d) x \u2202S.vol \u2192", "OWH16_One"),
    ("W4: lengths 40 times longer with the threshold on record", A, "64 * y ^ 2 * 10 ^ 2 * toll 10 (1 / 2) \u2264", "64 * y ^ 2 * 40 ^ 2 * toll 40 (1 / 2) \u2264", "OWH16_Count"),
    ("W5: three and two", A, "(across q) = 2", "(across q) = 3", "OWH16_Count"),
    ("W6: half of the volume's part", A, "- 4 / 3 * k * v'", "- 2 / 3 * k * v'", "OWH16_Pairs"),
    ("W7: with the a0 that was given", A, "r'.thr = r.thr \u2227", "r'.a = r.a \u2227", "OWH16_Push"),
    ("A1: the pairs without the even part taken out", B, "\u2200 A : flat3, (\u2200 B \u2208 across q, meet B A = 0) \u2192 A \u2208 named q", "\u2200 A : flat3, (\u2200 B \u2208 across q, meet B A = 0) \u2192 A \u2208 across q", "OWH16_Count"),
    ("A2: the bending three times and not twice", B, "(X.mean + 2 * X.stir)", "(X.mean + 3 * X.stir)", "OWH16_One"),
    ("A2: the potential may be twice as deep", B, "  shallow : 64 *", "  shallow : 16 *", "OWH16_One"),
    ("A4: calm charge more than all matter", B, "0 < G.s x \u2227 2 * r'.a * G.s x \u2264 G.rho 1 x", "0 < G.s x \u2227 G.rho 1 x < 2 * r'.a * G.s x", "OWH16_Push"),
    ("A4: a curved box", B, "  R : \u2200 x, S.R x = 0", "  R : \u2200 x, S.R x = 1", "OWH16_Some"),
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
