#!/usr/bin/env python3
"""Compiles NCC1 and WPW1 from source into a new empty folder and judges WPW1. Usage: python3 -I build.py whole|changed [folder with the Lean packages] [files at a time, 3]
Needs elan and a built Mathlib at the pin of fable_independent_2026/lean_2026 (Lean v4.34.0-rc2). Reads that folder, writes nothing into it. Nothing that was compiled before is used, but for Mathlib.
whole:   every file of both lanes; no hole; the axioms of every theorem of WPW1; wrong proofs refused; then every declaration of WPW1 once more through Lean's separate checker (leanchecker). (NCC1's own build.py does that for NCC1.)
changed: WPW1's frozen text is changed, in a copy, and the same proofs are offered to it. The theorem named must be refused, with those in the same file that lean on it (named too), and no other; all files before it must still compile."""
import os, re, subprocess, sys, tempfile, threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
here = Path(__file__).resolve().parent
ncc1 = (here / "../../closure_2026_12_25/NCC1_what_the_law_of_galaxies_takes").resolve()
part = sys.argv[1]
kit = Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else (here / "../../fable_independent_2026/lean_2026").resolve()
jobs = int(sys.argv[3]) if len(sys.argv) > 3 else 3
lean = subprocess.run(["elan", "which", "lean"], cwd=kit, capture_output=True, text=True, check=True).stdout.strip()
libs = sorted(str(p) for p in kit.glob(".lake/packages/*/.lake/build/lib/lean"))
top = Path(tempfile.mkdtemp())
AX = "depends on axioms: [propext, Classical.choice, Quot.sound]"
src = {f.stem: f for d, g in ((ncc1, "NCC1_*.lean"), (here, "WPW1_*.lean")) for f in sorted(d.glob(g)) if f.stem != "NCC1_MUTATE"}
needs = {n: [i for i in re.findall(r"^import (\S+)", f.read_text(), re.M) if i[:4] in ("NCC1", "WPW1")] for n, f in src.items()}
assert all(i in src for l in needs.values() for i in l)

def compile_all(batches):
    """batches: list of (folder for the output, {name: source file}, folders with files compiled before); returns {(batch, name): (exit code, text)}"""
    done, running, lock = {}, set(), threading.Condition()
    todo_all = [(b, n) for b, (_, files, _) in enumerate(batches) for n in files]
    def work():
        while True:
            with lock:
                while True:
                    todo = [w for w in todo_all if w not in done and w not in running]
                    if not todo: return
                    mine = lambda w: [i for i in needs[w[1]] if i in batches[w[0]][1]]
                    dead = [w for w in todo if any(done.get((w[0], i), (0,))[0] != 0 for i in mine(w))]
                    for w in dead: done[w] = (-1, "not tried: an import failed")
                    if dead: lock.notify_all(); continue
                    ready = [w for w in todo if all((w[0], i) in done for i in mine(w))]
                    if ready: w = ready[0]; running.add(w); break
                    lock.wait()
            out, files, old = batches[w[0]]
            r = subprocess.run(["nice", "-n", "5", lean, "-R", str(files[w[1]].parent), "-o", str(out / (w[1] + ".olean")), str(files[w[1]])], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                               env={**os.environ, "LEAN_PATH": ":".join([str(out)] + [str(o) for o in old] + libs), "LEAN_NUM_THREADS": "2"})
            with lock: done[w] = (r.returncode, r.stdout); running.discard(w); lock.notify_all()
    crew = [threading.Thread(target=work) for _ in range(jobs)]
    [t.start() for t in crew]; [t.join() for t in crew]
    return done

def refused(name, text):
    """names of the theorems in which the errors stand"""
    lines, out = src[name].read_text().splitlines(), set()
    for n in re.findall(r"\.lean:(\d+):\d+: error", text):
        heads = [m.group(1) for l in lines[:int(n)] if (m := re.match(r"(?:theorem|lemma) (\S+)", l))]
        out.add(heads[-1] if heads else "?")
    return out

ok, base = True, top / "whole"
base.mkdir()
old = {n: f for n, f in src.items() if n[:4] == "NCC1"}
new = {n: f for n, f in src.items() if n[:4] == "WPW1"}
if part == "whole":
    got = {n: v for (_, n), v in compile_all([(base, src, [])]).items()}
    names = [n for n in src if n != "WPW1_MUTATE"]
    for n in names:
        s = got[n][1].count("sorry"); print(f"{n}: exit {got[n][0]}, holes {s}"); ok &= got[n][0] == 0 and s == 0
    for lane, n in (("NCC1", 25), ("WPW1", 21)):
        ax = [l for l in re.sub(r",\n\s*", ", ", got[lane + "_Main"][1]).splitlines() if "axioms" in l]; good = sum(l.endswith(AX) for l in ax)
        print(f"{lane}: theorems printed {len(ax)}, on Lean's three standard axioms alone {good}"); ok &= len(ax) == good == n
    code, m = got["WPW1_MUTATE"]; bad, hole = m.count("error: Type mismatch"), m.count("sorryAx")
    print(f"wrong proofs refused {bad} of 9, hole seen {hole} of 1"); ok &= bad == 9 and hole == 1 and code != 0
    # one file at a time: given all at once it holds them all in memory. A run stopped from outside (a negative code) is no verdict and is tried again, twice at most
    def again(n):
        codes = []
        while not codes or (codes[-1] < 0 and len(codes) < 3):
            r = subprocess.run(["nice", "-n", "5", str(Path(lean).with_name("leanchecker")), n], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env={**os.environ, "LEAN_PATH": ":".join([str(base)] + libs), "LEAN_NUM_THREADS": "2"})
            codes.append(r.returncode)
        return n, codes, r.stdout.strip()[:300]
    mine = [n for n in names if n in new]
    with ThreadPoolExecutor(jobs) as crew: seen = list(crew.map(again, mine))
    for n, codes, out in seen:
        if codes != [0]: print(f"leanchecker {n}: exit {codes} {out}")
    fine = sum(codes[-1] == 0 for _, codes, _ in seen); print(f"leanchecker, every declaration of WPW1 again through the kernel: {fine} of {len(mine)} files pass"); ok &= fine == len(mine)
    print("\n".join(l for l in re.sub(r",\n\s*", ", ", got["WPW1_Main"][1]).splitlines() if "axioms" in l))
else:
    text = (here / "WPW1_Statement.lean").read_text()
    # (what is changed, old, new, how often it stands there, which one is changed, file, theorem to be refused there and those that lean on it)
    C = {
        "threads": [("the clock rate left out along the pull", "![-1, (N (x 1) * A (x 1)) ^ 2,", "![-1, (A (x 1)) ^ 2,", 1, 0, "WPW1_Space", "threads_ball w10a")],
        "own": [("gravity's own stress twice as large across the pull", "- B.pull (x 1) ^ 2 / 2 * round", "- B.pull (x 1) ^ 2 * round", 1, 0, "WPW1_Space", "w10a")],
        "squeeze": [("the time part counted as a pressure", "∑ i : Fin 3, T i.succ i.succ / g i.succ i.succ", "∑ i : Fin 4, T i i / g i i", 1, 0, "WPW1_Space", "squeeze_eq")],
        "space": [("W1 with half the factor", "-(16 * Real.pi * G) * all ∧", "-(8 * Real.pi * G) * all ∧", 1, 0, "WPW1_Space", "w1")],
        "one": [("W3 with the other sign", "(-press Q s) 1)", "(press Q s) 1)", 1, 0, "WPW1_Press", "w3"),
                ("W5 with half the a0", "a0 = -2 / b", "a0 = -1 / b", 1, 0, "WPW1_Press", "w5"),
                ("W7 with the fourth power", "press Q s / s ^ 3) (𝓝[>] 0) (𝓝 0)", "press Q s / s ^ 4) (𝓝[>] 0) (𝓝 0)", 1, 0, "WPW1_Press", "w7"),
                ("W9 up to twice the pull", "(∀ s ∈ Ioo 0 (a0 / 2), press Q s = 0)", "(∀ s ∈ Ioo 0 a0, press Q s = 0)", 1, 0, "WPW1_Press", "w9")],
        "two": [("W2 for a push of half the weight", "(𝓝[>] 0) (𝓝 1) ↔", "(𝓝[>] 0) (𝓝 2) ↔", 1, 0, "WPW1_Press", "w2 w5 not_x2")],
        "six": [("W6 with the third power", "|press Q s| ≤ K * s ^ 4)", "|press Q s| ≤ K * s ^ 3)", 1, 0, "WPW1_Press", "w6")],
        "part": [("R1 with the warmer and the colder edge changed over", "deriv (hole M q h) p ↔ q < M) ∧", "deriv (hole M q h) p ↔ M < q) ∧", 1, 0, "WPW1_Where", "r1"),
                 ("R2 with the bare mass for the push", "(𝓝 |e|))", "(𝓝 m0))", 1, 0, "WPW1_Where", "r2"),
                 ("R3 with half the a0", "Equal Q (2 * H)", "Equal Q H", 1, 0, "WPW1_Where", "r3"),
                 ("R4 with a square for the cube", "(C * s ^ 3)", "(C * s ^ 2)", 1, 0, "WPW1_Where", "r4")],
        "main": [("W4 with twice the a0", "Q s = s - k * s ^ 2) → Law G (1 / k) Q", "Q s = s - k * s ^ 2) → Law G (2 / k) Q", 1, 0, "WPW1_Main", "w4"),
                 ("W8 with a quarter of the room", "≤ 4 * w ^ 2 / (r * B.pull r)", "≤ w ^ 2 / (r * B.pull r)", 1, 0, "WPW1_Main", "w8"),
                 ("W10 with half the pressure along the pull", "= 2 / 3 * k * B.pull (x 1) ^ 3", "= 1 / 3 * k * B.pull (x 1) ^ 3", 1, 0, "WPW1_Main", "w10 not_x5")],
    }
    def before(n, seen):
        for i in needs[n]:
            if i in new: before(i, seen)
        seen.setdefault(n, src[n]); return seen
    first = compile_all([(base, old, [])]); fine0 = all(v[0] == 0 for v in first.values()); print(f"NCC1: {len(first)} files {'compile' if fine0 else 'FAIL'}"); ok &= fine0
    batches = []
    for k, cs in C.items():
        now = text
        for what, a, b, n, which, f, th in cs:
            cut = text.split(a); assert len(cut) == n + 1, (what, len(cut) - 1)
            at = len(a.join(now.split(a)[:which + 1])); now = now[:at] + b + now[at + len(a):]
        d = top / k; d.mkdir(); (d / "WPW1_Statement.lean").write_text(now)
        files = {}
        for c in cs: before(c[5], files)
        files["WPW1_Statement"] = d / "WPW1_Statement.lean"; batches.append((d, files, [base]))
    res = compile_all(batches)
    for b, (k, cs) in enumerate(C.items()):
        aim = {}
        for c in cs: aim.setdefault(c[5], set()).update(c[6].split())
        fine = all(res[(b, n)][0] == 0 for n in batches[b][1] if n not in aim)
        for what, *_, f, th in cs:
            code, out = res[(b, f)]; hit = refused(f, out); good = code == 1 and hit == aim[f]
            print(f"{what}: {f} refused at {', '.join(sorted(hit)) or 'nothing'} (wanted {', '.join(sorted(aim[f]))}); files before it {'compile' if fine else 'FAIL'}"); ok &= good and fine
print(("ACCEPTED: " if ok else "REJECTED: ") + part); sys.exit(0 if ok else 1)
