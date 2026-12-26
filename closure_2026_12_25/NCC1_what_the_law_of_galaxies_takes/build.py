#!/usr/bin/env python3
"""Compiles NCC1 from source into a new empty folder and judges it. Usage: python3 -I build.py whole|changed [folder with the Lean packages] [files at a time, 3]
Needs elan and a built Mathlib at the pin of fable_independent_2026/lean_2026 (Lean v4.34.0-rc2). Reads that folder, writes nothing into it. Nothing that was compiled before is used, but for Mathlib.
whole:   every file; no hole; the axioms of every theorem; wrong proofs refused; then every declaration once more through Lean's separate checker (leanchecker).
changed: the frozen text is changed, in a copy, and the same proofs are offered to it. The theorem named must be refused, and no other in its file; all files before it must still compile."""
import os, re, subprocess, sys, tempfile, threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
here = Path(__file__).resolve().parent
part = sys.argv[1]
kit = Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else (here / "../../fable_independent_2026/lean_2026").resolve()
jobs = int(sys.argv[3]) if len(sys.argv) > 3 else 3
lean = subprocess.run(["elan", "which", "lean"], cwd=kit, capture_output=True, text=True, check=True).stdout.strip()
libs = sorted(str(p) for p in kit.glob(".lake/packages/*/.lake/build/lib/lean"))
top = Path(tempfile.mkdtemp())
AX = "depends on axioms: [propext, Classical.choice, Quot.sound]"
src = {f.stem: f for f in sorted(here.glob("NCC1_*.lean"))}
needs = {n: [i for i in re.findall(r"^import (\S+)", f.read_text(), re.M) if i.startswith("NCC1")] for n, f in src.items()}
assert all(i in src for l in needs.values() for i in l)

def compile_all(batches):
    """batches: list of (folder for the output, {name: source file}); returns {(batch, name): (exit code, text)}"""
    done, running, lock = {}, set(), threading.Condition()
    todo_all = [(b, n) for b, (_, files) in enumerate(batches) for n in files]
    def work():
        while True:
            with lock:
                while True:
                    todo = [w for w in todo_all if w not in done and w not in running]
                    if not todo: return
                    dead = [w for w in todo if any(done.get((w[0], i), (0,))[0] != 0 for i in needs[w[1]])]
                    for w in dead: done[w] = (-1, "not tried: an import failed")
                    if dead: lock.notify_all(); continue
                    ready = [w for w in todo if all((w[0], i) in done for i in needs[w[1]])]
                    if ready: w = ready[0]; running.add(w); break
                    lock.wait()
            out, files = batches[w[0]]
            r = subprocess.run(["nice", "-n", "5", lean, "-R", str(files[w[1]].parent), "-o", str(out / (w[1] + ".olean")), str(files[w[1]])], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                               env={**os.environ, "LEAN_PATH": ":".join([str(out)] + libs), "LEAN_NUM_THREADS": "2"})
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

ok = True
if part == "whole":
    d = top / "whole"; d.mkdir()
    got = {n: v for (_, n), v in compile_all([(d, src)]).items()}
    names = [n for n in src if not n.endswith("_MUTATE")]
    for n in names:
        s = got[n][1].count("sorry"); print(f"{n}: exit {got[n][0]}, holes {s}"); ok &= got[n][0] == 0 and s == 0
    ax = [l for l in re.sub(r",\n\s*", ", ", got["NCC1_Main"][1]).splitlines() if "axioms" in l]; good = sum(l.endswith(AX) for l in ax)
    print(f"theorems printed {len(ax)}, on Lean's three standard axioms alone {good}"); ok &= len(ax) == good == 25
    code, m = got["NCC1_MUTATE"]; bad, hole = m.count("error: Type mismatch"), m.count("sorryAx")
    print(f"wrong proofs refused {bad} of 7, hole seen {hole} of 1"); ok &= bad == 7 and hole == 1 and code != 0
    # one file at a time: given all at once it holds them all in memory. A run stopped from outside (a negative code) is no verdict and is tried again, twice at most
    def again(n):
        codes = []
        while not codes or (codes[-1] < 0 and len(codes) < 3):
            r = subprocess.run(["nice", "-n", "5", str(Path(lean).with_name("leanchecker")), n], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env={**os.environ, "LEAN_PATH": ":".join([str(d)] + libs), "LEAN_NUM_THREADS": "2"})
            codes.append(r.returncode)
        return n, codes, r.stdout.strip()[:300]
    with ThreadPoolExecutor(jobs) as crew: seen = list(crew.map(again, names))
    for n, codes, out in seen:
        if codes != [0]: print(f"leanchecker {n}: exit {codes} {out}")
    fine = sum(codes[-1] == 0 for _, codes, _ in seen); print(f"leanchecker, every declaration again through the kernel: {fine} of {len(names)} files pass"); ok &= fine == len(names)
    print("\n".join(ax))
else:
    text = (here / "NCC1_Statement.lean").read_text()
    # (what is changed, old, new, how often it stands there, which one is changed, file, theorem to be refused there)
    C = {
        "Einstein": [("Einstein's equations with 4 pi G", "= 8 * Real.pi * G * T x a b", "= 4 * Real.pi * G * T x a b", 1, 0, "NCC1_Reduce", "einstein_iff")],
        # source_iff has a copy of this equation in its own text, so the change is met where the premise itself is used: in facts
        "flux": [("twice the fluid as the flux's source", "(B.rc (x 1) * whirl B.N 0 0 x a)", "(2 * B.rc (x 1) * whirl B.N 0 0 x a)", 1, 0, "NCC1_Law", "facts")],
        "Christoffel": [("one sign in Christoffel's symbol", "- D d (fun z => g z a b) x)", "+ D d (fun z => g z a b) x)", 1, 0, "NCC1_Curv", "gam_diag")],
        "stress": [("the field's pressure across itself left out", " + lagr G Q s * (g a b + k a * k b - e a * e b)", "", 1, 0, "NCC1_Stress", "fluid_diag")],
        "fall": [("the stars need not fall freely", "∀ r ∈ Ioo 0 R, FreeFall (round B.N B.A) (circle (B.N r) r (B.v r))", "True", 1, 0, "NCC1_Law", "facts")],
        "centre": [("a mass may be packed into the centre", "Tendsto (fun r => r * (1 - 1 / B.A r ^ 2)) (𝓝[>] 0) (𝓝 0)", "True", 1, 0, "NCC1_Stars", "left_over")],
        "targets": [("G4 with twice the mass", "(𝓝 (G * M * a0)) ↔", "(𝓝 (2 * (G * M * a0))) ↔", 1, 0, "NCC1_Weak", "g4"),
                    ("G3 with twice the mass", "abs (B.v r ^ 4 - G * B.stars r * a0)", "abs (B.v r ^ 4 - 2 * G * B.stars r * a0)", 2, 0, "NCC1_Gal", "g3"),
                    ("G7 with slower stars than were built", "B.v r ^ 2 ≤ top ∧", "B.v r ^ 2 ≤ top / 10 ∧", 1, 0, "NCC1_Plain", "g7"),
                    ("G8 with a flatter curve than is true", "abs (B.v r ^ 2 - V ^ 2) ≤ 2 * V ^ 4", "abs (B.v r ^ 2 - V ^ 2) ≤ V ^ 4 / 2", 1, 0, "NCC1_Flat", "g8"),
                    ("G12 without the half", "(1 / 2 * √(-g.det) * ∑ a", "(√(-g.det) * ∑ a", 1, 0, "NCC1_Vary", "g12"),
                    ("G13 with a push of twice the weight", "field G (fun q => q) (cloud U z)", "field G (fun q => q / 2) (cloud U z)", 1, 0, "NCC1_Cloud", "g13")],
    }
    def before(n, seen):
        for i in needs[n]: before(i, seen)
        seen.setdefault(n, src[n]); return seen
    batches = []
    for k, cs in C.items():
        new = text
        for what, a, b, n, which, f, th in cs:
            cut = text.split(a); assert len(cut) == n + 1, (what, len(cut) - 1)
            at = len(a.join(new.split(a)[:which + 1])); new = new[:at] + b + new[at + len(a):]
        d = top / k; d.mkdir(); (d / "NCC1_Statement.lean").write_text(new)
        files = {}
        for c in cs: before(c[5], files)
        files["NCC1_Statement"] = d / "NCC1_Statement.lean"; batches.append((d, files))
    res = compile_all(batches)
    for b, (k, cs) in enumerate(C.items()):
        aim = {}
        for c in cs: aim.setdefault(c[5], set()).add(c[6])
        fine = all(res[(b, n)][0] == 0 for n in batches[b][1] if n not in aim)
        for what, *_, f, th in cs:
            code, out = res[(b, f)]; hit = refused(f, out); good = code == 1 and hit == aim[f]
            print(f"{what}: {f} refused at {', '.join(sorted(hit)) or 'nothing'} (wanted {', '.join(sorted(aim[f]))}); files before it {'compile' if fine else 'FAIL'}"); ok &= good and fine
print(("ACCEPTED: " if ok else "REJECTED: ") + part); sys.exit(0 if ok else 1)
