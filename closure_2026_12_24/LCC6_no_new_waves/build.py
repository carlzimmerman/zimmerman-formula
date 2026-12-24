#!/usr/bin/env python3
"""Compiles LCC1 to LCC6 from source into a new empty folder and judges them. Usage: python3 -I build.py [folder with the Lean packages] [files at a time, 4]
Needs elan and a built Mathlib at the pin of fable_independent_2026/lean_2026 (Lean v4.34.0-rc2). Reads that folder, writes nothing into it.
Each file starts as soon as the files it imports are done; nothing that was compiled before is used."""
import os, re, subprocess, sys, tempfile, threading
from pathlib import Path
here = Path(__file__).resolve().parent
lanes = {"LCC1": "LCC1_calm_charge_in_lean", "LCC2": "LCC2_from_the_relativistic_action", "LCC3": "LCC3_expanding_universe", "LCC4": "LCC4_small_ripples", "LCC5": "LCC5_gravity_waves", "LCC6": here.name}
want = {"LCC2": (17, 6), "LCC3": (14, 6), "LCC4": (13, 6), "LCC5": (12, 6), "LCC6": (12, 6)}  # theorems printed, wrong proofs refused
kit = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else (here / "../../fable_independent_2026/lean_2026").resolve()
jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 4
out = Path(tempfile.mkdtemp())
lean = subprocess.run(["elan", "which", "lean"], cwd=kit, capture_output=True, text=True, check=True).stdout.strip()
path = ":".join([str(out)] + sorted(str(p) for p in kit.glob(".lake/packages/*/.lake/build/lib/lean")))
src = {f.stem: f for lane, d in lanes.items() for f in sorted((here.parent / d).glob(lane + "_*.lean"))}
need = {n: [i for i in re.findall(r"^import (\S+)", f.read_text(), re.M) if i.startswith("LCC")] for n, f in src.items()}
missing = [(n, i) for n, l in need.items() for i in l if i not in src]
assert not missing, missing
code, text, lock = {}, {}, threading.Condition()

def work():
    while True:
        with lock:
            while True:
                todo = [n for n in src if n not in code and n not in running]
                if not todo: return
                ready = [n for n in todo if all(code.get(i) == 0 for i in need[n])]
                dead = [n for n in todo if any(code.get(i, 0) != 0 for i in need[n])]
                for n in dead: code[n], text[n] = -1, "not tried: an import failed"
                if dead: lock.notify_all(); continue
                if ready: name = ready[0]; running.add(name); break
                lock.wait()
        r = subprocess.run([lean, "-R", str(src[name].parent), "-o", str(out / (name + ".olean")), str(src[name])], env={**os.environ, "LEAN_PATH": path, "LEAN_NUM_THREADS": "2"}, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        with lock: code[name], text[name] = r.returncode, r.stdout; running.discard(name); lock.notify_all()

running = set()
crew = [threading.Thread(target=work) for _ in range(jobs)]
[t.start() for t in crew]; [t.join() for t in crew]
ok, n = True, 0
for f in src:
    if f.endswith("_MUTATE"): continue
    s = sum("sorry" in l for l in text[f].splitlines()); n += 1
    print(f"{f}: exit {code[f]}, lines with sorry {s}"); ok &= code[f] == 0 and s == 0
for lane, (a, b) in want.items():
    ax = [l for l in re.sub(r",\n\s*", ", ", text[lane + "_Main"]).splitlines() if "axioms" in l]
    good = sum(l.endswith("depends on axioms: [propext, Classical.choice, Quot.sound]") for l in ax)
    print(f"{lane}: theorems printed {len(ax)}, on the three standard axioms alone {good}"); ok &= len(ax) == good == a
    m = text[lane + "_MUTATE"]; bad, hole = m.count("error: Type mismatch"), m.count("sorryAx")
    print(f"{lane}: wrong proofs refused {bad} of {b}, hole seen {hole} of 1"); ok &= bad == b and hole == 1 and code[lane + "_MUTATE"] != 0
print("\n".join(l for l in text["LCC6_Main"].splitlines() if "axioms" in l))
print(f"ACCEPTED: {n} files" if ok else "REJECTED"); sys.exit(0 if ok else 1)
