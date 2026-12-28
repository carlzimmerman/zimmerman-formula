"""LCC21, a second look at the compiled files. 1. The two theorems that hold all targets together, the three that stand beside the frozen text, and the three on which these rest: on which axioms they rest, asked of Lean. 2. Every declaration of the LCC21 files goes once more through Lean's separate checker (leanchecker), one file at a time.
Usage: python3 -I replay.py [folder with the compiled files of LCC1 to LCC21] [folder with Lean packages] [files at a time, 1]
The compiled files come from the same sources as build.py's; that program deletes its own when it ends. Only LCC21's own files are looked at again, not those it rests on.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED; footings never pooled."""
import os, re, subprocess, sys, tempfile, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
made, packs = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
jobs = int(sys.argv[3]) if len(sys.argv) > 3 else 1
version = (packs / "lean-toolchain").read_text().strip().split(":")[-1]
checker = Path.home() / ".elan/toolchains" / f"leanprover--lean4---{version}" / "bin/leanchecker"
libs = [str(p) for p in sorted((packs / ".lake/packages").glob("*/.lake/build/lib/lean"))]
WHOLE = ["LCC21.all", "LCC21.none", "LCC21.ways_meant", "LCC21.flat_price", "LCC21.w1_pays", "LCC21.sheets_price", "LCC21.sheets_below", "LCC21.allowed"]
names = sorted(p.stem for p in HERE.glob("LCC21_*.lean") if p.stem != "LCC21_MUTATE")


def look(name):
    start = time.time()
    r = subprocess.run(["nice", "-n", "5", str(checker), name], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                       env={**os.environ, "LEAN_PATH": ":".join([str(made)] + libs), "LEAN_NUM_THREADS": "2"})
    print(f"{name}: exit {r.returncode}{'' if r.returncode == 0 else ' ' + r.stdout[-300:]}, {time.time() - start:.0f} s", flush=True)
    return r.returncode == 0


missing = [n for n in names if not (made / f"{n}.olean").exists()]
if missing:
    sys.exit(f"not compiled: {missing}")
with tempfile.TemporaryDirectory() as d:
    f = Path(d) / "whole.lean"
    f.write_text("import LCC21_Beside\n" + "".join(f"#print axioms {n}\n" for n in WHOLE))
    r = subprocess.run([str(checker.parent / "lean"), str(f)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env={**os.environ, "LEAN_PATH": ":".join([str(made)] + libs), "LEAN_NUM_THREADS": "2"})
told = re.sub(r",\n\s*", ", ", r.stdout)
whole = [n for n in WHOLE if f"'{n}' depends on axioms: [propext, Classical.choice, Quot.sound]" in told]
print(f"all targets together, and what stands beside them: {len(whole)} of {len(WHOLE)} theorems ({', '.join(n.split('.')[-1] for n in WHOLE)}) on the three standard axioms alone{'' if len(whole) == len(WHOLE) else ' NOT ALL: ' + told[-600:]}", flush=True)
with ThreadPoolExecutor(jobs) as pool:
    fine = list(pool.map(look, names))
print(f"leanchecker, every declaration of LCC21 again through the kernel: {sum(fine)} of {len(names)} files pass")
sys.exit(0 if all(fine) and len(whole) == len(WHOLE) else 1)
