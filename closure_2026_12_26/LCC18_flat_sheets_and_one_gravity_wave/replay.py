"""LCC18, a second look at the compiled files. 1. The theorems that were proved beside the frozen text, which build.py compiles but does not judge: on which axioms each rests, asked of Lean. 2. Every declaration of the LCC18 files goes once more through Lean's separate checker (leanchecker), one file at a time.
Usage: python3 -I replay.py [folder with the compiled files of LCC1 to LCC18] [folder with Lean packages] [files at a time, 1]
The compiled files come from the same sources as build.py's; that program deletes its own when it ends. Only LCC18's own files are looked at again, not those it rests on.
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
BESIDE = ["LCC18.grows_free", "LCC18.never_turns", "LCC18.lcc15_again", "LCC18.parting_even", "LCC18.tied"]
names = sorted(p.stem for p in HERE.glob("LCC18_*.lean") if p.stem != "LCC18_MUTATE")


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
    f = Path(d) / "beside.lean"
    f.write_text("import LCC18_More\nimport LCC18_Grows\n" + "".join(f"#print axioms {n}\n" for n in BESIDE))
    r = subprocess.run([str(checker.parent / "lean"), str(f)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env={**os.environ, "LEAN_PATH": ":".join([str(made)] + libs), "LEAN_NUM_THREADS": "2"})
told = re.sub(r",\n\s*", ", ", r.stdout)
beside = [n for n in BESIDE if f"'{n}' depends on axioms: [propext, Classical.choice, Quot.sound]" in told]
print(f"beside the frozen text: {len(beside)} of {len(BESIDE)} theorems ({', '.join(n.split('.')[-1] for n in BESIDE)}) on the three standard axioms alone{'' if len(beside) == len(BESIDE) else ' NOT ALL: ' + told[-600:]}", flush=True)
with ThreadPoolExecutor(jobs) as pool:
    fine = list(pool.map(look, names))
print(f"leanchecker, every declaration of LCC18 again through the kernel: {sum(fine)} of {len(names)} files pass")
sys.exit(0 if all(fine) and len(beside) == len(BESIDE) else 1)
