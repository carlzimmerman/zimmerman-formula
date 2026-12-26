"""LCC12: the two files added after the freeze (LCC12_Swirl, LCC12_Far), compiled on top of a finished run of build.py.
Usage: python3 -I added.py [folder with the compiled files of LCC1 to LCC12, `whole` in build.py's temporary folder] [folder with Lean packages]
Prints for each file: exit code, lines with sorry, and how many of its theorems rest on Lean's three standard axioms alone. (A new run of build.py compiles these two as well.)
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED; footings never pooled."""
import os, re, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
made, packs = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
version = (packs / "lean-toolchain").read_text().strip().split(":")[-1]
lean = Path.home() / ".elan/toolchains" / f"leanprover--lean4---{version}" / "bin/lean"
libs = [str(p) for p in sorted((packs / ".lake/packages").glob("*/.lake/build/lib/lean"))]
out = Path(tempfile.mkdtemp())
AX = "depends on axioms: [propext, Classical.choice, Quot.sound]"
WANT = {"LCC12_Swirl": 1, "LCC12_Far": 3}


def one(name):
    r = subprocess.run([str(lean), "-R", str(HERE), "-o", str(out / f"{name}.olean"), str(HERE / f"{name}.lean")], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                       env={**os.environ, "LEAN_PATH": ":".join([str(made)] + libs), "LEAN_NUM_THREADS": "2"})
    holes = r.stdout.count("sorry")
    lines = [l for l in re.sub(r",\n\s*", ", ", r.stdout).splitlines() if "axioms" in l]
    good = sum(l.endswith(AX) for l in lines)
    print(f"{name}: exit {r.returncode}, lines with sorry {holes}, theorems printed {len(lines)}, on the three standard axioms alone {good}\n" + "\n".join("  " + l for l in lines), flush=True)
    return r.returncode == 0 and holes == 0 and len(lines) == good == WANT[name]


with ThreadPoolExecutor(2) as pool:
    fine = list(pool.map(one, WANT))
print("ACCEPTED: 2 files" if all(fine) else "REJECTED")
sys.exit(0 if all(fine) else 1)
