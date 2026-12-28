#!/usr/bin/env python3
"""Compiles the Lean files of GFL2N and judges them.  python3 -I build.py [folder with the Lean packages]  -> build.out; exit 0 only if all is as it should be.
Needs elan and a built Mathlib at the pin of fable_independent_2026/lean_2026. Writes nothing there.
Asked for: GFL2N.lean exits 0 with no error and no hole, every theorem's axioms printed and only Lean's three standard ones;
GFL2N_MUTATE.lean (made by make_mutate.py, the same again) exits 1 with an error inside every theorem. Prints Lean's version and checksums."""
import hashlib, os, re, subprocess, sys, tempfile
from pathlib import Path
here = Path(__file__).resolve().parent; (here / "build.out").unlink(missing_ok=True); kit = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else (here / "../../../fable_independent_2026/lean_2026").resolve()
lean = subprocess.run(["elan", "which", "lean"], cwd=kit, capture_output=True, text=True, check=True).stdout.strip(); libs = sorted(str(p) for p in kit.glob(".lake/packages/*/.lake/build/lib/lean")); out = []
def say(x): print(x); out.append(x)
def go(n): r = subprocess.run([lean, str(here / (n + ".lean"))], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, cwd=tempfile.mkdtemp(), env={**os.environ, "LEAN_PATH": ":".join(libs), "LEAN_NUM_THREADS": "2"}); return r.returncode, r.stdout
say(subprocess.run([lean, "--version"], capture_output=True, text=True, check=True).stdout.strip())
before = (here / "GFL2N_MUTATE.lean").read_bytes(); subprocess.run([sys.executable, "-I", str(here / "make_mutate.py")], check=True, capture_output=True); ok = (here / "GFL2N_MUTATE.lean").read_bytes() == before
say("GFL2N_MUTATE.lean made again from GFL2N.lean: " + ("the same" if ok else "DIFFERENT"))
src = (here / "GFL2N.lean").read_text(); c, t = go("GFL2N"); bad = "error" in t or "sorry" in t or re.search(r"\b(sorry|axiom|native_decide|set_option)\b", src.replace("#print axioms", ""))
names = re.findall(r"^theorem (\w+)", src, re.M); ax = dict(re.findall(r"'GFL2N\.(\w+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms())", t.replace("\n  ", " ")) and [(a, b) for a, b, _ in re.findall(r"'GFL2N\.(\w+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms())", t)])
std = {"propext", "Classical.choice", "Quot.sound"}; good = [n for n in names if n in ax and set(filter(None, ax[n].split(", "))) <= std]
say(f"GFL2N.lean: exit {c}, {'no error, no hole' if not bad else 'PROBLEM'}; theorems {len(names)}, on Lean's standard axioms alone {len(good)}"); ok &= c == 0 and not bad and len(good) == len(names)
msrc = (here / "GFL2N_MUTATE.lean").read_text().split("\n"); c2, t2 = go("GFL2N_MUTATE"); starts = [i + 1 for i, l in enumerate(msrc) if l.startswith("theorem ")]; ends = starts[1:] + [len(msrc) + 1]
err = [int(x) for x in re.findall(r"GFL2N_MUTATE\.lean:(\d+):\d+: error", t2)]; hit = sum(any(a <= e < b for e in err) for a, b in zip(starts, ends))
say(f"GFL2N_MUTATE.lean: exit {c2}; altered theorems {len(starts)}, refused {hit}"); ok &= c2 == 1 and hit == len(starts) == len(names)
[say(f"sha256 {hashlib.sha256((here / n).read_bytes()).hexdigest()}  {n}") for n in ("GFL2N.lean", "GFL2N_MUTATE.lean", "make_mutate.py")]
say("Certifies mathematics and the arithmetic of the words from the numbers of the grade outputs; not the runs, not the physics, no measurement.")
say("ACCEPTED" if ok else "NOT ACCEPTED"); (here / "build.out").write_text("\n".join(out) + "\n"); sys.exit(0 if ok else 1)
