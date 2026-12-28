#!/usr/bin/env python3
"""Compiles the Lean files of the paper GFL2N from source into a new empty folder and judges them. python3 -I build.py [folder with the Lean packages]  -> build.out; exit 0 only if all is as it should be.
Needs elan and a built Mathlib at the pin of fable_independent_2026/lean_2026 (Lean v4.34.0-rc2). Reads that folder, writes nothing into it. Files that do not need each other are compiled side by side."""
import hashlib, os, re, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor as TP
from pathlib import Path
here = Path(__file__).resolve().parent; kit = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else (here / "../../../fable_independent_2026/lean_2026").resolve()
lean = subprocess.run(["elan", "which", "lean"], cwd=kit, capture_output=True, text=True, check=True).stdout.strip(); libs = sorted(str(p) for p in kit.glob(".lake/packages/*/.lake/build/lib/lean")); top = Path(tempfile.mkdtemp()); out = []
def say(s): print(s); out.append(s)
def go(n):
    r = subprocess.run([lean, "-R", str(here), "-o", str(top / (n + ".olean")), str(here / (n + ".lean"))], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env={**os.environ, "LEAN_PATH": ":".join([str(top)] + libs), "LEAN_NUM_THREADS": "2"}); return r.returncode, r.stdout
got = {}
for step in (("GFL2N_Paper",), ("GFL2N_False", "GFL2N_MUTATE"), ("GFL2N_Main",)):
    with TP(2) as p: got.update(zip(step, p.map(go, step)))
ok = True
for n in ("GFL2N_Paper", "GFL2N_False", "GFL2N_Main"):
    c, t = got[n]; bad = "sorry" in t or "error" in t or re.search(r"\b(sorry|axiom|native_decide)\b", re.sub(r"#print axioms", "", (here / (n + ".lean")).read_text())); say(f"{n}: exit {c}, " + ("no error, no hole" if not bad else "PROBLEM")); ok &= c == 0 and not bad
named = {t for n in ("GFL2N_Paper", "GFL2N_False") for t in re.findall(r"^theorem (\w+)", (here / (n + ".lean")).read_text(), re.M)}; pr = re.findall(r"'GFL2N\.(\w+)' depends on axioms: \[([^\]]*)\]", re.sub(r"\n\s+", " ", got["GFL2N_Main"][1]))
say(f"theorems printed {len(pr)}, on the three standard axioms alone {sum(a == 'propext, Classical.choice, Quot.sound' for _, a in pr)}; false versions proved false {sum(n.startswith('false_') for n, _ in pr)}"); ok &= len(pr) == len(re.findall("#print axioms", (here / "GFL2N_Main.lean").read_text())) and all(a == "propext, Classical.choice, Quot.sound" for _, a in pr) and {n for n, _ in pr} <= named
src = (here / "GFL2N_MUTATE.lean").read_text().split("\n"); m = {i + 1 for i, l in enumerate(src) if l.startswith("theorem ")}; e = {int(x) for x in re.findall(r"GFL2N_MUTATE\.lean:(\d+):\d+: error", got["GFL2N_MUTATE"][1])}; say(f"altered statements offered to the proofs {len(m)}, refused {len(m & e)}, exit {got['GFL2N_MUTATE'][0]}"); ok &= m == e and got["GFL2N_MUTATE"][0] == 1
[say(f"sha256 {hashlib.sha256((here / (n + '.lean')).read_bytes()).hexdigest()}  {n}.lean") for n in ("GFL2N_Paper", "GFL2N_False", "GFL2N_Main", "GFL2N_MUTATE")]
say("ACCEPTED" if ok else "NOT ACCEPTED"); (here / "build.out").write_text("\n".join(out) + "\n"); sys.exit(0 if ok else 1)
