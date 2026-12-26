#!/usr/bin/env python3
"""Compiles the Lean files of the paper CIRN from source into a new empty folder and judges them. python3 -I build.py [folder with the Lean packages]  -> build.out; exit 0 only if all is as it should be.
Needs elan and a built Mathlib at the pin of fable_independent_2026/lean_2026 (Lean v4.34.0-rc2). Reads that folder, writes nothing into it. Files that do not need each other are compiled side by side."""
import os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor as TP
from pathlib import Path
here = Path(__file__).resolve().parent; kit = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else (here / "../../../fable_independent_2026/lean_2026").resolve()
lean = subprocess.run(["elan", "which", "lean"], cwd=kit, capture_output=True, text=True, check=True).stdout.strip(); libs = sorted(str(p) for p in kit.glob(".lake/packages/*/.lake/build/lib/lean")); top = Path(tempfile.mkdtemp()); out = []
def say(s): print(s); out.append(s)
def text(n): return (here / (n + ".lean")).read_text()
def go(n):
    r = subprocess.run([lean, "-R", str(here), "-o", str(top / (n + ".olean")), str(here / (n + ".lean"))], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env={**os.environ, "LEAN_PATH": ":".join([str(top)] + libs), "LEAN_NUM_THREADS": "2"}); return r.returncode, r.stdout
got = {}; true = ("CIRN_Disc", "CIRN_Motion", "CIRN_Normal", "CIRN_Paper")
for step in (("CIRN_Disc", "CIRN_Paper"), ("CIRN_Motion", "CIRN_Normal"), ("CIRN_False", "CIRN_MUTATE"), ("CIRN_Main",)):
    with TP(2) as p: got.update(zip(step, p.map(go, step)))
shutil.rmtree(top); ok = True
for n in true + ("CIRN_False", "CIRN_Main"):
    c, t = got[n]; bad = "sorry" in t or "error" in t or re.search(r"\b(sorry|admit|axiom|native_decide|unsafe|implemented_by|extern)\b", re.sub(r"#print axioms", "", text(n))); say(f"{n}: exit {c}, " + ("no error, no hole" if not bad else "PROBLEM")); ok &= c == 0 and not bad
named = [t for n in true + ("CIRN_False",) for t in re.findall(r"^theorem (\w+)", text(n), re.M)]; pr = re.findall(r"'CIRN\.(\w+)' depends on axioms: \[([^\]]*)\]", re.sub(r"\n\s+", " ", got["CIRN_Main"][1])); std = "propext, Classical.choice, Quot.sound"
say(f"theorems printed {len(pr)} of {len(named)}, on the three standard axioms alone {sum(a == std for _, a in pr)}; false versions proved false {sum(n.startswith('false_') for n, _ in pr)}"); ok &= [n for n, _ in pr] == named and all(a == std for _, a in pr)
m = {i + 1 for i, l in enumerate(text("CIRN_MUTATE").split("\n")) if l.startswith("theorem ")}; e = [int(x) for x in re.findall(r"CIRN_MUTATE\.lean:(\d+):\d+: error", got["CIRN_MUTATE"][1])]; say(f"altered statements offered to the proofs {len(m)}, refused {len(m & set(e))}, exit {got['CIRN_MUTATE'][0]}"); ok &= sorted(m) == sorted(e) and got["CIRN_MUTATE"][0] == 1
say("ACCEPTED" if ok else "NOT ACCEPTED"); (here / "build.out").write_text("\n".join(out) + "\n"); sys.exit(0 if ok else 1)
