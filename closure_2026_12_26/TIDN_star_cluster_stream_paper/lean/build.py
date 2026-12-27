#!/usr/bin/env python3
"""Compiles the Lean files of the paper TIDN from source into a new empty folder and judges them. python3 -I build.py [folder with the Lean packages]  -> build.out; exit 0 only if all is as it should be.
Needs elan and a built Mathlib at the pin of fable_independent_2026/lean_2026 (Lean v4.34.0-rc2). Reads that folder, writes nothing into it. Files that do not need each other are compiled side by side.
Asked for: no error, no hole (sorry), no axiom beside Lean's three standard ones, every theorem printed; every altered statement refused because it does not match (not for want of time or for a wrong count of arguments);
and the same lines with the right words put back pass. It takes the old build.out away first, and prints Lean's version and the checksum of every file."""
import hashlib, os, re, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor as TP
from pathlib import Path
here = Path(__file__).resolve().parent; (here / "build.out").unlink(missing_ok=True); kit = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else (here / "../../../fable_independent_2026/lean_2026").resolve()
lean = subprocess.run(["elan", "which", "lean"], cwd=kit, capture_output=True, text=True, check=True).stdout.strip(); libs = sorted(str(p) for p in kit.glob(".lake/packages/*/.lake/build/lib/lean")); top = Path(tempfile.mkdtemp()); out = []
def say(s): print(s); out.append(s)
def go(n):
    r = subprocess.run([lean, "-R", str(here), "-o", str(top / (n + ".olean")), str(here / (n + ".lean"))], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env={**os.environ, "LEAN_PATH": ":".join([str(top)] + libs), "LEAN_NUM_THREADS": "2"}); return r.returncode, r.stdout
say(subprocess.run([lean, "--version"], capture_output=True, text=True, check=True).stdout.strip()); got = {}; TRUE = ("TIDN_Tide", "TIDN_Law", "TIDN_Seen", "TIDN_Shape", "TIDN_Mond")
for step in (("TIDN_Tide", "TIDN_Shape", "TIDN_Mond"), ("TIDN_Law", "TIDN_Seen"), ("TIDN_False", "TIDN_MUTATE", "TIDN_CONTROL"), ("TIDN_Main",)):
    with TP(3) as p: got.update(zip(step, p.map(go, step)))
ok = True; text = {n: (here / (n + ".lean")).read_text() for n in TRUE + ("TIDN_False", "TIDN_Main", "TIDN_MUTATE", "TIDN_CONTROL")}
for n in TRUE + ("TIDN_False", "TIDN_CONTROL", "TIDN_Main"):
    c, t = got[n]; bad = "sorry" in t or "error" in t or re.search(r"\b(sorry|axiom|native_decide|set_option)\b", re.sub(r"#print axioms", "", text[n])); say(f"{n}: exit {c}, " + ("no error, no hole" if not bad else "PROBLEM")); ok &= c == 0 and not bad
named = {t for n in TRUE + ("TIDN_False",) for t in re.findall(r"^theorem ([\w.']+)", text[n], re.M)}; pr = re.findall(r"'TIDN\.([\w.']+)' depends on axioms: \[([^\]]*)\]", re.sub(r"\n\s+", " ", got["TIDN_Main"][1])); std = {"propext", "Classical.choice", "Quot.sound"}
say(f"statements proved {len(pr)}, on Lean's three standard axioms alone {sum(set(a.split(', ')) <= std for _, a in pr)}; of these, false versions proved false {sum(n.startswith('false_') for n, _ in pr)}")
ok &= len(pr) == len(re.findall("#print axioms", text["TIDN_Main"])) and all(set(a.split(", ")) <= std for _, a in pr) and {n for n, _ in pr} == named and len(named) == len(pr)
src = text["TIDN_MUTATE"].split("\n"); m = {i + 1 for i, l in enumerate(src) if l.startswith("theorem ")}; e = {int(a): b for a, b in re.findall(r"TIDN_MUTATE\.lean:(\d+):\d+: error: ([^\n]*)", got["TIDN_MUTATE"][1])}; fit = {k for k, v in e.items() if "mismatch" in v.lower() and "timeout" not in v.lower()}
say(f"altered statements offered to the proofs {len(m)}, refused {len(m & set(e))}, all because the two do not match: {'yes' if fit == m else 'NO'}, exit {got['TIDN_MUTATE'][0]}; the same lines with the right words put back {len(re.findall('^theorem ', text['TIDN_CONTROL'], re.M))}, exit {got['TIDN_CONTROL'][0]}")
ok &= m == set(e) == fit and got["TIDN_MUTATE"][0] == 1 and len(re.findall("^theorem ", text["TIDN_CONTROL"], re.M)) == len(m)
[say(f"sha256 {hashlib.sha256((here / (n + '.lean')).read_bytes()).hexdigest()}  {n}.lean") for n in sorted(text)]
say("ACCEPTED" if ok else "NOT ACCEPTED"); (here / "build.out").write_text("\n".join(out) + "\n"); sys.exit(0 if ok else 1)
