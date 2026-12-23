#!/usr/bin/env python3
"""OPR3: compile from source, into a folder given as argument 1, every module the S14b checklist rests on (and what
those modules import from the repository), one Lean process at a time. Mathlib is taken as built. Writes
compile_record.txt beside this file. Nothing in the shared project is changed."""
import os, re, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.dirname(os.path.dirname(H)); BD = os.path.abspath(sys.argv[1])
P = R + "/fable_independent_2026/lean_2026"
ROOTS = [H, R + "/closure_2026_12_11/SPINE4_lean_foundations/S14b", R + "/deepseek_push/AGENTS_2026_12_10/SPINE3",
         R + "/qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE", R + "/qwen_4_push/AGENTS_2026_12_12/QW8_LEAN_S14B", P]
WANT = """ELV1.Galaxy5 ELV1.Energy4 ELV1.Morawetz4 ELV1.Witness6 ELV1.Grow7 ELV1.Hext7 ELV1.Host7 ELV1.NoGo5 DRV1.Health DRV1.Scalar DRV1.G8bChain
SOB1.Torus HLT1 Representation Medium ShellChain PolarGap EuclideanRay S14bT_Space S14bT_Close S14bT_Trace S14bT_Witness
QW8Tr_Trace QW8Tr_TraceW QW8Tr_Nonzero""".split()
if len(sys.argv) > 2: WANT = sys.argv[2:]
def find(m):
    for r in ROOTS:
        f = r + "/" + m.replace(".", "/") + ".lean"
        if os.path.exists(f): return r, f
order, seen = [], set()
def visit(m):
    if m in seen: return
    seen.add(m); s = find(m)
    if not s: return
    for i in re.findall(r"^(?:public )?import (\S+)", open(s[1]).read(), re.M): visit(i)
    order.append((m, *s))
for m in WANT:
    if not find(m): print("no source for", m)
    visit(m)
env = dict(os.environ); run = lambda c: subprocess.run(c, cwd=P, capture_output=True, text=True).stdout.strip()
env["LEAN_PATH"] = BD + ":" + run(["lake", "env", "printenv", "LEAN_PATH"]); env["LEAN_NUM_THREADS"] = "2"
lean = run(["lake", "env", "which", "lean"]); out = open(H + "/compile_record.txt", "a" if len(sys.argv) > 2 else "w"); bad = 0
for m, r, f in order:
    o = BD + "/" + m.replace(".", "/") + ".olean"
    if os.path.exists(o): continue
    os.makedirs(os.path.dirname(o), exist_ok=True)
    p = subprocess.run([lean, "-R", r, "-o", o, f], cwd=P, env=env, capture_output=True, text=True)
    t = p.stdout + p.stderr; e = t.count("error"); s = t.count("sorry"); bad += p.returncode != 0
    out.write(f"{m}  exit {p.returncode}  errors {e}  sorry {s}  {os.path.relpath(f, R)}\n"); out.flush()
    if p.returncode: out.write(t[:600].replace(R + "/", "") + "\n")
out.write(f"modules {len(order)}, failed {bad}\n"); print("modules", len(order), "failed", bad)
