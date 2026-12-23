#!/usr/bin/env python3
"""OPR3: finish the build that a reboot stopped. Compiles from source, into the folder given as argument 1, (a) every
record module with no "exit 0" line in compile_record.txt yet and (b) all of this lane's files; at most 4 Lean
processes. Modules of the shared Lean project (fable_independent_2026/lean_2026) are IMPORTED from its existing build,
which is only read; each is still compiled from source once, here or in the lines already in compile_record.txt.
Modules outside that project have no existing build, so they are always compiled again. Writes compile.txt (lane files with their
axioms) and adds to compile_record.txt."""
import os, re, subprocess, sys, threading
from concurrent.futures import ThreadPoolExecutor
H = os.path.dirname(os.path.abspath(__file__)); src = open(H + "/recompile_record.py").read()
R = os.path.dirname(os.path.dirname(H)); BD = os.path.abspath(sys.argv[1]); sys.argv = sys.argv[:1] + [BD]
exec(src[src.index("P = R +"):src.index("env = dict")])
LANE = ["OPR3_" + m for m in "Abstract Exists Medium Galaxy Twin Shell RecordAxioms".split()]
for m in LANE: visit(m)
rec = H + "/compile_record.txt"; done = set(re.findall(r"^(\S+)  exit 0", open(rec).read(), re.M))
B = P + "/.lake/build/lib/lean/"
stale = [m for m, r, f in order if r == P and not (os.path.exists(B + m.replace(".", "/") + ".olean")
         and os.path.getmtime(B + m.replace(".", "/") + ".olean") > os.path.getmtime(f))]
print("shared-build modules older than their source or missing:", stale or "none")
run = lambda c: subprocess.run(c, cwd=P, capture_output=True, text=True).stdout.strip()
env = dict(os.environ, LEAN_NUM_THREADS="2"); env["LEAN_PATH"] = BD + ":" + run(["lake", "env", "printenv", "LEAN_PATH"])
lean = run(["lake", "env", "which", "lean"]); os.makedirs(BD + "/_project", exist_ok=True)
todo = [(m, r, f) for m, r, f in order if not (m in done and (r == P or os.path.exists(f"{BD}/{m}.olean")))]
ev = {m: threading.Event() for m, r, f in todo if r != P}; res = {}; lock = threading.Lock(); slot = threading.Semaphore(int(os.environ.get('SLOTS', 4))); print("to compile:", len(todo), flush=True)
def job(t):
    m, r, f = t
    for i in re.findall(r"^(?:public )?import (\S+)", open(f).read(), re.M):
        if i in ev: ev[i].wait()
    o = BD + ("/_project/" if r == P else "/") + m + ".olean"
    with slot: p = subprocess.run(["nice", "-n", "10", lean, "-R", r, "-o", o, f], cwd=P, env=env, capture_output=True, text=True)
    t = (p.stdout + p.stderr).replace(R + "/", ""); res[m] = (p.returncode, t)
    if m in ev: ev[m].set()
    with lock:
        print(m, "exit", p.returncode, flush=True)
        if m not in LANE:
            with open(rec, "a") as g:
                g.write(f"{m}  exit {p.returncode}  errors {t.count('error')}  sorry {t.count('sorry')}  {os.path.relpath(f, R)}\n" + (t[:600] + "\n" if p.returncode else ""))
with ThreadPoolExecutor(len(todo)) as ex: list(ex.map(job, todo))   # each waits for its imports, then for a free slot
with open(H + "/compile.txt", "w") as g:
    for m in LANE: g.write(f"{m}.lean exit {res[m][0]}\n{res[m][1]}")
t = open(H + "/compile.txt").read(); ax = re.findall(r"depends on axioms: \[([^\]]*)\]", t)
bad = [m for m in res if res[m][0]]; odd = [a for a in ax if set(re.split(r",\s*", a)) - {"propext", "Classical.choice", "Quot.sound"}]
words = [m for m in LANE if re.search(r"\b(sorry|admit|native_decide)\b|^axiom", open(f"{H}/{m}.lean").read(), re.M)]
end = f"record modules {len(order) - len(LANE)}; lane files {len(LANE)}; failed {bad or 'none'}; axiom lists {len(ax)}, other than the three standard ones {odd or 'none'}; forbidden words in {words or 'none'}"
open(H + "/compile.txt", "a").write(end + "\n"); print(end, "\nEND")
