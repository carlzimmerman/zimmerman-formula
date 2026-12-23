#!/usr/bin/env python3
"""Compile the whole proof from the files of this archive, with nothing but Lean and Mathlib.

  python3 build_archive.py PROJECT [JOBS]

PROJECT is any Lake project with Mathlib built (Lean v4.34.0-rc2, Mathlib at the same tag; see lean_2026/lean-toolchain and lake-manifest.json).
Only PROJECT's packages are used, never its own modules. Run it from the unpacked archive (this file sits in FEXN/FEXN_one_field_note).
Accepts only if every file compiles, no axiom beyond Lean's three appears, there is no sorry, and FEX6_MUTATE.lean is refused four times."""
import concurrent.futures as cf, os, re, subprocess, sys, tempfile
if len(sys.argv) < 2: sys.exit(__doc__)
top = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")); proj = os.path.abspath(sys.argv[1]); jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 3
roots = [os.path.join(top, d) for d in ("lean_2026", "gravity", "FEX1_field_everywhere", "FEX5_field_smooth", "FEX6_every_shape")]
src = {}
for r in roots:
    for d, _, fs in os.walk(r):
        for f in fs:
            if f.endswith(".lean"): src[os.path.relpath(os.path.join(d, f), r)[:-5].replace(os.sep, ".")] = (r, os.path.join(d, f))
imports = lambda m: re.findall(r"^import (\S+)", open(src[m][1]).read(), re.M)
want, todo = set(), ["FEX6_Review", "FEX6_twins", "FEX6_Main", "FEX2_Physical", "FEX4_Smooth", "FEX5_Main"]
while todo:
    m = todo.pop()
    if m in want or m not in src: continue
    want.add(m); todo += imports(m)
# the side theorems the note names that the main chain does not import
extra = [m for m in ("FEX5_Sharp", "FEX5_Review", "FEX4_Round") if m in src]; todo = list(extra)
while todo:
    m = todo.pop()
    if m in want or m not in src: continue
    want.add(m); todo += imports(m)
env = lambda k: subprocess.run(["lake", "env", "printenv", k], cwd=proj, capture_output=True, text=True).stdout.strip()
lean = subprocess.run(["lake", "env", "which", "lean"], cwd=proj, capture_output=True, text=True).stdout.strip(); out = tempfile.mkdtemp()
pk = [os.path.normpath(os.path.join(proj, p)) for p in env("LEAN_PATH").split(":") if p]; pk = [p for p in pk if "/packages/" in p + "/"]
e = {**os.environ, "LEAN_PATH": ":".join([out] + pk), "LEAN_NUM_THREADS": "2"}
def one(m):
    r, p = src[m]; o = os.path.join(out, *m.split(".")) + ".olean"; os.makedirs(os.path.dirname(o), exist_ok=True)
    q = subprocess.run([lean, "-R", r, "-o", o, p], env=e, capture_output=True, text=True); return m, q.returncode, q.stdout + q.stderr
done, log, bad = set(), {}, []
with cf.ThreadPoolExecutor(jobs) as ex:
    run = {}
    while len(done) < len(want) and not bad:
        for m in sorted(want - done - set(run)):
            if all(i in done for i in imports(m) if i in want): run[m] = ex.submit(one, m)
        for f in cf.as_completed([run[m] for m in run if m not in done]):
            m, c, t = f.result(); done.add(m); log[m] = t
            if c: bad.append(m); print(m, "exit", c, t[:600])
            break
text = "\n".join(log.values()); odd = [l for l in text.split("\n") if "depends on axioms" in l and "[propext, Classical.choice, Quot.sound]" not in l and not re.search(r"axioms: \[(propext|Quot\.sound|Classical\.choice)(, (propext|Quot\.sound|Classical\.choice))*\]", l)]
mu = one("FEX6_MUTATE"); refused = mu[2].count("error: Type mismatch")
print(f"{len(done)} files compiled from the archive, {len(bad)} failed; {text.count('depends on axioms')} theorems listed, {len(odd)} with other axioms; sorry: {'sorry' in text}; altered statements refused: {refused} of 4")
ok = not bad and not odd and "sorry" not in text and refused == 4; print("ACCEPTED" if ok else "NOT ACCEPTED"); sys.exit(0 if ok else 1)
