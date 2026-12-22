#!/usr/bin/env python3
"""MSS2, also run (FROZEN_CRITERIA.md): CLF4's step B, unedited, on the repaired speeds and lens sums, in a copy outside its folder. Its own law's average is the old one (R5 is not in it). python3 -W ignore -B mss2_clf4.py -> repaired/clf4_fall.out, .json. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, glob, shutil, subprocess; sys.dont_write_bytecode = True; from concurrent.futures import ThreadPoolExecutor; from mss2_build import REPO, SR, C22, HERE, M2
a, b = os.path.join(REPO, C22, "CLF4_moving_galaxy"), os.path.join(SR, C22, "CLF4_moving_galaxy"); sc = os.path.join(M2, "clf4"); os.makedirs(sc, exist_ok=True)
if os.path.islink(b): os.unlink(b)          # a link this lane's build made; the folder it points to is not touched
os.makedirs(b, exist_ok=True); [shutil.copy(f, b) for f in glob.glob(os.path.join(a, "*")) if os.path.isfile(f) and not os.path.basename(f).startswith(("clf4_fall.o", "clf4_fall.j"))]
def go(x): r = subprocess.run([sys.executable, "-W", "ignore", "-B", "clf4_fall.py", *x.split()], cwd=b, env=dict(os.environ, CLF4_SCRATCH=sc), capture_output=True, text=True); assert r.returncode == 0, (x, r.stderr[-600:]); print(x, "ok", flush=True)
with ThreadPoolExecutor(4) as ex: list(ex.map(go, [f"speeds {q} {k}" for k in ("main", "single", "pairs") for q in ("red", "blue")])); list(ex.map(go, [f"need {f} {q}" for f in ("canonical", "alt") for q in ("red", "blue")]))
go("grade"); os.makedirs(os.path.join(HERE, "repaired"), exist_ok=True); [shutil.copy(os.path.join(b, f), os.path.join(HERE, "repaired")) for f in ("clf4_fall.out", "clf4_fall.json")]
