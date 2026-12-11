#!/usr/bin/env python3
"""DRV1 addendum A10: rerun HLZ1's graded stages with the variational solver (FROZEN_CRITERIA_A10.md section 1).
HLZ1's hlz1_run.py is executed unchanged except: HERE / WORK point to a10_rerun/ (separate outputs; HLZ1's files are
read-only) and hlz1_core.solve_aqual is replaced by drv1_a10_var.solve_aqual_var. Every solve's V1 record is
appended to a10_rerun/v1_log.jsonl.
    OMP_NUM_THREADS=1 nice -n 15 python3 drv1_a10_rerun.py <sparc|hud|agc|mw>"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
HLZ = os.path.abspath(os.path.join(HERE, "..", "HLZ1_helmholtz_curl_term"))
OUT = os.path.join(HERE, "a10_rerun")
sys.path.insert(0, HLZ); sys.path.insert(0, HERE)
import hlz1_core as C  # noqa: E402
import drv1_a10_var as V  # noqa: E402
os.makedirs(os.path.join(OUT, "work"), exist_ok=True)
V.LOG["path"] = os.path.join(OUT, "v1_log.jsonl")
C.solve_aqual = V.solve_aqual_var
src = open(os.path.join(HLZ, "hlz1_run.py")).read()
old = 'HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))'
assert old in src
src = src.replace(old, f"HERE = {OUT!r}; REPO = {os.path.abspath(os.path.join(HERE, '..', '..'))!r}")
src = src.replace("import hlz1_core as C  # noqa: E402", "C = sys.modules['hlz1_core']")
ns = {"__name__": "__main__", "__file__": os.path.join(OUT, "hlz1_run.py")}
exec(compile(src, "hlz1_run.py(A10 variational)", "exec"), ns)
