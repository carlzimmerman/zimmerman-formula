#!/usr/bin/env python3
"""MWS2 runner: MWS1's own drivers executed read-only, from their committed files, with mws2_common standing in for
mws1_common and the stellar-shape hook installed (MWS2_CRITERIA.md section 3).

  python3 -B mws2_run.py <step> <tag>      step in tab, rows, kzd1; tag in mcm, N1, L1, L2, L1_MUTATE
Outputs: run/tab_<tag>.json/.out, run/<tag>/rows.json, kzd1_*, mwr1_run.* (MWS1's committed outputs are never written).
kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing.
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "2")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mws2_common as M          # noqa: E402

step, tag = sys.argv[1], sys.argv[2]
SCRIPT = {"tab": "mws1_tab.py", "rows": "mws1_rows.py", "kzd1": "mws1_kzd1.py", "wide": "mws1_mwr1_wide.py"}[step]
M.set_tag(tag)
sys.modules["mws1_common"] = M
for k in ("MWS1_MUTATE", "CFG553_MUTATE", "CFG532_MUTATE", "KAP1_MUTATE", "MWB1_MUTATE", "LFL1_MUTATE"):
    os.environ.pop(k, None)
M.install()
src = M._open(os.path.join(M.MWS1, SCRIPT)).read()
sys.argv = [SCRIPT, tag]
print(f"MWS2 {step} {tag}: shape {M.SHAPE[tag]}, census {M.CENSUS[tag][0]:.4e} +- {M.CENSUS[tag][1]:.4e}", flush=True)
code = 0
try:
    exec(compile(src, f"{SCRIPT}[MWS2]", "exec"), {"__file__": os.path.join(HERE, SCRIPT), "__name__": "__main__"})
except SystemExit as e:
    code = e.code or 0
print(f"MWS2 {step} {tag}: patched reads {M.PATCH_LOG}; lian norm {M._CACHE.get('norm')}; exit {code}", flush=True)
sys.exit(code)
