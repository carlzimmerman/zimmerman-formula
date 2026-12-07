#!/usr/bin/env python3
"""MWC1 runner: MWS1's committed drivers executed read-only with mwc1_common standing in for mws1_common and the stellar
density hook installed (MWC1_CRITERIA.md section 3).

  python3 -B mwc1_run.py tab <tag>     CFG553's sealed prediction script on the census -> run/tab_<tag>.json
  python3 -B mwc1_run.py g12 <tag>     mws1_rows.py up to (not including) its KDR4 block: K6 + G12 (MWB1 + LFL1)
                                       -> run/out/<tag>/rows.json, rows.out
kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing.
"""
import json, os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "2")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mwc1_common as M          # noqa: E402

step, tag = sys.argv[1], sys.argv[2]
M.set_tag(tag)
sys.modules["mws1_common"] = M
for k in ("MWS1_MUTATE", "CFG553_MUTATE", "CFG532_MUTATE", "KAP1_MUTATE", "MWB1_MUTATE", "LFL1_MUTATE"):
    os.environ.pop(k, None)
M.install()
if step == "tab":
    src = M._open(os.path.join(M.MWS1, "mws1_tab.py")).read()
    fake = os.path.join(HERE, "mws1_tab.py")
elif step == "g12":
    src = M._open(os.path.join(M.MWS1, "mws1_rows.py")).read()
    cut = "# ------------------------------------------------------------------ KDR4"
    assert src.count(cut) == 1
    src = src[:src.index(cut)] + (
        "json.dump(OUT, open(os.path.join(OD, 'rows.json'), 'w'), indent=1, default=float)\n"
        "open(os.path.join(OD, 'rows.out'), 'w').write('\\n'.join(LOG) + '\\n')\n"
        "sys.exit(0 if ok6 else 1)\n")
    fake = os.path.join(HERE, "mws1_rows.py")
else:
    raise SystemExit(f"unknown step {step}")
sys.argv = [os.path.basename(fake), tag]
print(f"MWC1 {step} {tag}: spec {json.dumps(M.SPEC[tag])}, census {M.CENSUS[tag][0]:.4e} +- {M.CENSUS[tag][1]:.4e}", flush=True)
code = 0
try:
    exec(compile(src, f"{os.path.basename(fake)}[MWC1]", "exec"), {"__file__": fake, "__name__": "__main__"})
except SystemExit as e:
    code = e.code or 0
print(f"MWC1 {step} {tag}: patched reads {M.PATCH_LOG}; norm {M._CACHE.get('norm')}; Mg_shape {M._CACHE.get('Mg_shape')}; exit {code}", flush=True)
sys.exit(code)
