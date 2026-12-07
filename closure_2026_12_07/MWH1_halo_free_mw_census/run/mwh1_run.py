#!/usr/bin/env python3
"""MWH1 runner (MWH1_CRITERIA.md section 6): MWS1's committed drivers executed read-only through MWC1's stellar-density hook
(closure_2026_12_07/MWC1_milky_way_census_bracket/run/mwc1_common.py, imported read-only), on MWH1's own census tags.

  python3 -B mwh1_run.py tab  <tag>   CFG553's sealed prediction script on the census -> run/tab_<tag>.json
  python3 -B mwh1_run.py g12  <tag>   the same cut at its KDR4 block (G12 only; MWC1's own cut, used for the controls)
  python3 -B mwh1_run.py rows <tag>   mws1_rows.py up to (not including) its MWR1 block: K6, G12 (MWB1 + LFL1), KDR4,
                                      FTG1(iii) -> run/out/<tag>/rows.json, rows.out
Tags and their densities come from run/mwh1_inputs.json (built by mwh1_census.py). tab_mcm.json is MWC1's copy (K6 needs it).
kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing.
"""
import json, os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "2")
HERE = os.path.dirname(os.path.abspath(__file__))
MWC1 = os.path.abspath(os.path.join(HERE, "..", "..", "MWC1_milky_way_census_bracket", "run"))
sys.path.insert(0, MWC1)
import mwc1_common as M          # noqa: E402  (read-only import; its own table is replaced by MWH1's below)
sys.path.insert(0, HERE)
import mwh1_shapes               # noqa: E402,F401  (adds shape E to the hook, in memory)

IN = json.load(open(os.path.join(HERE, "mwh1_inputs.json")))["census"]
M.CENSUS = {k: (v["M"], v["err"]) for k, v in IN.items()}
M.SPEC = {k: v["spec"] for k, v in IN.items()}
M.HERE = M.HERE_RUN = HERE
step, tag = sys.argv[1], sys.argv[2]
M.set_tag(tag)
sys.modules["mws1_common"] = M
for k in ("MWS1_MUTATE", "CFG553_MUTATE", "CFG532_MUTATE", "KAP1_MUTATE", "MWB1_MUTATE", "LFL1_MUTATE"):
    os.environ.pop(k, None)
M.install()
if step == "tab":
    src = M._open(os.path.join(M.MWS1, "mws1_tab.py")).read()
    fake = os.path.join(HERE, "mws1_tab.py")
elif step in ("rows", "g12"):
    src = M._open(os.path.join(M.MWS1, "mws1_rows.py")).read()
    cut = "# ------------------------------------------------------------------ " + ("MWR1" if step == "rows" else "KDR4")
    assert src.count(cut) == 1
    src = src[:src.index(cut)] + (
        "json.dump(OUT, open(os.path.join(OD, 'rows.json'), 'w'), indent=1, default=float)\n"
        "open(os.path.join(OD, 'rows.out'), 'w').write('\\n'.join(LOG) + '\\n')\n"
        "sys.exit(0 if ok6 else 1)\n")
    fake = os.path.join(HERE, "mws1_rows.py")
else:
    raise SystemExit(f"unknown step {step}")
sys.argv = [os.path.basename(fake), tag]
print(f"MWH1 {step} {tag}: spec {json.dumps(M.SPEC[tag])}, census {M.CENSUS[tag][0]:.4e} +- {M.CENSUS[tag][1]:.4e}", flush=True)
code = 0
try:
    exec(compile(src, f"{os.path.basename(fake)}[MWH1]", "exec"), {"__file__": fake, "__name__": "__main__"})
except SystemExit as e:
    code = e.code or 0
print(f"MWH1 {step} {tag}: patched reads {M.PATCH_LOG}; norm {M._CACHE.get('norm')}; Mg_shape {M._CACHE.get('Mg_shape')}; exit {code}", flush=True)
sys.exit(code)
