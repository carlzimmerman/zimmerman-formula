#!/usr/bin/env python3
"""MWS1 row KZD1: kzd1_predict.py and kzd1_run.py executed read-only on a census (criteria section 3).
  python3 -B mws1_kzd1.py <tag>      tag in mcm, N1, N2, N3; outputs in run/<tag>/kzd1_*"""
import os, sys, io, contextlib
import mws1_common as M
tag = sys.argv[1]; OD = M.outdir(tag)
KZ = os.path.join(M.ROOT, "closure_2026_12_02", "KZD1_vertical_force_self_built")
DATA = os.path.abspath(os.path.join(M.ROOT, "..", "_external_data", "kzd1_dr4"))
# 1. predictions on the census
src = open(os.path.join(KZ, "kzd1_predict.py")).read()
src = M.sub(src, [
    ('assert "class Pred" in head and "def predict" in head',
     'assert "class Pred" in head and "def predict" in head\nassert head.count(%r) == 1\nhead = head.replace(%r, %r)' % (M.OLD_SLIST, M.OLD_SLIST, M.new_slist(tag)), 1),
    ('os.path.join(HERE, "kzd1_predictions.json")', repr(os.path.join(OD, "kzd1_predictions.json")), 2),
    ('os.path.join(HERE, "kzd1_predict.out")', repr(os.path.join(OD, "kzd1_predict.out")), 1),
    ('os.path.join(HERE, "PREDICTIONS_HASH.txt")', repr(os.path.join(OD, "PREDICTIONS_HASH.txt")), 1),
], mutate_skip=(0,))
try:
    exec(compile(src, "kzd1_predict[MWS1]", "exec"), {"__file__": os.path.join(KZ, "kzd1_predict.py"), "__name__": "__main__"})
except SystemExit as e:
    print(f"MWS1 {tag}: kzd1_predict exit {e.code} (K1 compares with McMillan's sealed values: it must pass at mcm only)")
# 2. the DR4 run with those predictions
src = open(os.path.join(KZ, "kzd1_run.py")).read()
src = M.sub(src, [
    ('PRED_SHA = open(os.path.join(HERE, "PREDICTIONS_HASH.txt"))', 'PRED_SHA = open(%r)' % os.path.join(OD, "PREDICTIONS_HASH.txt"), 1),
    ('PJ = os.path.join(HERE, "kzd1_predictions.json")', 'PJ = %r' % os.path.join(OD, "kzd1_predictions.json"), 1),
    ('os.path.join(HERE, f"kzd1_{a.release}.json")', 'os.path.join(%r, f"kzd1_{a.release}.json")' % OD, 1),
    ('os.path.join(HERE, f"kzd1_{a.release}.out")', 'os.path.join(%r, f"kzd1_{a.release}.out")' % OD, 1),
])
sys.argv = ["kzd1_run.py", "--release", "dr4", "--data", DATA]
with contextlib.redirect_stdout(io.StringIO()):
    try:
        exec(compile(src, "kzd1_run[MWS1]", "exec"), {"__file__": os.path.join(KZ, "kzd1_run.py"), "__name__": "__main__"})
    except SystemExit as e:
        pass
print(f"MWS1 {tag}: kzd1 done -> {OD}")
