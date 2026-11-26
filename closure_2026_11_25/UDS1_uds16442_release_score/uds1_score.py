#!/usr/bin/env python3
"""UDS1: run the AC1 scoring harness (frozen 57d3ac6b64, addenda G1, G2) on the UDS16442 spw27 cutout, with only the
target constants of FROZEN_CRITERIA.md section 2 replaced. Each replacement must match exactly once.
    python3 -B uds1_score.py --cube CUT.fits --output-dir OUT [--mutate]
kappa = 1/2 FITTED; one disc excludes no model; not theory closed."""
import hashlib, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
AC1 = os.path.join(ROOT, "rebuild_2026_10_22", "AC1_alma_condor_predictions", "ac1_score.py")
SEAL = os.path.join(HERE, "SEAL.md")
crit = hashlib.sha256(open(os.path.join(HERE, "FROZEN_CRITERIA.md"), "rb").read()).hexdigest()
if not os.path.exists(SEAL) or crit not in open(SEAL).read():
    raise SystemExit("FROZEN_CRITERIA.md is not sealed (or changed since SEAL.md): refusing to read data")
REPL = [
    ('RA, DEC, Z = PR["PC"][0], PR["PC"][1], PR["ZB"]', 'RA, DEC, Z = 34.336700000006104, -5.221070000003198, 2.217'),
    ('F_PUB, eF_PUB = 0.79, 0.08; Q_T = 0.55; RE_G = 1.56;', 'F_PUB, eF_PUB = 0.70, 0.08; Q_T = 0.50; RE_G = 1.33;'),
    ('SHAPES = {"S1": 1.37, "S2": 0.383 * KPA}; LMS = (11.31, 11.35);', 'SHAPES = {"S1": 0.85, "S2": 0.508 * KPA}; LMS = (11.22,);'),
    ('for k in ("lgM*11.31|S1", "lgM*11.31|S2"):', 'for k in ("lgM*11.22|S1", "lgM*11.22|S2"):'),
]
src = open(AC1).read()
print("AC1 source sha256", hashlib.sha256(src.encode()).hexdigest()[:16], "| UDS1 criteria sha256", crit[:16])
for a, b in REPL:
    n = src.count(a)
    assert n == 1, f"replacement matched {n} times: {a}"
    src = src.replace(a, b)
sys.argv = [AC1] + sys.argv[1:]
sys.path.insert(0, os.path.dirname(AC1))
g = {"__file__": AC1, "__name__": "__main__"}
exec(compile(src, "ac1_score.py (UDS1 target constants)", "exec"), g)
