#!/usr/bin/env python3
"""C2: merge OFF reproduces the published first crossing.

Twin: must FAIL on content.  Control: must pass.
Part of QW5_FORMATION_ENERGY; information only; adopts nothing.
"""
import sys, os
_here = os.path.dirname(os.path.abspath(__file__))
_lane = _here
while _lane != os.path.dirname(_lane) and not os.path.basename(_lane).startswith("QW5_FORMATION_ENERGY"):
    _lane = os.path.dirname(_lane)
sys.path.insert(0, _lane)
import qw5_fe_twins as T
import qw5_fe_core as qc

def main():
    b = qc.load_benchmark()
    ok = True
    for foot in ("canonical", "alt"):
        e, st = qc.run_engine(b, qc.frozen_cfg(foot), tau_end=T.PUB_FIRST_CROSS[foot] + 0.2,
                              wall_cap=200.0, step_cap=20000, force="cic")
        fc = e.crossings[0]["tau"] if e.crossings else None
        good = fc is not None and abs(fc - T.PUB_FIRST_CROSS[foot]) <= 1e-3
        print("C2 null %-9s: first crossing %.6f vs published %.6f -> %s"
              % (foot, fc if fc else float("nan"), T.PUB_FIRST_CROSS[foot],
                 "PASS" if good else "FAIL"))
        ok = ok and good
    print("RESULT:", "PASS" if ok else "FAIL")
    raise SystemExit(0 if ok else 1)

if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.
