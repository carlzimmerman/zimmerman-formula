#!/usr/bin/env python3
"""TW1: the comoving weight X' dlambda is replaced by dlambda.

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
    r = T.volume_form_twin(b)
    print("TW1 volume-form twin: X' kept rel err %.3e ; X' dropped rel err %.3e"
          % (r["err_right"], r["err_mutant"]))
    ok = (r["err_mutant"] > 1e-2 and r["err_mutant"] >= 20.0 * r["err_right"])
    print("RESULT:", "FAILED AS REQUIRED" if ok else "PASSED (criteria wrong?)")
    raise SystemExit(0 if ok else 1)

if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.
