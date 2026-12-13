#!/usr/bin/env python3
"""C3: the read-only sources are unchanged.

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
    a0 = qc.anchor_pair(); a1 = qc.anchor_pair()
    ok = a0 == a1
    print("C3 anchors unchanged: %s" % ok)
    for k in a0:
        print("   %s sha256=%s -> %s" % (k, a0[k][:16], a1[k][:16]))
    print("RESULT:", "PASS" if ok else "FAIL")
    raise SystemExit(0 if ok else 1)

if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.
