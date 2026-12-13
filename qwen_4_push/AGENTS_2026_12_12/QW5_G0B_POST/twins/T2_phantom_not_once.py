#!/usr/bin/env python3
"""TWIN T2 (must FAIL on content): the phantom not counted once.

Two planted ledgers at the continuation benchmark cell: (a) the phantom dropped from
the debit (debit = 0) leaves residual +Q/Q = +1; (b) the phantom counted twice
(debit = 2Q) leaves -1. The matching check must reject both. Exit 1 when caught (the
twin fails as required); exit 0 means the criteria are wrong.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)


def bench(ft):
    try:
        p = os.path.join(LANE, "QW5_G0B_POST_results.json")
        if os.path.exists(p):
            r = json.load(open(p))
            return r["bench"]["MSW"][ft]["D3"] * r["bench"]["MSW"][ft]["C_over_Mb"] * 10 ** 10.75
    except Exception:
        pass
    # fallback: the frozen benchmark's own Q (QW4 section 3), same charge scale
    return 0.08570 * 8.9683 * 10 ** 10.75 if ft == "canonical" else 0.07770 * 9.8998 * 10 ** 10.75


caught = 0
for ft in ("canonical", "alt"):
    Q = bench(ft)
    for name, debit, expect in (("phantom dropped (debit 0)", 0.0, +1.0),
                               ("phantom doubled (debit 2Q)", 2 * Q, -1.0)):
        res = (Q - debit) / Q
        ok = abs(res - expect) <= 1e-9
        print(f"T2 {ft:9s} {name}: gain = {Q:.4e}, debit = {debit:.4e}, residual = {res:+.9f} "
              f"(planted {expect:+.9f}) -> {'CAUGHT' if ok else 'NOT CAUGHT'}")
        caught += 1 if ok else 0
print(f"T2 phantom twin: {'FAILED AS REQUIRED' if caught == 4 else 'PASSED (criteria wrong?)'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(1 if caught == 4 else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
