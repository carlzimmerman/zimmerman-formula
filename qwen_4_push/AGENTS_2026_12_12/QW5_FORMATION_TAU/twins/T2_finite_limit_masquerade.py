#!/usr/bin/env python3
"""TWIN T2 (must FAIL on content): the finite-limit masquerade.

The lane's claim is that the record's node-centred sequence does NOT converge. This twin
fits that sequence with the finite-limit law L1 (tau = T + A D^p) and claims its T. The
frozen acceptance rule (FROZEN_CRITERIA.md section 4: p > 0, R2 >= 0.99, leave-one-out
spread <= 10%, L2 T within 25%) must reject the claim; if it accepts, the criteria are
wrong and the divergent sequence would have been read as converged.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import twinlib as tl  # noqa: E402


def main():
    print("TWIN T2: finite-limit masquerade on the node-centred (record) sequence")
    out = {}
    for foot in tl.tc.FOOTINGS:
        Ns, D, tau = tl.seq(foot, "node")
        if len(tau) < 4:
            print(f"  {foot}: insufficient points ({len(tau)})")
            continue
        L1 = tl.fit_L1(D, tau)
        L2 = tl.fit_lin(D, tau)
        loo = tl.loo_T(D, tau)
        acc = tl.accept(L1, L2, loo)
        out[foot] = dict(L1=L1, L2=L2, loo=[float(v) for v in loo], accept=acc,
                         tau=[float(v) for v in tau], N=[int(v) for v in Ns])
        print(f"  {foot:9s}: tau(N)={['%.2f' % v for v in tau]}")
        print(f"            L1 T={L1['T']:.3f} p={L1['p']:+.4f} R2={L1['r2']:.5f}; "
              f"L2 T={L2['T']:.3f}; LOO {min(loo):.2f}..{max(loo):.2f} "
              f"(spread {acc['loo_spread']:.3f}); accepted={acc['accepted']} "
              f"[p>0 {acc['p_positive']}, R2 {acc['r2_ge_099']}, LOO {acc['loo_le_10pct']}, "
              f"L2 {acc['L2_within_25pct']}]")
    rejected = bool(out) and all(not v["accept"]["accepted"] for v in out.values())
    tl.verdict("T2", rejected,
               "the frozen acceptance rule " + ("REJECTS" if rejected else "ACCEPTS")
               + " the finite-limit claim on the node sequence on every footing: claimed T = "
               + ", ".join(f"{f} {v['L1']['T']:.3f} (p={v['L1']['p']:+.3f}, R2={v['L1']['r2']:.4f})"
                           for f, v in out.items()))
    print(f"RESULT T2 {'FAIL' if rejected else 'PASS'}")
    return rejected, out


if __name__ == "__main__":
    ok, o = main()
