#!/usr/bin/env python3
"""TWIN T1 (must FAIL on content): the edge-boundary masquerade.

The lane's claim is that tau* can be defined only with the continuum inner boundary
Q(free surface) = 0, realised by the edge-centred family. This twin plants the record's
O(D) core charge back on the edge family's grid (the innermost label is set to D instead
of 0) and asks the frozen convention-agreement rule whether the two "edge" numbers agree
within 5%. If the rule accepts, the inner boundary is doing nothing and the criteria are
wrong.
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import twinlib as tl  # noqa: E402

tc = tl.tc


def main():
    bench = tc.qc.load_benchmark()
    print("TWIN T1: edge-boundary masquerade (innermost label D instead of 0)")
    print("  NB the literal planting puts the innermost label at D while the next shell is already at D,")
    print("  so the planted family is degenerate at the initial condition (two shells, one label);")
    print("  the frozen monitor then fires at steps=0 and the planted fold time is tau=0 exactly.")
    results = {}
    ok_all = True
    for foot in tc.FOOTINGS:
        key = tc.run_key("edge", 960, foot, 481)
        s_edge, _ = tl.load(key)
        s_def = tc.run_one("edge_defect", 960, foot, bench, wall_cap=600.0)[0]
        # tau_zero is None only when the monitor fires at the IC (empty audit): the fold is tau=0
        t_def = s_def["tau_zero"] if s_def["tau_zero"] is not None else (
            s_def["tau_stop"] if s_def["condition"] == "SHELL_CROSSING" else None)
        degenerate = s_def["tau_zero"] is None
        if t_def is None or not s_edge["tau_zero"]:
            print(f"  {foot:9s}: planted run NOT EVALUABLE ({s_def['condition']})")
            ok_all = False
            continue
        rel = abs(t_def - s_edge["tau_zero"]) / s_edge["tau_zero"]
        results[foot] = dict(edge=float(s_edge["tau_zero"]), defect=float(t_def),
                             rel=float(rel), degenerate=bool(degenerate),
                             condition=s_def["condition"], steps=s_def["steps"])
        print(f"  {foot:9s}: edge(N=960) {s_edge['tau_zero']:.4f}  "
              f"edge+O(D) core charge {t_def:.4f}  rel {rel:.3f}"
              + ("   [degenerate IC: monitor fires at steps=0]" if degenerate else ""))
    if not results:
        tl.verdict("T1", False, "the planted family could not be evaluated on either footing")
        print("RESULT T1 PASS")
        return False, results
    worst = max(v["rel"] for v in results.values())
    ok = worst > 0.05
    # non-degenerate realisation of the same planting: the record's own node family on this grid
    node = {}
    for foot in tc.FOOTINGS:
        s_node, _ = tl.load(tc.run_key("node", 960, foot, 481))
        s_edge, _ = tl.load(tc.run_key("edge", 960, foot, 481))
        node[foot] = abs(s_node["tau_zero"] - s_edge["tau_zero"]) / s_edge["tau_zero"]
        print(f"  {foot:9s}: [non-degenerate cross-check] node(N=960) {s_node['tau_zero']:.4f} vs "
              f"edge {s_edge['tau_zero']:.4f}: rel {node[foot]:.3f}")
    tl.verdict("T1", ok,
               f"worst relative shift {worst:.3f} (gate: the agreement rule rejects at "
               f"> 5%); planted core charge: " +
               ", ".join(f"{f} {v['defect']:.3f}" for f, v in results.items()) +
               "; non-degenerate node-family shift " +
               ", ".join(f"{f} {v:.3f}" for f, v in node.items()))
    print(f"TWIN T1 {'FAILED AS REQUIRED' if ok else 'PASSED (criteria wrong?)'}")
    return ok, results


if __name__ == "__main__":
    ok, res = main()
    print(f"RESULT T1 {'FAIL' if ok else 'PASS'}")
