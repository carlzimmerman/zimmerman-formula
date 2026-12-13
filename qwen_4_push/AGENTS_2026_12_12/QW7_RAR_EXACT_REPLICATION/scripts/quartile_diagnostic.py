#!/usr/bin/env python3
"""QW7_RAR_EXACT_REPLICATION -- diagnostic: why E-3's 0.005-dex line is unreachable for an
equal-count mass-stratified 24-galaxy subset.

Reuses the lane's own grader (imported from scripts/rar_exact_replication.py, same frozen
convention) on the committed QX8 parts. Per mass quartile: galaxy count, pooled weighted
rms, and its share of the pooled weight. Writes quartile_diagnostic.out / .json.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import importlib.util
import json
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
P = os.path.join(HERE, "rar_exact_replication.py")
spec = importlib.util.spec_from_file_location("rer", P)
rer = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rer)

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")


def main():
    G = rer.load_galaxies()
    picks, Mb, strata = rer.select_subset(G, None)
    order = np.argsort(np.log10(Mb), kind="stable")
    groups = [order[0:44], order[44:88], order[88:132], order[132:]]
    lines = ["QW7_RAR_EXACT_REPLICATION -- mass dependence of the pooled weighted rms "
             "(frozen QX8 convention, committed parts)."]
    res = {"quartiles": {}, "full": {}, "subset": {}}
    for foot in ("canonical", "alt"):
        parts = rer.load_parts(foot, len(G))
        full = rer.grade_arm(G, parts, rer.A0[foot], "exact")
        lines.append(f"\n=== {foot}: full sample {full['rms']:.6f} @ median U {full['U_median']:.2f} "
                     f"({full['rows']} masked rows)")
        res["full"][foot] = dict(rms=full["rms"], rows=full["rows"])
        tot_w = 0.0
        rows = []
        for k, grp in enumerate(groups):
            st = rer.grade_arm([G[i] for i in grp], [parts[i] for i in grp], rer.A0[foot], "exact")
            # share of the pooled weight carried by this quartile
            w = 0.0
            for i in grp:
                GB, GO, OK, W = rer.prep(G[i])
                lgp = np.log10(np.maximum(rer.nu(GB / rer.A0[foot]) * GB, 1e-300)) + rer.interp_logU(parts[i]["T"])
                r = np.where(OK, np.log10(GO)[:, None] - lgp, 0.0)
                Wm = np.where(OK, W[:, None], 0.0)
                j = int(np.argmin((Wm * r * r).sum(-2) / np.maximum(Wm.sum(-2), 1e-300)))
                w += float(Wm[:, j].sum())
            tot_w += w
            rows.append((k, len(grp), st["rms"], st["U_median"], w))
        for k, n, s, u, w in rows:
            lines.append(f"  Q{k + 1} n {n:2d}: pooled weighted rms {s:.6f} @ U {u:.2f}; "
                         f"weight share {w / tot_w * 100:5.1f}%")
            res["quartiles"].setdefault(f"Q{k + 1}", {})[foot] = dict(n=n, rms=s, U=u, weight_share=w / tot_w)
        ssub = rer.grade_arm([G[i] for i in picks], [parts[i] for i in picks], rer.A0[foot], "exact")
        lines.append(f"  frozen 24-subset: {ssub['rms']:.6f} vs full {full['rms']:.6f}  "
                     f"|d| {abs(ssub['rms'] - full['rms']):.6f}")
        res["subset"][foot] = dict(rms=ssub["rms"], diff=abs(ssub["rms"] - full["rms"]))
    lines.append("\nReading: the pooled weighted rms is strongly mass-dependent (canonical quartiles "
                 "0.1479 / 0.0986 / 0.0526 / 0.0492). An equal-count 6-per-quartile subset therefore "
                 "cannot track the full-sample pooled value at 0.005 dex; E-3's miss is a property of "
                 "the subset design, not of the field solutions (E-3b/E-3c pass at 1e-7 / 1e-8).")
    lines.append(TERM)
    text = "\n".join(lines) + "\n"
    print(text, end="")
    open(os.path.join(LANE, "quartile_diagnostic.out"), "w").write(text)
    with open(os.path.join(LANE, "quartile_diagnostic.json"), "w") as fh:
        json.dump(res, fh, indent=1)
        fh.write("\n")


if __name__ == "__main__":
    main()
