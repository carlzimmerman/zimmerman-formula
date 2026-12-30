#!/usr/bin/env python3
"""D10 wave 1, family scan (declared in FROZEN_CRITERIA §7 D-1, extended to the
kill-line rows): for every declared shape, every point of its exact three-dwarf
region is graded on the six rows the door's kill line names.

This is a scan of the DECLARED family, not a new rule: a point that survives here
was chosen with the rows in view and is reported as such.  A NEGATIVE result
(no point of any region keeps the six rows) is a family-level statement; a
POSITIVE one is a knife-edge, not evidence.
    python3 -B -W ignore family_scan.py
"""
import os, sys, json, math, itertools
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EVP1 = os.path.abspath(os.path.join(HERE, "..", "..", "..",
                                    "closure_2026_12_28", "EVP1_every_part_at_once"))
sys.path.insert(0, EVP1)
import evp1_lib as E
import fix_rule as FIX
import grade_rule as G
import diagnostics as DG

SIX = ("p1", "p1b", "p5", "p6", "p8", "p19")
EIGHT = SIX + ("p3", "p4")


def rows_of(label, X0, pX, foot):
    P = DG.rule_at(label, X0, pX, foot)
    g = E.grade(P, foot)
    m, a, e, n = E.part1b(P, foot)
    r = {k: float(g[k]) for k in E.NAMES}
    r["p19"] = G.part19_d10(P, foot, "rM") / E.TOP
    r["p19_r10"] = G.part19_d10(P, foot, "r10") / E.TOP
    r["p1b43"] = G.part1b43(P, foot)["line"]
    r["p1b"] = max(abs(a) / (2 * e), n / 4)
    return r


def main():
    G.patch_pull()
    shapes = [("F1", k) for k in FIX.traits(1e10, 0.5, 20.0, E.AK["canonical"])]
    shapes += [("F2", al, be, ga) for al, be, ga in
               itertools.product((-2, -1, 0, 1, 2), repeat=3) if (al, be, ga) != (0, 0, 0)]
    label = lambda sh: sh[1] if sh[0] == "F1" else f"M^{sh[1]} s^{sh[2]} r^{sh[3]}"
    out = dict(SIX=list(SIX), EIGHT=list(EIGHT), survivors=[], best=[])
    for sh in shapes:
        pts = DG.polygon(sh, "canonical")
        if not pts:
            continue
        cand = list(pts)
        cand.append((float(np.mean([q[0] for q in pts])), float(np.mean([q[1] for q in pts]))))
        for a_, b_ in itertools.combinations(pts, 2):
            cand.append((.5 * (a_[0] + b_[0]), .5 * (a_[1] + b_[1])))
        best = None
        for (p_, lx) in cand:
            X0 = math.exp(lx)
            if not np.isfinite(X0) or X0 <= 0 or abs(p_) > 60:
                continue
            rc = rows_of(label(sh), X0, p_, "canonical")
            ra = rows_of(label(sh), X0, p_, "alt")
            worst6 = max(max(rc[k], ra[k]) for k in SIX)
            worst8 = max(max(rc[k], ra[k]) for k in EIGHT)
            rec = dict(label=label(sh), foot_p=p_, X0=X0, worst6=worst6, worst8=worst8,
                       can={k: rc[k] for k in list(E.NAMES) + ["p19"]},
                       alt={k: ra[k] for k in list(E.NAMES) + ["p19"]},
                       can_r10=rc["p19_r10"], alt_r10=ra["p19_r10"])
            if worst6 <= 1.0:
                out["survivors"].append(rec)
            if best is None or worst6 < best["worst6"]:
                best = rec
        if best:
            out["best"].append(best)
    out["best"].sort(key=lambda r: r["worst6"])
    print("=" * 100)
    print("family scan over the declared shapes and their exact three-dwarf regions")
    print(f"  shapes with a non-empty region: {len(out['best'])}; points per shape: 1 + vertices + "
          f"edge midpoints (3 to 5 vertices, up to 16 points)")
    print(f"  points that keep the six kill-line rows on BOTH footings: {len(out['survivors'])}")
    print("\n  the ten best points by worst six-row excess:")
    for r in out["best"][:10]:
        print(f"    {r['label']:20s} X0={r['X0']:9.4g} p={r['foot_p']:+8.3f}  worst6={r['worst6']:9.3f}"
              f"  p1={r['can']['p1']:.2f}/{r['alt']['p1']:.2f} p1b={r['can']['p1b']:.2f}/{r['alt']['p1b']:.2f}"
              f" p5={r['can']['p5']:.2f}/{r['alt']['p5']:.2f} p6={r['can']['p6']:.2f}/{r['alt']['p6']:.2f}"
              f" p8={r['can']['p8']:.2f}/{r['alt']['p8']:.2f} p19={r['can']['p19']:.2f}/{r['alt']['p19']:.2f}")
    if out["survivors"]:
        print("\n  SURVIVORS (six rows kept on both footings):")
        for r in out["survivors"][:10]:
            print(f"    {r['label']:20s} X0={r['X0']:9.4g} p={r['foot_p']:+8.3f}  worst6={r['worst6']:.3f}"
                  f"  p19(r=10kpc)={r['can_r10']:.2f}")
    json.dump(out, open(os.path.join(HERE, "family_scan.json"), "w"), indent=2, sort_keys=True)
    print("\nwrote family_scan.json")


if __name__ == "__main__":
    sys.exit(main())
