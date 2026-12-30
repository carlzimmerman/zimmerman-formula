#!/usr/bin/env python3
"""D10 wave 1, diagnostics declared in FROZEN_CRITERIA.md §7.

D-1  the exact (X0, p) region of every declared shape that meets the three dwarfs,
     sampled at its vertices, edge midpoints and centroid, with part 1 read there:
     can ANY two-number rule of that shape both meet the three dwarfs and keep part 1?
D-2  the constant supply X at which part 1, row 1b, row 5 and row 8 meet their lines.
D-3  where the conflict sits: the supply the dwarf-fitted rules give a 1e10 disc,
     against the supply a 1e10 disc needs.

These run after the single read and change no rule.
    python3 -B -W ignore diagnostics.py
"""
import os, sys, json, math, itertools
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EVP1 = os.path.abspath(os.path.join(HERE, "..", "..", "..",
                                    "closure_2026_12_28", "EVP1_every_part_at_once"))
sys.path.insert(0, EVP1)
import evp1_lib as E

import fix_rule as FIX               # the freeze: same traits, same targets
import grade_rule as G               # the patched pipe

GK = E.GK
FEET = list(E.FEET)
TARGETS = FIX.TARGETS
NAMES = FIX.NAMES
BASE = G.BASE


def const_P(c, foot):
    P = dict(BASE[foot]); P["X0"] = float(c)

    def Xf(M, s, r, P=None, c=float(c)):
        shape = np.broadcast_shapes(np.shape(M), np.shape(s), np.shape(r))
        if P is not None and not np.isfinite(P.get("X0", np.inf)):
            return np.full(shape, np.inf)
        return np.full(shape, c)
    P["_Xf"] = Xf
    return P


def rows_at(c, foot):
    """the four rows of interest for the constant rule X == c."""
    P = const_P(c, foot)
    g = E.grade(P, foot)
    m, a, e, n = E.part1b(P, foot)
    return dict(p1=float(g["p1"]), p1b=max(abs(a) / (2 * e), n / 4), p5=float(g["p5"]),
                p8=float(g["p8"]), p3=float(g["p3"]), p4=float(g["p4"]),
                mean1b=float(a), n1b=int(n))


def polygon(shape, foot):
    """Exact feasible (p, lnX0) polygon of the three-dwarf constraint, or None."""
    a0 = E.AK[foot]
    tab = FIX.dwarf_table(foot)
    x = FIX.trait_values(shape, tab, foot, a0)
    if np.any(~np.isfinite(x)) or np.any(x <= 0):
        return None
    r = x / x[0]
    lines = []
    for i, n in enumerate(NAMES):
        lines.append((-math.log(r[i]), math.log(TARGETS[n]["hi"])))
        if TARGETS[n]["lo"] > 0:
            lines.append((-math.log(r[i]), math.log(TARGETS[n]["lo"])))
    pts = []
    for (m1, c1), (m2, c2) in itertools.combinations(lines, 2):
        if abs(m1 - m2) < 1e-12:
            continue
        p = (c2 - c1) / (m1 - m2)
        lx = m1 * p + c1
        ok = True
        for i, n in enumerate(NAMES):
            l = lx + p * math.log(r[i])
            lo = math.log(TARGETS[n]["lo"]) if TARGETS[n]["lo"] > 0 else -700.
            if not (lo - 1e-9 <= l <= math.log(TARGETS[n]["hi"]) + 1e-9):
                ok = False; break
        if ok:
            pts.append((round(p, 9), round(lx, 9)))
    return sorted(set(pts)) or None


def rule_at(label, X0, pX, foot):
    Xf, _ = G.make_rule(label, X0, pX, foot)
    P = dict(BASE[foot]); P["X0"] = float(X0); P["_Xf"] = Xf
    return P


def main():
    G.patch_pull()
    out = dict(D1=[], D2={}, D3={})
    print("=" * 100)
    print("D-2  rows against a CONSTANT supply X (scan; a row is met at or under 1)")
    grid = np.exp(np.linspace(math.log(2e-4), math.log(3e4), 34))
    for foot in FEET:
        o = {}
        print(f"  [{foot}]")
        for c in grid:
            o[f"{c:.3e}"] = rows_at(c, foot)
        for k in ("p1", "p1b", "p5", "p8"):
            met = [float(c) for c in grid if o[f"{c:.3e}"][k] <= 1]
            if met:
                print(f"    {k:4s} met for a constant supply X in [{min(met):.3e}, {max(met):.3e}]")
            else:
                print(f"    {k:4s} never met on this grid")
        out["D2"][foot] = o
        # the value at the record's own floor and at a typical dwarf-fitted supply
        for c in (5.41, 15.7, 0.4):
            r = rows_at(c, foot)
            print(f"    X={c:6.2f}: p1={r['p1']:.3f} p1b={r['p1b']:.2f} p3={r['p3']:.3f} "
                  f"p4={r['p4']:.3f} p5={r['p5']:.3f} p8={r['p8']:.3f}")

    print("\n" + "=" * 100)
    print("D-1  every declared shape: the exact three-dwarf region, part 1 read inside it")
    shapes = [("F1", k) for k in FIX.traits(1e10, 0.5, 20.0, E.AK["canonical"])]
    shapes += [("F2", al, be, ga) for al, be, ga in
               itertools.product((-2, -1, 0, 1, 2), repeat=3) if (al, be, ga) != (0, 0, 0)]
    label = lambda sh: sh[1] if sh[0] == "F1" else f"M^{sh[1]} s^{sh[2]} r^{sh[3]}"
    for foot in FEET:
        worst, n_feas = None, 0
        for sh in shapes:
            pts = polygon(sh, foot)
            if not pts:
                continue
            n_feas += 1
            cand = list(pts)
            cand.append((float(np.mean([q[0] for q in pts])), float(np.mean([q[1] for q in pts]))))
            for a_, b_ in itertools.combinations(pts, 2):
                cand.append((.5 * (a_[0] + b_[0]), .5 * (a_[1] + b_[1])))
            best = None
            for (p_, lx) in cand:
                X0 = math.exp(lx)
                if not np.isfinite(X0) or X0 <= 0:
                    continue
                try:
                    v1 = float(E.part1(rule_at(label(sh), X0, p_, foot), foot))
                except Exception:
                    continue
                if best is None or v1 < best[0]:
                    best = (v1, X0, p_)
            if best is None:
                continue
            rec = dict(label=label(sh), family=sh[0], n_vertices=len(pts), p1_min=best[0],
                       X0=best[1], p=best[2], p_lo=min(q[0] for q in pts),
                       p_hi=max(q[0] for q in pts),
                       X_at_1e10=float(G.make_rule(label(sh), best[1], best[2], foot)[0](
                           np.array([1e10]), np.array([.5]), np.array([20.]))[0]))
            out["D1"].append(dict(rec, foot=foot))
            if worst is None or rec["p1_min"] < worst["p1_min"]:
                worst = rec
        print(f"  [{foot}] shapes with a non-empty three-dwarf region: {n_feas} of {len(shapes)}")
        print(f"  [{foot}] BEST part 1 anywhere in any region: scatter {worst['p1_min']:.4f} dex, "
              f"i.e. {worst['p1_min'] / E.LINE['p1']:.3f} of the 0.0660 line, "
              f"on {worst['label']} at X0={worst['X0']:.4g}, p={worst['p']:+.4f} "
              f"(region p in [{worst['p_lo']:+.3f}, {worst['p_hi']:+.3f}]; supply at 1e10 = "
              f"{worst['X_at_1e10']:.2e})")

    print("\n" + "=" * 100)
    print("D-3  where the conflict sits")
    d = json.load(open(os.path.join(HERE, "grade_results.json")))
    xs = [r["feet"]["canonical"]["supply_at_1e10_s05_r20"] for r in d["rules"]]
    xa = [r["feet"]["alt"]["supply_at_1e10_s05_r20"] for r in d["rules"]]
    ok = [float(c) for c in grid if rows_at(c, "canonical")["p1"] <= 1]
    print(f"  the 30 distinct dwarf-fitted rules give a (1e10 Msun, s=0.5, r=20 kpc) disc "
          f"X = {min(xs):.3e} to {max(xs):.3e} (canonical), {min(xa):.3e} to {max(xa):.3e} (alt)")
    print(f"  part 1 is met for a constant supply X >= {min(ok):.3f} (canonical), "
          f">= {min([float(c) for c in grid if rows_at(c, 'alt')['p1'] <= 1]):.3f} (alt)")
    print(f"  ratio: the discs need {min(ok) / max(xs):.0f}x to {min(ok) / min(xs):.0f}x more supply "
          f"than the most generous dwarf-fitted rule gives them")
    out["D3"] = dict(supply_at_1e10_min=min(xs), supply_at_1e10_max=max(xs),
                     supply_at_1e10_min_alt=min(xa), supply_at_1e10_max_alt=max(xa),
                     p1_needs=min(ok), n_rules=len(xs))
    json.dump(out, open(os.path.join(HERE, "diagnostics.json"), "w"), indent=2, sort_keys=True)
    print("\nwrote diagnostics.json")


if __name__ == "__main__":
    sys.exit(main())
