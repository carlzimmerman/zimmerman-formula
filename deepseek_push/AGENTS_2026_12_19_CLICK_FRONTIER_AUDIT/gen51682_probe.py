#!/usr/bin/env python3
"""Deep probe of v24 gen 51682 (`CENTRES|alt`, `add(sqrt(log(lz1)), fg)`) -- the only hall
entry in v24/v25/v26 that passes every null-free test of its target on BOTH footings.

What this script establishes, and what it cannot:

  1. The click test of the CENTRES target (SPARC + SLACS + X-COP, SPARC included) on both
     footings with the D14-corrected rule, (a,b) refit on each footing's search half.
  2. (C) `sealed < 0.8*null_SEALED`: the null genome that was best at generation 51682 is NOT
     in state.pkl (only the current null population is).  The script (i) searches the current
     population for an exact score match with the entry's `null_search` and reports the
     outcome, (ii) computes (C) for every distinct current null genome on the other footing
     as a PROXY, to show the range and the margin -- labelled a proxy, never a result.
  3. Decomposition: the same target graded for the pure redshift step `sqrt(log(lz1))`, for
     `fg` alone, and for the full sum -- i.e. how much of the pass is the family step and how
     much is the fg slope.
  4. The structural facts of the data that the genome exploits (z == 0 exactly for SPARC and
     HUD-G10c, fg == 0 exactly for SLACS, fg == 0.5 for X-COP/KiDS), computed from data_v3.

Writes gen51682_probe.json in this lane dir.  Read-only over every existing file.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cf_lib as C  # noqa: E402
import grading as G  # noqa: E402
import click_engine_v3 as E  # noqa: E402

RUN, GEN = "v24", 51682
OUT = os.path.join(HERE, "gen51682_probe.json")


def r(x, n=6):
    return None if x is None else (bool(x) if isinstance(x, (bool, np.bool_)) else round(float(x), n))


def click_tests(tabs, st, tree, fams):
    """(A)(B)(D) + datum per footing, plus per-family decomposition."""
    out = {}
    for f in C.FOOTINGS:
        tab = tabs[f]
        split = np.array(st["split"][f])
        perm = np.array(st["shuffle"][f])
        ab = E.fit_ab(tab, fams, split, tree)
        raw = E.ev(tree, tab.X)
        pred = E.pred_of(tree, ab, tab.X)
        s = G.target_status(tabs, f, fams, pred, split, perm, None, pred_raw=raw)
        datum = s["datum"]
        out[f] = dict(ab=[r(ab[0], 9), r(ab[1], 9)],
                      A=bool(s["A_sealed_lt_law"]), B=bool(s["B_sealed_lt_fammean"]),
                      C=None, D=bool(s["D_family_z_ok"]),
                      sealed=r(s["sealed"]), law_alone=r(s["law_alone"]),
                      family_means=r(s["family_means"]),
                      B_margin_rel=r(1.0 - s["sealed"] / s["family_means"]),
                      A_margin_rel=r(1.0 - s["sealed"] / s["law_alone"]),
                      family_z={k: r(v) for k, v in s["family_z"].items()},
                      z_max=r(max(abs(v) for v in s["family_z"].values())),
                      n_sealed=s["n_sealed"], datum={k: bool(v["passed"]) for k, v in datum.items()},
                      pass_all_C_unresolved=bool(s["pass_all"]),
                      per_family={k: {kk: r(vv) for kk, vv in C.fam_components(tab, k, pred, split).items()}
                                  for k in fams},
                      raw_mean_by_family={k: r(float(raw[G.fmask(tab, k)].mean())) for k in fams},
                      pred_mean_by_family={k: r(float(pred[G.fmask(tab, k)].mean())) for k in fams},
                      y_mean_by_family={k: r(float(tab.y[G.fmask(tab, k)].mean())) for k in fams})
    return out


def main():
    tabs, meta = G.load()
    st = C.load_state(RUN)
    ent = [e for e in C.load_hall(RUN) if e["gen"] == GEN][0]
    tree = C.parse_show(ent["formula"])
    fams = E.TARGET_DEFS[ent["target"]]
    res = dict(run=RUN, gen=GEN, key=ent["key"], target=ent["target"], formula=ent["formula"],
               size=ent["size"], search=r(ent["search"]), null_search=r(ent["null_search"]),
               stored={k: ent[k] for k in ("sealed", "law_alone", "family_means", "null_sealed",
                                           "A", "B", "C", "D", "pass_this_footing", "gates_passed")},
               click=click_tests(tabs, st, tree, fams))

    # ---- (C) reconstruction attempt -----------------------------------------------------
    key = ent["key"]
    tg, f0 = key.split("|")
    data = E.subset(tabs, f0, tg, "search", st, null=True)
    scored = sorted(((E.score(t, *data)[0], i, t) for i, t in enumerate(st["nulls"][key])))
    exact = [(s, i, E.show(t)) for s, i, t in scored if abs(s - ent["null_search"]) < 1e-9]
    best_now = scored[0][0]
    res["null_reconstruction"] = dict(
        stored_null_search=r(ent["null_search"]), best_null_search_now=r(best_now),
        n_null_pop=int(len(st["nulls"][key])), exact_score_matches=[(r(s), i, fm) for s, i, fm in exact],
        verdict=("NOT reconstructible: no genome of the current null population reproduces the "
                 "entry's null_search, and the engine stores only the current null population "
                 "(state.pkl['nulls']), never the per-generation best. The exact (C) number on "
                 "the canonical footing cannot be produced from the stored files."
                 if not exact else "exact score match found (probable reconstruction)"))

    # ---- (C) proxy sensitivity ----------------------------------------------------------
    seen, proxies = {}, []
    for t in st["nulls"][key]:
        s = E.show(t)
        if s in seen:
            continue
        seen[s] = t
        row = dict(formula=s)
        for f in C.FOOTINGS:
            split = np.array(st["split"][f])
            perm = np.array(st["shuffle"][f])
            nab = E.fit_ab_shuffled(tabs[f], fams, split, perm, t)
            npred = E.pred_of(t, nab, tabs[f].X)
            masks = {k: G.fmask(tabs[f], k) & split for k in fams}
            row[f] = r(G.mean_fam_chi2(npred, G._with_y(tabs[f], tabs[f].y[perm]), masks))
        proxies.append(row)
    can = [p["canonical"] for p in proxies]
    alt = [p["alt"] for p in proxies]
    sealed_can = res["click"]["canonical"]["sealed"]
    sealed_alt = res["click"]["alt"]["sealed"]
    res["C_proxy"] = dict(
        note=("proxy nulls = every DISTINCT genome of the current CENTRES|alt null population, "
              "scored exactly as grade_entry scores the other footing (fit_ab_shuffled on that "
              "footing's shuffled search half, within-family shuffle on the sealed rows). This "
              "is a sensitivity range, NOT the (C) number of generation 51682."),
        n_distinct=int(len(proxies)),
        canonical=dict(min_null_sealed=r(min(can)), median_null_sealed=r(float(np.median(can))),
                       max_null_sealed=r(max(can)),
                       min_C_threshold=r(0.8 * min(can)),
                       sealed=r(sealed_can),
                       min_margin_rel=r(1.0 - sealed_can / (0.8 * min(can)))),
        alt=dict(min_null_sealed=r(min(alt)), median_null_sealed=r(float(np.median(alt))),
                 max_null_sealed=r(max(alt)),
                 sealed=r(sealed_alt),
                 recorded_null_sealed=r(ent["null_sealed"]),
                 recorded_C_threshold=r(0.8 * ent["null_sealed"]),
                 recorded_margin_rel=r(1.0 - sealed_alt / (0.8 * ent["null_sealed"]))),
        examples=proxies[:5])

    # ---- decomposition -------------------------------------------------------------------
    lz = ("u", "sqrt", ("u", "log", ("v", "lz1")))
    variants = {
        "full: add(sqrt(log(lz1)), fg)": ("b", "add", lz, ("v", "fg")),
        "z-step only: sqrt(log(lz1))": lz,
        "fg only: fg": ("v", "fg"),
        "z-step + fg/10": ("b", "add", lz, ("b", "mul", ("v", "fg"), ("c", 0.1))),
    }
    res["decomposition"] = {name: click_tests(tabs, st, t, fams) for name, t in variants.items()}

    # ---- data structure the genome exploits ---------------------------------------------
    struct = {}
    for f in C.FOOTINGS:
        tab = tabs[f]
        z = 10 ** tab.X[:, 5] - 1
        struct[f] = {k: dict(n=int(G.fmask(tab, k).sum()),
                             n_z_zero=int((z[G.fmask(tab, k)] == 0).sum()),
                             fg_min=r(float(tab.X[G.fmask(tab, k), 6].min())),
                             fg_max=r(float(tab.X[G.fmask(tab, k), 6].max())),
                             fg_nunique=int(len(np.unique(tab.X[G.fmask(tab, k), 6]))),
                             z_min=r(float(z[G.fmask(tab, k)].min())),
                             z_max=r(float(z[G.fmask(tab, k)].max())))
                     for k in ("SPARC", "SLACS", "X-COP", "HUD-G10c", "KiDS-G11a", "KiDS-ISO", "G2")}
    res["data_structure"] = struct

    json.dump(res, open(OUT, "w"), indent=1)
    print("wrote", OUT)
    for f in C.FOOTINGS:
        c = res["click"][f]
        print(f, "A=%s B=%s D=%s sealed=%.4f law=%.4f fam=%.4f B_margin=%.2f%% z_max=%.2f"
              % (c["A"], c["B"], c["D"], c["sealed"], c["law_alone"], c["family_means"],
                 100 * c["B_margin_rel"], c["z_max"]))
    print("null reconstruction:", res["null_reconstruction"]["verdict"][:80])
    print("C proxy canonical: min null_sealed %.3f -> threshold %.3f vs sealed %.3f"
          % (res["C_proxy"]["canonical"]["min_null_sealed"],
             res["C_proxy"]["canonical"]["min_C_threshold"], sealed_can))
    print("C proxy alt: recorded null_sealed %.3f -> threshold %.3f vs sealed %.3f"
          % (ent["null_sealed"], 0.8 * ent["null_sealed"], sealed_alt))
    for name, v in res["decomposition"].items():
        print("  %-32s can B=%s (%.4f vs %.4f)  alt B=%s (%.4f vs %.4f)"
              % (name, v["canonical"]["B"], v["canonical"]["sealed"], v["canonical"]["family_means"],
                 v["alt"]["B"], v["alt"]["sealed"], v["alt"]["family_means"]))


if __name__ == "__main__":
    main()
