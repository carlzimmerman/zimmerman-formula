#!/usr/bin/env python3
"""CLICK FRONTIER AUDIT v24-v28 -- read-only audit of the four D14-corrected click runs.

For every hall entry of v24/v25/v26 (v28 has no hall file yet) it writes:
  * the per-run / per-key summary (n, best search & null_search, gates_passed, formulas);
  * the full click test of that entry's OWN target on BOTH footings, with the D14 rule,
    SPARC included (the click definition), C reported as unavailable where the null genome
    was not stored;
  * the five-gate card re-evaluated per family per footing, with the binding component;
  * the G2 gate-card shortcut census (raw output at the two band rows) and the law control.

Usage:  python3 frontier_audit.py            -> writes frontier_audit.json
        python3 frontier_audit.py --print    -> also prints the ranking table
No file outside this lane dir is written.
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cf_lib as C  # noqa: E402
import grading as G  # noqa: E402
import click_engine_v3 as E  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "frontier_audit.json")


def repro_check(ent, ev):
    """Does the pinned engine + corrected rule reproduce the stored own-footing numbers?"""
    own = ev["click"]["footings"][ent["footing"]]
    st = ev["stored"]
    checks = dict(
        ab=(abs(own["ab"][0] - st["a"]) < 1e-9 and abs(own["ab"][1] - st["b"]) < 1e-9),
        sealed=abs(own["sealed"] - st["sealed"]) < 1e-6,
        law=abs(own["law_alone"] - st["law_alone"]) < 1e-6,
        fam=abs(own["family_means"] - st["family_means"]) < 1e-6,
        ABCD=([own["A"], own["B"], own["D"]] == [st["A"], st["B"], st["D"]]),
    )
    return checks


def law_control(tabs, st):
    """gates_passed of the LAW genome (R = 1, a = b = 0) -- the null model of every gate."""
    law = ("c", 0.0)
    out = {}
    for tg, fams in E.TARGET_DEFS.items():
        preds, raws = {}, {}
        for f in C.FOOTINGS:
            split = np.array(st["split"][f])
            ab = E.fit_ab(tabs[f], fams, split, law)
            preds[f] = E.pred_of(law, ab, tabs[f].X)
            raws[f] = E.ev(law, tabs[f].X)
        card = G.gate_card(tabs, preds, {f: np.array(st["split"][f]) for f in C.FOOTINGS},
                           {f: np.array(st["shuffle"][f]) for f in C.FOOTINGS},
                           {f: None for f in C.FOOTINGS}, on_target_families=fams,
                           preds_raw=raws)
        out[tg] = dict(gates_passed=card["gates_passed"],
                       passed=[g for g in G.GATE_ORDER if card[g]["passed"]],
                       per_gate={g: {f: dict(pass_all=card[g]["per_footing"][f]["pass_all"],
                                             A=card[g]["per_footing"][f]["A_sealed_lt_law"],
                                             B=card[g]["per_footing"][f]["B_sealed_lt_fammean"],
                                             D=card[g]["per_footing"][f]["D_family_z_ok"],
                                             datum={k: v["passed"] for k, v in
                                                    card[g]["per_footing"][f]["datum"].items()})
                                  for f in C.FOOTINGS}
                                 for g in G.GATE_ORDER})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--print", dest="do_print", action="store_true")
    args = ap.parse_args()
    tabs, meta = G.load()

    res = dict(
        generated=__import__("time").strftime("%Y-%m-%d %H:%M:%S"),
        rule="D14-corrected sealed rule (sealed quantities on the sealed rows); "
             "click = (A)(B)(C)(D) on every sealable family of the target + datum tests of the "
             "non-sealable ones, on BOTH footings",
        runs={}, entries=[], g2={}, law_control={}, notes={})

    for run in C.RUN_NAMES:
        st = C.load_state(run)
        ents = C.load_hall(run)
        cfg = C.load_config(run)
        summ = C.summarise_run(run, ents, st)
        summ["hall_file"] = os.path.exists(C.hall_path(run))
        # targets actually present as keys in this run's state: v28 was re-seeded down to the
        # two CENTRES keys, so st['targets'] (frozen at state creation) would overstate it
        summ["targets"] = (list(cfg.get("targets", {}).keys())
                           or sorted({k.split("|")[0] for k in st.get("pops", {})}))
        summ["created"] = cfg.get("created")
        summ["mtime_hall"] = (os.path.getmtime(C.hall_path(run))
                              if os.path.exists(C.hall_path(run)) else None)
        res["runs"][run] = summ
        if not ents:
            res["notes"][run] = ("no hall_of_fame.jsonl: no generation since the seeded state "
                                 "beat the seeded best search score, so the engine logged nothing")
            continue
        for e in ents:
            e["_run"] = run
            ev = C.evaluate_entry(e, st, tabs)
            ev["repro"] = repro_check(e, ev)
            res["entries"].append(ev)
        res["law_control"][run] = law_control(tabs, st)

        # ---- G2 census -------------------------------------------------------------------
        g2 = dict(n=0, datum_pass_both=0, raw_zero_both=0, in_band_not_zero=0, gate_passed=0,
                  forms_datum_pass=[], forms_raw_zero=[])
        for e in ents:
            g2["n"] += 1
            tab_c, tab_a = tabs["canonical"], tabs["alt"]
            tree = C.parse_show(e["formula"])
            xc = float(E.ev(tree, tab_c.X)[G.fmask(tab_c, "G2")][0])
            xa = float(E.ev(tree, tab_a.X)[G.fmask(tab_a, "G2")][0])
            xhi_c = float(np.log10(meta["g2_band_R"]["canonical"]["R_hi"]))
            xhi_a = float(np.log10(meta["g2_band_R"]["alt"]["R_hi"]))
            okc = -1e-9 <= xc <= xhi_c + 1e-9
            oka = -1e-9 <= xa <= xhi_a + 1e-9
            if okc and oka:
                g2["datum_pass_both"] += 1
                g2["forms_datum_pass"].append(dict(run=run, gen=e["gen"], formula=e["formula"],
                                                   raw_can=xc, raw_alt=xa))
                if abs(xc) <= 1e-6 and abs(xa) <= 1e-6:
                    g2["raw_zero_both"] += 1
                    g2["forms_raw_zero"].append(dict(run=run, gen=e["gen"],
                                                     formula=e["formula"]))
                else:
                    g2["in_band_not_zero"] += 1
            if e["gates"]["G2"]["passed"]:
                g2["gate_passed"] += 1
        res["g2"][run] = g2

    # ---- G2 band definition (for the report) -------------------------------------------
    res["g2"]["band"] = {f: dict(R_lo=meta["g2_band_R"][f]["R_lo"],
                                 R_hi=meta["g2_band_R"][f]["R_hi"],
                                 xhi=float(np.log10(meta["g2_band_R"][f]["R_hi"])))
                         for f in C.FOOTINGS}

    # ---- v28: the seeded island, measured ----------------------------------------------
    st28 = C.load_state("v28")
    island = {}
    for key in sorted(st28["pops"]):
        tg, f = key.split("|")
        data = E.subset(tabs, f, tg, "search", st28)
        sc = sorted(E.score(t, *data)[0] for t in st28["pops"][key])
        hof = st28["hof"][key]
        island[key] = dict(
            n_pop=len(st28["pops"][key]), pop_best=sc[0], pop_median=float(np.median(sc)),
            inherited_last_search=hof[-1]["search"], inherited_last_gen=hof[-1]["gen"],
            inherited_last_formula=hof[-1]["formula"], inherited_n=len(hof),
            log_bar=hof[-1]["search"] - 1e-6,
            pop_best_above_bar=bool(sc[0] >= hof[-1]["search"] - 1e-6))
    res["v28_island"] = dict(state_gen=int(st28["gen"]), keys=island)

    # ---- global G2 census (all runs pooled) ---------------------------------------------
    pooled = dict(n=0, datum_pass_both=0, raw_zero_both=0, gate_passed=0,
                  gate_passed_solely_by_G2=0)
    for g in (res["g2"][r] for r in C.RUN_NAMES if r in res["g2"]):
        for k in ("n", "datum_pass_both", "raw_zero_both", "gate_passed"):
            pooled[k] += g[k]
    for e in res["entries"]:
        if e["gates_passed_names"] == ["G2"]:
            pooled["gate_passed_solely_by_G2"] += 1
    res["g2"]["pooled"] = pooled

    # ---- ranking: how close is every entry to a click on its own target ------------------
    def key_rank(e):
        return (e["click"]["n_fails"],
                max([e["click"]["footings"][f]["deficit"]["A_ratio"] or 9 for f in C.FOOTINGS]),
                max([e["click"]["footings"][f]["deficit"]["D_ratio"] or 9 for f in C.FOOTINGS]))
    ranked = sorted(res["entries"], key=key_rank)
    res["ranking"] = [dict(rank=i + 1, run=e["run"], gen=e["gen"], key=e["key"],
                           formula=e["formula"], n_fails=e["click"]["n_fails"],
                           fails=[[a, b] for a, b in e["click"]["fails"]],
                           pass_nullfree_both=e["click"]["pass_nullfree_both"],
                           gates_passed=e["stored"]["gates_passed"])
                      for i, e in enumerate(ranked)]

    json.dump(res, open(OUT, "w"), indent=1)
    print("wrote", OUT)
    print("entries:", len(res["entries"]), "| per run:", {r: res["runs"][r]["n_hall"]
                                                          for r in C.RUN_NAMES})
    print("G2 pooled:", pooled)
    print("null-free passes on BOTH footings (C unresolved):",
          sum(1 for e in res["entries"] if e["click"]["pass_nullfree_both"]))
    print("repro mismatches:",
          sum(1 for e in res["entries"] if not all(e["repro"].values())))
    if args.do_print:
        print("\n%-4s %-5s %-9s %-8s %-52s %s" % ("#", "run", "gen", "fails", "formula", "gates"))
        for r in res["ranking"][:25]:
            print("%-4d %-5s %-9d %-8d %-52s %s" % (r["rank"], r["run"], r["gen"], r["n_fails"],
                                                    r["formula"][:52], r["gates_passed"]))


if __name__ == "__main__":
    main()
