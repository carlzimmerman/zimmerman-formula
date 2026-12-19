#!/usr/bin/env python3
"""cf_lib -- shared helpers for CLICK FRONTIER AUDIT (2026-12-19).

Read-only over the record:
  * pinned grader/engine are imported from
    qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/ (never edited);
  * `grading.sealed_rule` is swapped in-process for the D14-corrected rule, exactly as
    deepseek_push/AGENTS_2026_12_17_CLICK_D14/d14_click_runner.py does it (so every number
    here is on the same rule the v24/v25/v26/v28 halls were produced under);
  * the four run dirs are read, never written.

A click is a CANDIDATE for a frozen lane, never a result.  This module adopts nothing and
moves no gate word.

Vocabulary used by the audit
----------------------------
null-free test : (A) sealed<law, (B) sealed<family_means, (D) every |z|<=2, and the datum
                 tests of the non-sealable families (G13a level, G2 band).  All of these
                 are computable from the hall entry + state.pkl.
(C)            : sealed < 0.8*null_SEALED.  Needs the *null genome that was best at that
                 generation*, which the engine does not store (state.pkl keeps only the
                 current null population).  Where it cannot be reconstructed the audit
                 reports C = None and says so; it never guesses.
"""
import json
import math
import os
import pickle
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
PIN = os.path.join(ROOT, "qwen_4_push", "AGENTS_2026_12_12", "QW11_MONKEY_REPIN", "pinned")
RUNS = os.path.join(ROOT, "qwen_4_push", "QW_MONKEY_LAB", "click_runs_v4")
RUN_NAMES = ["v24", "v25", "v26", "v28"]
FOOTINGS = ("canonical", "alt")

if PIN not in sys.path:
    sys.path.insert(0, PIN)

import grading as G  # noqa: E402
import click_engine_v3 as E  # noqa: E402


# ---------------------------------------------------------------- the D14-corrected rule
def corrected_rule(tab, f, families, pred, split, perm, null_pred=None):
    """grading.sealed_rule with the sealed quantities on the sealed rows (D14).

    Byte-for-byte the rule of deepseek_push/AGENTS_2026_12_17_CLICK_D14/d14_click_runner.py.
    """
    masks = {k: G.fmask(tab, k) for k in families}
    sealable = [k for k in families if (masks[k] & split).sum() > 0]
    ms = {k: masks[k] & split for k in sealable}                     # <- the D14 correction
    n_sealed = {k: int((masks[k] & split).sum()) for k in sealable}
    S = G.mean_fam_chi2(pred, tab, ms) if sealable else float("nan")
    law = G.law_alone(tab, ms) if sealable else float("nan")
    fam = G.family_mean_bar(tab, {k: masks[k] for k in sealable}, split) if sealable else float("nan")
    z = G.fam_z(tab, {k: masks[k] for k in sealable}, split, pred) if sealable else {}
    if null_pred is not None and sealable:
        null_S = G.mean_fam_chi2(null_pred, G._with_y(tab, tab.y[perm]), ms)
    else:
        null_S = None
    dec = G.decide(S, law, fam, null_S, z) if sealable else dict(
        A_sealed_lt_law=False, B_sealed_lt_fammean=False, C_sealed_lt_08_nullsealed=False,
        D_family_z_ok=False, pass_=False)
    return dict(footing=f, sealed=S, law_alone=law, family_means=fam, null_sealed=null_S,
                family_z=z, n_sealed=n_sealed, **dec)


G.sealed_rule = corrected_rule
E.G = G


# ---------------------------------------------------------------- show()-string parsing
_UN = ("neg", "log", "exp", "sqrt", "tanh", "sq")
_BI = ("add", "sub", "mul", "div", "min", "max")


def parse_show(s):
    """Parse the engine's show() string back into the engine's own tuple tree.

    show() is the only formula form stored in the hall; this is the exact inverse for the
    grammar show() can emit (vars, numbers, unary names, binary names).
    """
    s = s.strip()
    if s in G.VARS:
        return ("v", s)
    try:
        return ("c", float(s))
    except ValueError:
        pass
    name, rest = s.split("(", 1)
    assert rest.endswith(")"), s
    inner = rest[:-1]
    parts, depth, cur = [], 0, ""
    for ch in inner:
        if ch == "," and depth == 0:
            parts.append(cur)
            cur = ""
            continue
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        cur += ch
    parts.append(cur)
    parts = [p.strip() for p in parts]
    name = name.strip()
    if name in _UN:
        return ("u", name, parse_show(parts[0]))
    if name in _BI:
        return ("b", name, parse_show(parts[0]), parse_show(parts[1]))
    raise ValueError("unknown node %r" % name)


# ---------------------------------------------------------------- run I/O
def hall_path(run):
    return os.path.join(RUNS, run, "hall_of_fame.jsonl")


def load_hall(run):
    p = hall_path(run)
    if not os.path.exists(p):
        return []
    return [json.loads(l) for l in open(p) if l.strip()]


def load_state(run):
    return pickle.load(open(os.path.join(RUNS, run, "state.pkl"), "rb"))


def load_config(run):
    p = os.path.join(RUNS, run, "run_config.json")
    return json.load(open(p)) if os.path.exists(p) else {}


# ---------------------------------------------------------------- per-family decomposition
def fam_components(tab, fam, pred, split, perm=None, null_pred=None):
    """(A),(B),(D) for ONE family, on the sealed rows -- diagnostics only.

    The rule itself is aggregate (mean over families); these per-family numbers are what the
    audit uses to say *which family* carries a failure.  family_mean uses the weighted mean of
    the SEARCH half (grading.family_mean_bar), never of the sealed rows.
    """
    m = G.fmask(tab, fam)
    sm = m & split
    qm = m & (~split)
    out = dict(n_sealed=int(sm.sum()), n_search=int((qm & tab.train).sum()))
    if sm.sum() == 0:
        return out
    out["sealed"] = float(np.mean((tab.y[sm] - pred[sm]) ** 2 / tab.sig2[sm]))
    out["law"] = float(np.mean(tab.y[sm] ** 2 / tab.sig2[sm]))
    w = 1.0 / tab.sig2[qm]
    mu = float(np.sum(w * tab.y[qm]) / np.sum(w))
    out["fam_mean"] = float(np.mean((tab.y[sm] - mu) ** 2 / tab.sig2[sm]))
    r = (tab.y[sm] - pred[sm]) / np.sqrt(tab.sig2[sm])
    out["z"] = float(np.mean(r) * math.sqrt(sm.sum()))
    out["A"] = bool(out["sealed"] < out["law"])
    out["B"] = bool(out["sealed"] < out["fam_mean"])
    out["D"] = bool(abs(out["z"]) <= 2.0)
    out["pass_family"] = bool(out["A"] and out["B"] and out["D"])
    if null_pred is not None and perm is not None:
        out["null_sealed"] = float(np.mean(
            (tab.y[perm][sm] - null_pred[sm]) ** 2 / tab.sig2[sm]))
    return out


# ---------------------------------------------------------------- one entry, both footings
def _sig(x, n=15):
    """Round to n SIGNIFICANT digits (float) -- for knife-edge ratios."""
    if x is None:
        return None
    v = float(x)
    return None if not np.isfinite(v) else float("%.*g" % (n, v))


def _r(x, n=6):
    if x is None:
        return None
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    try:
        v = float(x)
    except (TypeError, ValueError):
        return x
    if not np.isfinite(v):
        return str(v)
    return round(v, n)


def evaluate_entry(entry, st, tabs, gate_families=None, do_gates=True):
    """Re-evaluate one hall entry with the corrected rule, on BOTH footings.

    `family set for the click` = click_engine_v3.TARGET_DEFS[entry['target']]  (SPARC included
    where the target contains it -- this is the click definition, not the gate card).

    (a, b) are refit per footing on that footing's search half of the *target's* families --
    exactly what grade_entry does (`fit_ab`), so the number is reproducible from state.pkl.
    """
    tg = entry["target"]
    fams = E.TARGET_DEFS[tg]
    tree = parse_show(entry["formula"])
    out = dict(run=entry.get("_run"), gen=entry["gen"], key=entry["key"], target=tg,
               footing=entry["footing"], formula=entry["formula"], size=entry["size"],
               search=_r(entry["search"]), null_search=_r(entry["null_search"]),
               stored=dict(a=_r(entry["a"], 9), b=_r(entry["b"], 9), sealed=_r(entry["sealed"]),
                           law_alone=_r(entry["law_alone"]),
                           family_means=_r(entry["family_means"]),
                           null_sealed=_r(entry["null_sealed"]),
                           A=entry["A"], B=entry["B"], C=entry["C"], D=entry["D"],
                           pass_this_footing=entry["pass_this_footing"],
                           gates_passed=entry["gates_passed"]))
    foot = {}
    for f in FOOTINGS:
        tab = tabs[f]
        split = np.array(st["split"][f])
        perm = np.array(st["shuffle"][f])
        ab = E.fit_ab(tab, fams, split, tree)
        raw = E.ev(tree, tab.X)
        pred = E.pred_of(tree, ab, tab.X)
        stf = corrected_rule(tab, f, fams, pred, split, perm, None)   # C = None: null not stored
        datum = G.datum_tests(tab, f, fams, raw)
        per_fam = {k: fam_components(tab, k, pred, split) for k in fams}
        n_datum = len(datum)
        n_datum_pass = sum(1 for d in datum.values() if d["passed"])
        tests = [stf["A_sealed_lt_law"], stf["B_sealed_lt_fammean"], stf["D_family_z_ok"]]
        fails = [n for n, ok in (("A", tests[0]), ("B", tests[1]), ("D", tests[2])) if not ok]
        fails += [n for n, d in datum.items() if not d["passed"]]
        foot[f] = dict(
            ab=[_r(ab[0], 9), _r(ab[1], 9)],
            A=bool(stf["A_sealed_lt_law"]), B=bool(stf["B_sealed_lt_fammean"]),
            D=bool(stf["D_family_z_ok"]), C=None,
            sealed=_r(stf["sealed"], 12), law_alone=_r(stf["law_alone"], 12),
            family_means=_r(stf["family_means"], 12), n_sealed=_r(stf["n_sealed"]),

            family_z={k: _r(v) for k, v in stf["family_z"].items()},
            z_max=_r(max([abs(v) for v in stf["family_z"].values()]) if stf["family_z"] else None),
            n_fam_pass=sum(1 for k in per_fam if per_fam[k].get("pass_family")),
            n_fam=len(per_fam),
            per_family={k: {kk: _r(vv) for kk, vv in v.items()} for k, v in per_fam.items()},
            datum={k: {kk: _r(vv) for kk, vv in v.items()} for k, v in datum.items()},
            datum_pass={k: bool(v["passed"]) for k, v in datum.items()},
            n_datum=n_datum, n_datum_pass=n_datum_pass,
            raw_at_g2=_r(float(raw[G.fmask(tab, "G2")][0])),
            raw_at_g13a=_r(float(raw[G.fmask(tab, "G13a")][0])),
            fails=fails, n_fails=len(fails),
            # deficit ratios: 1.0 is the boundary for A, B; 1.0 for D on |z|/2
            # 15 significant digits: a 1e-12 knife-edge (B) pass must stay resolvable.
            # margin = 1 - ratio; ratio < 1 means the test passes.
            deficit=dict(A_ratio=_sig(stf["sealed"] / stf["law_alone"] if stf["law_alone"] else None),
                         B_ratio=_sig(stf["sealed"] / stf["family_means"]
                                      if stf["family_means"] else None),
                         D_ratio=_sig((max([abs(v) for v in stf["family_z"].values()]) / 2.0)
                                      if stf["family_z"] else None)))
    out["click"] = dict(families=fams, footings=foot,
                        n_fails=foot["canonical"]["n_fails"] + foot["alt"]["n_fails"],
                        fails=sorted({("canonical", x) for x in foot["canonical"]["fails"]} |
                                     {("alt", x) for x in foot["alt"]["fails"]}),
                        pass_nullfree_both=bool(foot["canonical"]["n_fails"] == 0 and
                                                foot["alt"]["n_fails"] == 0),
                        C_known={"canonical": False, "alt": entry["footing"] == "alt" and entry["C"]})
    if do_gates:
        gates = {}
        gf = gate_families or G.GATES
        for g in G.GATE_ORDER:
            gfam = gf[g]
            per = {}
            for f in FOOTINGS:
                tab = tabs[f]
                split = np.array(st["split"][f])
                ab = E.fit_ab(tab, fams, split, tree)      # target-family refit, as grade_entry
                raw = E.ev(tree, tab.X)
                pred = E.pred_of(tree, ab, tab.X)
                stg = corrected_rule(tab, f, gfam, pred, split, perm, None)
                datum = G.datum_tests(tab, f, gfam, raw)
                per_fam = {k: fam_components(tab, k, pred, split) for k in gfam}
                stored = entry["gates"][g]["per_footing"][f]["pass_all"]
                fails = [n for n, ok in (("A", stg["A_sealed_lt_law"]),
                                         ("B", stg["B_sealed_lt_fammean"]),
                                         ("D", stg["D_family_z_ok"])) if not ok]
                fails += [n for n, d in datum.items() if not d["passed"]]
                binding = list(fails)
                if not fails and not stored:
                    binding = ["C"]              # everything null-free passes -> C is the blocker
                per[f] = dict(pass_all=bool(stored), A=bool(stg["A_sealed_lt_law"]),
                              B=bool(stg["B_sealed_lt_fammean"]), D=bool(stg["D_family_z_ok"]),
                              datum={k: bool(v["passed"]) for k, v in datum.items()},
                              z={k: _r(v) for k, v in stg["family_z"].items()},
                              n_fam_pass=sum(1 for k in per_fam if per_fam[k].get("pass_family")),
                              n_fam=len(per_fam), binding=binding)
            gates[g] = dict(passed=bool(entry["gates"][g]["passed"]),
                            n_fam_pass_both=per["canonical"]["n_fam_pass"] + per["alt"]["n_fam_pass"],
                            n_fam=per["canonical"]["n_fam"] + per["alt"]["n_fam"],
                            per_footing=per)
        out["gates"] = gates
        out["gates_passed_names"] = [g for g in G.GATE_ORDER if entry["gates"][g]["passed"]]
    return out


def summarise_run(run, ents, st):
    by_key = {}
    for e in ents:
        k = e["key"]
        d = by_key.setdefault(k, dict(n=0, best_search=None, best_gen=None, best_formula=None,
                                      gates_max=0, gates_forms=[], pass_this=0,
                                      null_searches=[], formulas=[]))
        d["n"] += 1
        d["formulas"].append(dict(gen=e["gen"], formula=e["formula"], search=_r(e["search"]),
                                  gates_passed=e["gates_passed"],
                                  pass_this_footing=e["pass_this_footing"]))
        d["null_searches"].append(_r(e["null_search"]))
        if d["best_search"] is None or e["search"] < d["best_search"]:
            d["best_search"] = _r(e["search"])
            d["best_gen"] = e["gen"]
            d["best_formula"] = e["formula"]
            d["best_null_search"] = _r(e["null_search"])
        if e["gates_passed"] > d["gates_max"]:
            d["gates_max"] = e["gates_passed"]
            d["gates_forms"] = [dict(gen=e["gen"], formula=e["formula"],
                                     gates=[g for g in G.GATE_ORDER if e["gates"][g]["passed"]])]
        elif e["gates_passed"] == d["gates_max"] and e["gates_passed"] > 0:
            d["gates_forms"].append(dict(gen=e["gen"], formula=e["formula"],
                                         gates=[g for g in G.GATE_ORDER if e["gates"][g]["passed"]]))
        if e["pass_this_footing"]:
            d["pass_this"] += 1
    return dict(run=run, state_gen=int(st["gen"]), state_evals=int(st["evals"]),
                state_seed=st.get("seed"), n_hall=len(ents),
                keys={k: by_key[k] for k in sorted(by_key)})
