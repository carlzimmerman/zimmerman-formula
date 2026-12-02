#!/usr/bin/env python3
"""RPS1 scan: form B's relativistic parameter space against data combinations (FROZEN_CRITERIA.md).

Reads the frozen gate table rps1_gates.json. Per footing (never pooled) and per scan mode, keeps every grid cell that no
pruning gate excludes. Modes (FROZEN_CRITERIA.md section 2):
  PRIMARY        frozen gates only; not_evaluated, post_hoc, owner_no_power and rule6_superseded gates do not prune;
                 a gate whose control (comparator) z exceeds z_crit has NO POWER and does not prune.
  ACTION_ONLY    as PRIMARY, plus rule6_superseded gates prune (rule 6 is not allowed to override the dust's own layout).
  CONDITIONAL_WB as PRIMARY, plus not_evaluated gates prune (the DR4 wide-binary row, no label yet). Never the verdict.
  FACE_VALUE     every gate prunes, post hoc and owner-placed NO POWER rows included; control rule still applies.
z_crit = Phi^-1(1 - alpha / (2 N)), N = number of pruning gates in that mode on that footing (look-elsewhere).
Blocks: connected components of the axis graph through pruning gates; the surviving region is the product of blocks.
Usage: python3 -B rps1_scan.py [--gates rps1_gates.json] [--out rps1_scan.json] [--mutate 1]
Exit 0 if the scan completed and checks C1 pass, 1 if a check fails.
"""
import argparse, itertools, json, math, sys
from statistics import NormalDist

N01 = NormalDist()
MODES = ["PRIMARY", "ACTION_ONLY", "CONDITIONAL_WB", "FACE_VALUE"]


def grid(ax):
    if ax["kind"] == "discrete":
        return list(ax["values"])
    lo, hi, n = ax["lo"], ax["hi"], ax["n"]
    return [round(lo + (hi - lo) * i / (n - 1), 10) for i in range(n)]


def fv(x, foot):
    return x[foot] if isinstance(x, dict) else x


# ------------------------------------------------------------------ prediction models
def law_g(gN, a0):
    """The law g^2/(a0 + g) = g_N solved for g."""
    return 0.5 * (gN + math.sqrt(gN * gN + 4.0 * a0 * gN))


def gN_from_g(g, a0):
    return g * g / (a0 + g)


def model(g, p, foot, A0):
    m = g["model"]
    if m == "kappa_direct":                       # observable is kappa itself
        return p["kappa"], 0.0
    if m == "mw_law":                             # MW radial acceleration from the law at kappa, band at kappa = 1/2
        lo, hi = fv(g["band_at_half"], foot)
        a0_half = A0[foot]
        a0 = A0[foot] * p["kappa"] / 0.5
        glo, ghi = law_g(gN_from_g(lo, a0_half), a0), law_g(gN_from_g(hi, a0_half), a0)
        return 0.5 * (glo + ghi), 0.5 * (ghi - glo)
    if m == "threshold":                          # pass (1) if axis value satisfies op threshold, else 0; or None
        x = p[g["axis"]]
        thr = fv(g["threshold"], foot)
        ok = x >= thr if g["op"] == ">=" else x <= thr
        return (1.0 if ok else 0.0), 0.0
    if m == "graded_above":                       # a lane graded only where axis >= graded_from; else not graded (None)
        if p[g["axis"]] >= fv(g["graded_from"], foot):
            return fv(g["pred"], foot), 0.0
        return None, 0.0
    if m == "slip_amp":                           # lensing amplitude relative to the law = (1 + eta)/2
        return (1.0 + p["eta"]) / 2.0, 0.0
    if m == "slip_dex":
        return math.log10((1.0 + p["eta"]) / 2.0), 0.0
    if m == "share_ratio":                        # retained fraction relative to the counted-once share
        return p["f_hot"] / g["X_ref"], 0.0
    if m == "table":                              # record words keyed by the joined axis values; 1 pass, 0 fail, None
        key = "|".join(str(p[a]) for a in g["axes"])
        row = g["table"].get(key)
        return (None if row is None else fv(row, foot)), 0.0
    if m == "fixed":                              # no axis: the lane's own z or word at the adopted point
        return fv(g["pred"], foot), 0.0
    raise ValueError(m)


def zscore(g, pred, msig, foot):
    if pred is None:
        return None
    kind = g["kind"]
    if kind == "pass_fail":
        return 0.0 if pred >= 0.5 else math.inf
    if kind == "z_given":                         # the lane printed z itself
        return abs(pred)
    o, s = fv(g["obs"], foot), fv(g["sigma"], foot)
    if kind == "band_edge":                       # QAC1's statistic: distance to the nearest band edge / sigma_obs
        return max(0.0, abs(pred - o) - msig) / s
    s = math.sqrt(s * s + msig * msig)
    return abs(pred - o) / s


def prunes(g, mode):
    if g.get("not_evaluated") and mode not in ("CONDITIONAL_WB", "FACE_VALUE"):
        return False
    if g.get("post_hoc") and mode != "FACE_VALUE":
        return False
    if g.get("owner_no_power") and mode != "FACE_VALUE":
        return False
    if g.get("rule6_superseded") and mode not in ("ACTION_ONLY", "FACE_VALUE"):
        return False
    return True


def scan(cfg, foot, mode, mutate=0):
    A0 = cfg["a0"]
    axes = {a["name"]: a for a in cfg["axes"]}
    gates = [g for g in cfg["gates"] if g["footing_use"] in ("both", foot)]
    cand = [g for g in gates if prunes(g, mode)]
    N = len(cand)
    zc = N01.inv_cdf(1 - cfg["alpha_familywise"] / (2 * max(N, 1)))
    if mutate == 1:
        zc *= 2.0
    status, active = {}, []
    for g in gates:
        cz = fv(g.get("control_z"), foot) if g.get("control_z") is not None else None
        if not prunes(g, mode):
            why = [k for k in ("not_evaluated", "post_hoc", "owner_no_power", "rule6_superseded") if g.get(k)]
            status[g["id"]] = "REPORTED, DOES NOT PRUNE IN THIS MODE (" + ", ".join(why) + ")"
        elif cz is not None and cz > zc:
            status[g["id"]] = f"NO POWER (comparator fails, z {cz:.2f} > {zc:.2f})"
        else:
            status[g["id"]] = "PRUNES"
            active.append(g)
    adopted = dict(cfg["adopted"])
    # gate z at the adopted point, every gate (report)
    at_adopted = {}
    for g in gates:
        pr, ms = model(g, adopted, foot, A0)
        z = zscore(g, pr, ms, foot)
        at_adopted[g["id"]] = None if z is None else (round(z, 3) if math.isfinite(z) else "FAIL (word)")
    # blocks
    parent = {n: n for n in axes}

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x
    for g in active:
        for a, b in zip(g["axes"], g["axes"][1:]):
            parent[find(a)] = find(b)
    blocks = {}
    for n in axes:
        blocks.setdefault(find(n), []).append(n)
    out_blocks, words, fixed_fail = [], {}, []
    for g in active:
        if not g["axes"]:
            z = at_adopted[g["id"]]
            if z == "FAIL (word)" or (isinstance(z, float) and z > zc):
                fixed_fail.append(g["id"])
    empty = bool(fixed_fail)
    for members in blocks.values():
        bg = [g for g in active if g["axes"] and set(g["axes"]) <= set(members)]
        grids = [grid(axes[m]) for m in members]
        surv, killers, total = [], {}, 0
        if bg:
            for combo in itertools.product(*grids):
                total += 1
                p = dict(adopted)
                p.update(dict(zip(members, combo)))
                dead = None
                for g in bg:
                    pr, ms = model(g, p, foot, A0)
                    z = zscore(g, pr, ms, foot)
                    if z is not None and z > zc:
                        dead = g["id"]
                        break
                if dead is None:
                    surv.append(combo)
                else:
                    killers[dead] = killers.get(dead, 0) + 1
        proj = {}
        for i, m in enumerate(members):
            gv = grids[i]
            if not bg:
                words[m] = "UNTOUCHED"
                continue
            vals = sorted(set(c[i] for c in surv), key=lambda v: gv.index(v))
            proj[m] = {"n_surv": len(vals), "n_grid": len(gv), "min": vals[0] if vals else None,
                       "max": vals[-1] if vals else None,
                       "values": vals if axes[m]["kind"] == "discrete" else None}
            if not vals:
                words[m] = "EMPTY"
            elif axes[m]["kind"] == "discrete":
                words[m] = "SURVIVING " + str(vals) if len(vals) < len(gv) else "OPEN (every value survives)"
            elif vals[0] == gv[0] or vals[-1] == gv[-1]:
                side = ("low" if vals[0] == gv[0] else "") + (" and " if vals[0] == gv[0] and vals[-1] == gv[-1]
                                                                  else "") + ("high" if vals[-1] == gv[-1] else "")
                words[m] = f"OPEN ({side} edge survives; surviving {vals[0]} .. {vals[-1]})"
            else:
                frac = len(vals) / len(gv)
                words[m] = ("PINNED" if frac <= cfg["pinned_fraction"] else "BOUNDED, NOT PINNED") + \
                    f" (surviving {vals[0]} .. {vals[-1]}, {frac:.3f} of the grid)"
        if bg and not surv:
            empty = True
        if bg:
            out_blocks.append({"axes": members, "gates": [g["id"] for g in bg], "cells": total,
                               "surviving": len(surv), "killers": killers, "projection": proj})
    touched = [w for w in words.values() if w != "UNTOUCHED"]
    if empty:
        verdict = "EMPTY"
    elif touched and all(w.startswith("PINNED") for w in touched):
        verdict = "PINNED"
    else:
        verdict = "OPEN"
    adopted_killers = [gid for gid, z in at_adopted.items()
                       if any(g["id"] == gid for g in active) and (z == "FAIL (word)" or (isinstance(z, float) and z > zc))]
    return {"footing": foot, "mode": mode, "z_crit": round(zc, 4), "n_pruning_candidates": N, "gate_status": status,
            "z_at_adopted": at_adopted, "adopted_point_killed_by": adopted_killers, "fixed_gate_fails": fixed_fail,
            "blocks": out_blocks, "axis_words": words, "verdict": verdict}


def check_c1(cfg, res):
    """C1: at the adopted point the engine must reproduce each source lane's printed z / word (cfg 'c1_expect')."""
    bad = []
    for r in res:
        if r["mode"] != "FACE_VALUE":
            continue
        for gid, exp in cfg["c1_expect"].items():
            e = exp.get(r["footing"]) if isinstance(exp, dict) else exp
            if e is None:
                continue
            got = r["z_at_adopted"].get(gid)
            if isinstance(e, str):
                ok = (got == "FAIL (word)") == (e == "FAIL") and got is not None
            else:
                val, tol = e
                ok = isinstance(got, (int, float)) and abs(got - val) <= tol
            if not ok:
                bad.append((r["footing"], gid, e, got))
    return bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gates", default="rps1_gates.json")
    ap.add_argument("--out", default="rps1_scan.json")
    ap.add_argument("--mutate", type=int, default=0)
    a = ap.parse_args()
    cfg = json.load(open(a.gates))
    res = [scan(cfg, f, m, a.mutate) for m in MODES for f in cfg["footings"]]
    bad = check_c1(cfg, res)
    json.dump({"results": res, "c1_failures": bad}, open(a.out, "w"), indent=1, default=str)
    print("RPS1 scan. kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing.")
    for r in res:
        print(f"\n=== {r['mode']} / {r['footing']}: VERDICT {r['verdict']}  (z_crit {r['z_crit']}, "
              f"{r['n_pruning_candidates']} pruning candidates)")
        for gid, st in r["gate_status"].items():
            print(f"  gate {gid:<22} {st}; z at adopted point: {r['z_at_adopted'][gid]}")
        for b in r["blocks"]:
            print(f"  block {b['axes']}: {b['surviving']} / {b['cells']} cells survive; killed by {b['killers']}")
        for m, w in r["axis_words"].items():
            print(f"  axis {m:<16} {w}")
        print(f"  adopted point killed by: {r['adopted_point_killed_by'] or 'none'}; fixed-point gate fails: "
              f"{r['fixed_gate_fails'] or 'none'}")
    print("\nC1 (engine reproduces each lane at the adopted point):", "PASS" if not bad else f"FAIL {bad}")
    sys.exit(0 if not bad else 1)


if __name__ == "__main__":
    main()
