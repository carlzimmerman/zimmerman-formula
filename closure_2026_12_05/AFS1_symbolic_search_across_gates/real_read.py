#!/usr/bin/env python3
"""AFS1 real read, once (FROZEN_CRITERIA.md sections 6, 7; DEPARTURES D2). Refuses unless CONTROLS_READ.md is committed.
Mutate on the real fronts first (D2); then A1 (beats the scrambled null by the frozen margin) and A2 (validation);
Pareto fronts with the incumbent's position; names the candidates for the held-out read in REAL_READ.md / real_read.json.
Never opens work/heldout. A hit is a description of data, not a theory; a null applies to this grammar, these leaves and
this run length only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import json, os, subprocess, sys
sys.dont_write_bytecode = True
import numpy as np
from afs1_common import *
import afs1_read as R

def committed(path):
    rel = os.path.relpath(path, REPO); a = subprocess.run(["git", "ls-files", "--error-unmatch", rel], cwd=REPO, capture_output=True)
    b = subprocess.run(["git", "diff", "--quiet", "HEAD", "--", rel], cwd=REPO); return a.returncode == 0 and b.returncode == 0

def dl(loss, cx, floats, ncls=7): return (50 * ncls / 2) * np.log2(max(loss, 1e-12) / 1e-4) + 4 * cx + 32 * floats

def main():
    if not committed(os.path.join(HERE, "CONTROLS_READ.md")): sys.exit("REFUSED: CONTROLS_READ.md is not committed")
    if os.path.exists(os.path.join(HERE, "REAL_READ.md")) and committed(os.path.join(HERE, "REAL_READ.md")): sys.exit("REFUSED: the real read is done once")
    CR = json.load(open(os.path.join(HERE, "controls_read.json"))); nv = set(CR["no_verdict"])
    out = dict(header=HEADER, feet={}); md = ["# AFS1 real read (once)", "", "> " + HEADER, ""]; allc = []
    for f in FEET:
        ds = load(f, (0,)); dv = load(f, (1,)); F = out["feet"][f] = dict(incumbent={}, engines={})
        for wr in ("W3", "W0"):
            ts = target(ds, wr, f); tv = target(dv, wr, f)
            F["incumbent"][wr] = dict(search=class_loss(np.log10(ds["gobs"] / ds["inc"]), ds["cls"]), val=class_loss(np.log10(dv["gobs"] / dv["inc"]), dv["cls"]),
                                      bare_law_search=class_loss(np.log10(ds["gobs"] / law(ds["gN"], A0[f])), ds["cls"]), bare_law_val=class_loss(np.log10(dv["gobs"] / law(dv["gN"], A0[f])), dv["cls"]))
        inc = F["incumbent"]["W3"]
        md += [f"## {f}", "", f"Incumbent (form B with rules 5 and 6) class-equal loss: SEARCH {inc['search']:.4f}, VALIDATION {inc['val']:.4f}; the bare law (E = 0): {inc['bare_law_search']:.4f} / {inc['bare_law_val']:.4f}.", ""]
        groups = []
        for kind in ("z", "c"):
            C, info = R.enum_collect(f, "real"); groups.append((f"enum_{kind}", "W3", [c for c in C if c["kind"] == kind], CR["nulls"][f"enum_{kind}_W3_{f}"], "enum_P1N0" in nv or "enum_P1N1" in nv, info))
        for wr in ("W3", "W0"):
            C, info = R.pysr_collect("real", "-", wr, f); groups.append((f"pysr_{wr}", wr, C, CR["nulls"][f"pysr_{wr}_{f}"], any(k.startswith("pysr") for k in nv), info))
        for name, wr, C, Nraw, noverd, info in groups:
            N = {int(k): v for k, v in Nraw.items()}; ts = target(ds, wr, f); tv = target(dv, wr, f)
            C = R.evaluate(C, ds, ts, f); mut = sum(1 for c in C if c["loss"] <= 1e-6 * R.null_at(N, c["cx"]))
            if mut: sys.exit(f"REFUSED: mutate returned {mut} entries on {name} {f}")
            Lv = {k: dv[k] for k in LEAVES}; incv = F["incumbent"][wr]["val"]
            for c in C:
                Ev = c["c"] * eval_expr(c["expr"], Lv); c["loss_val"] = class_loss(tv - Ev, dv["cls"]) if np.all(np.isfinite(Ev)) else np.inf
                c["null"] = R.null_at(N, c["cx"]); c["A1"] = bool(c["loss"] <= 0.9 * c["null"]); c["A2"] = bool(c["A1"] and c["loss_val"] <= 1.25 * c["loss"] and c["loss_val"] < incv)
                c["DL"] = dl(c["loss"], c["cx"], c["floats"]); c["foot"] = f; c["group"] = name; c["no_verdict"] = noverd
            fr = R.pareto(C); frv = R.pareto(C, "loss_val")
            F["engines"][name] = dict(info=info, n=len(C), n_A1=sum(c["A1"] for c in C), n_A2=sum(c["A2"] for c in C), no_verdict=noverd,
                                      front=[{k: c[k] for k in ("cx", "floats", "loss", "loss_val", "null", "A1", "A2", "expr", "c")} for c in fr],
                                      front_val=[{k: c[k] for k in ("cx", "loss_val", "expr")} for c in frv])
            md += [f"### {name} ({wr}) {'NO VERDICT (planted not recovered)' if noverd else ''}", "", f"{len(C)} entries after filters; A1 (<= 0.9 x null) {F['engines'][name]['n_A1']}; A1 and A2 {F['engines'][name]['n_A2']}.", "",
                   "| complexity | floats | SEARCH loss | VALIDATION loss | null N(k) | A1 | A2 | expression (c) |", "|---|---|---|---|---|---|---|---|"]
            for c in fr: md.append(f"| {c['cx']} | {c['floats']} | {c['loss']:.4f} | {c['loss_val']:.4f} | {c['null']:.4f} | {'yes' if c['A1'] else 'no'} | {'yes' if c['A2'] else 'no'} | `{c['expr']}` ({c['c']:.4g}) |")
            md.append(""); allc += [c for c in C if c["A2"] and not noverd]
        st = json.load(open(os.path.join(HERE, "runs", "structure", f"real_{f}.json"))); F["structure"] = st
        md += ["### Structure tests (interpolant)", "", f"R^2_val {st['R2_val']:.3f}; relevance {json.dumps({k: round(v, 3) for k, v in st['relevance'].items()})}",
               f"separability {json.dumps({k: (round(v['S'], 3), v['SEPARABLE']) for k, v in st['separability'].items()})}",
               f"one-dimensional {st['compositionality']['ONE_DIMENSIONAL']} (eigen shares {[round(x, 3) for x in st['compositionality']['eig_share'][:3]]}; first direction {st['compositionality']['first_direction']})",
               f"pairs depending on a difference: {[k for k, v in st['symmetry'].items() if v['depends_on_difference']]}; on a sum: {[k for k, v in st['symmetry'].items() if v['depends_on_sum']]}", ""]
    seen = {};
    for c in sorted(allc, key=lambda c: c["loss_val"]):
        key = (c["expr"], c["wrapper"], round(c["c"], 12))
        if key not in seen: seen[key] = c
    named = list(seen.values())[:20]
    out["candidates"] = [{k: c[k] for k in ("engine", "group", "kind", "expr", "c", "wrapper", "cx", "floats", "loss", "loss_val", "null", "DL", "foot")} for c in named]
    md += ["## Candidates named for the held-out read (A1 and A2 on either footing; at most 20 by validation loss)", ""]
    if not named: md.append("**None.** No entry of any engine passes A1 and A2 on either footing: the held-out read grades the incumbent only.")
    for i, c in enumerate(named, 1): md.append(f"{i}. [{c['group']}, {c['foot']}] `{c['expr']}` c = {c['c']:.6g}, complexity {c['cx']}, floats {c['floats']}, SEARCH {c['loss']:.4f}, VALIDATION {c['loss_val']:.4f}, null {c['null']:.4f}")
    md += ["", "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."]
    json.dump(out, open(os.path.join(HERE, "real_read.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "REAL_READ.md"), "w").write("\n".join(md) + "\n")
    print("\n".join(md[-30:]))

if __name__ == "__main__": main()
