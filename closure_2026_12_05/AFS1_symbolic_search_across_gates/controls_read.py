#!/usr/bin/env python3
"""AFS1 controls' read (FROZEN_CRITERIA.md section 5, DEPARTURES D1, D2). Reads planted, scrambled and structure-control
outputs and the gate-card known answers; writes CONTROLS_READ.md and controls_read.json (the scrambled nulls N(k) used by
the real read). Never reads a real-data front or work/heldout.
A hit is a description of data, not a theory; a null applies to this grammar, these leaves and this run length only.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import json, os, sys
sys.dont_write_bytecode = True
import numpy as np
from afs1_common import *
import afs1_read as R

def planted_rms(c, d, tag):
    L = {k: d[k] for k in LEAVES}; Et = eval_expr(PLANT[tag[:2]], L); E = c["c"] * eval_expr(c["expr"], L)
    if c["wrapper"] == "W0": Et = Et + np.log10(law(d["gN"], A0["canonical"]) / d["gN"])
    return float(np.sqrt(np.mean((E - Et) ** 2)))

def main():
    out = dict(header=HEADER, planted={}, nulls={}, mutate={}, structure={}, gatecard={}); md = ["# AFS1 controls' read", "", "> " + HEADER, ""]
    dsv = load("canonical", (0, 1)); ok_all = True
    # planted, enumeration (P1, canonical)
    md += ["## Planted", "", "| engine | tag | best rms(E_found - E_true), search + validation | line | entry | RECOVERED |", "|---|---|---|---|---|---|"]
    for tag in ("P1N0", "P1N1"):
        C, info = R.enum_collect("canonical", tag); ds = load("canonical", (0,)); t = target(ds, "W3", "canonical", "planted", tag)
        C = R.evaluate(C, ds, t, "canonical", filt=False)
        best = min(C, key=lambda c: planted_rms(c, dsv, tag)) if C else None; rms = planted_rms(best, dsv, tag) if best else np.inf
        line = 1e-3 if tag.endswith("0") else 0.02; rec = rms <= line; ok_all &= rec
        out["planted"][f"enum_{tag}"] = dict(rms=rms, line=line, recovered=rec, entry=best and best["expr"], c=best and best["c"], chunks=info)
        md.append(f"| enumeration | {tag} | {rms:.3g} | {line} | `{best and best['expr']}` (c = {best and round(best['c'], 4)}) | {'YES' if rec else 'NO'} |")
    for tag in ("P1N0", "P1N1", "P2N0", "P2N1"):
        C, info = R.pysr_collect("planted", tag, "W3", "canonical"); ds = load("canonical", (0,)); t = target(ds, "W3", "canonical", "planted", tag)
        C = R.evaluate(C, ds, t, "canonical", filt=False)
        best = min(C, key=lambda c: planted_rms(c, dsv, tag)) if C else None; rms = planted_rms(best, dsv, tag) if best else np.inf
        line = 1e-3 if tag.endswith("0") else 0.02; rec = rms <= line; ok_all &= rec
        out["planted"][f"pysr_{tag}"] = dict(rms=rms, line=line, recovered=rec, entry=best and best["expr"], runs=info)
        md.append(f"| PySR | {tag} | {rms:.3g} | {line} | `{best and best['expr']}` | {'YES' if rec else 'NO'} |")
    # scrambled nulls
    md += ["", "## Scrambled nulls N(k) (best scrambled SEARCH loss at complexity <= k; the look-elsewhere correction)", ""]
    for f in FEET:
        ds = load(f, (0,))
        for kind in ("z", "c"):
            C, info = R.enum_collect(f, "scrambled"); C = [c for c in C if c["kind"] == kind]; t = target(ds, "W3", f, "scrambled")
            nf = len(R.evaluate(C, ds, t, f)); C = R.evaluate(C, ds, t, f, filt=False); N = R.null_curve(C); out["nulls"][f"enum_{kind}_W3_{f}"] = N   # D4: no filter
            md.append(f"- enumeration, {'zero-float' if kind == 'z' else 'one-float'}, {f}: {len(C)} finite entries ({nf} pass the filters) ({info['n_chunks']} chunks, {info['n_expr']:.3g} expressions); N(5) {R.null_at(N, 5):.4f}, N(9) {R.null_at(N, 9):.4f}, N(15) {R.null_at(N, 15):.4f}; loss of E = 0 on the scrambled target {class_loss(t, ds['cls']):.4f}")
            mut = sum(1 for c in C if c["loss"] <= 1e-6 * R.null_at(N, c["cx"])); out["mutate"][f"enum_{kind}_scrambled_{f}"] = mut; ok_all &= mut == 0
        for wr in ("W3", "W0"):
            C, info = R.pysr_collect("scrambled", "-", wr, f); t = target(ds, wr, f, "scrambled"); nf = len(R.evaluate(C, ds, t, f)); C = R.evaluate(C, ds, t, f, filt=False)
            N = R.null_curve(C); out["nulls"][f"pysr_{wr}_{f}"] = N   # D4: no filter
            md.append(f"- PySR {wr}, {f}: {len(C)} finite front entries ({nf} pass the filters), runs {json.dumps(info)}; N(5) {R.null_at(N, 5):.4f}, N(9) {R.null_at(N, 9):.4f}, N(15) {R.null_at(N, 15):.4f}, N(25) {R.null_at(N, 25):.4f}")
            mut = sum(1 for c in C if c["loss"] <= 1e-6 * R.null_at(N, c["cx"])); out["mutate"][f"pysr_{wr}_scrambled_{f}"] = mut; ok_all &= mut == 0
    md += ["", f"## Mutate (null margin 1e-6) on scrambled fronts: {json.dumps(out['mutate'])} (must all be 0; real fronts in the real read, D2)", ""]
    # structure controls
    md += ["## Structure-test controls", ""]
    for f in FEET:
        sc = json.load(open(os.path.join(HERE, "runs", "structure", f"scrambled_{f}.json"))); pl = json.load(open(os.path.join(HERE, "runs", "structure", f"P1N0_{f}.json")))
        a = sc["R2_val"] <= 0.05; rel = pl["relevance"]; b = rel["lm"] >= 0.02 and rel["lx"] >= 0.02 and all(rel[k] < 0.02 for k in LEAVES if k not in ("lm", "lx"))
        out["structure"][f] = dict(scrambled_R2_val=sc["R2_val"], scrambled_ok=a, planted_relevance=rel, planted_ok=b); ok_all &= a
        md.append(f"- {f}: scrambled R^2_val {sc['R2_val']:.3f} (<= 0.05: {'OK' if a else 'FAIL'}); P1 relevance {json.dumps({k: round(v, 3) for k, v in rel.items()})} (lm, lx only: {'OK' if b else 'FAIL'})")
    G = json.load(open(os.path.join(HERE, "gatecard_known.json"))); out["gatecard"] = dict(all=G["ALL"], n=len(G["checks"])); ok_all &= G["ALL"]
    md += ["", f"## Gate-card controls: {len(G['checks'])} checks, {'ALL PASS' if G['ALL'] else 'SOME FAIL'} (`gatecard_known.json`)", ""]
    nv = [k for k, v in out["planted"].items() if not v["recovered"]] + ([] if all(v["planted_ok"] for v in out["structure"].values()) else ["structure (D5)"])
    md += [f"**Engines reading NO VERDICT on real data (planted not recovered):** {nv or 'none'}.", "", "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."]
    out["ALL"] = ok_all; out["no_verdict"] = nv
    json.dump(out, open(os.path.join(HERE, "controls_read.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "CONTROLS_READ.md"), "w").write("\n".join(md) + "\n"); print("\n".join(md))

if __name__ == "__main__": main()
