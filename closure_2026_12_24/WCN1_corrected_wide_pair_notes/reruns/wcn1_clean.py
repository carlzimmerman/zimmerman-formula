#!/usr/bin/env python3
"""The clean third of the registered pairs (lowest larger RUWE), the subset the Gaia DR5 registration DR5PRE1 is about, with the repairs of WCN1. Frozen command line, one process a case.
python3 -B wcn1_clean.py -> wcn1_clean.json, wcn1_clean.out.  After the fact, information only; canonical and alt never pooled."""
import sys; sys.dont_write_bytecode = True
import csv, json, multiprocessing as mp, os
import numpy as np
import wcn1_draw as R
W, D, Q = R.W, R.D, R.Q


def run(a): name, o = a; p = os.path.join(Q.BIG, f"clean_{name}.csv"); z = W.cli(o, p); os.remove(p); return name, {f: [z[f]["g"], z[f]["s"]] for f in W.FOOTS}


if __name__ == "__main__":
    t = np.load(os.path.join(Q.ROOT, "_external_data", "wbm_shared", "trials_U.npz")); f = ("parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "ra", "dec", "bp_rp", "radial_velocity", "radial_velocity_error", "ruwe")
    m = t["reg"]; st = D.stars("U", t["i1"][m], t["i2"][m], f); n = int(m.sum()); r = np.maximum(st["ruwe1"], st["ruwe2"]); r = np.where(np.isfinite(r), r, np.inf); edge = np.sort(r)[int(np.ceil(n / 3)) - 1]; k = r <= edge
    bi = {int(x["source_id"]): float(x["tentative_parallax_bias"]) for x in csv.DictReader(open(W.BIAS))}; own = {q: np.array([bi[int(i)] for i in st["source_id" + q]]) for q in "12"}; z0 = {q: np.zeros(n) for q in "12"}; jobs = []
    for name, b, v in (("as registered", z0, False), ("parallax", own, False), ("motions", z0, True), ("both", own, True)):
        e = D.pairs(st, b, vector=v); jobs += [(name, {c: e[c][k] for c in W.COLS})]
        if name in ("as registered", "both"): jobs += [(name + ", the other two thirds", {c: e[c][~k] for c in W.COLS})]
    with mp.get_context("fork").Pool(3) as P: o = dict(P.map(run, jobs, chunksize=1))
    out = {"pairs": n, "clean": int(k.sum()), "edge": float(edge), "published": {"canonical": [1.065, .065], "alt": [1.0775, .059]}, "fits": o}; json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "wcn1_clean.json"), "w"), indent=1)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "wcn1_clean.out"), "w") as F:
        for s in [f"{n} registered pairs, {int(k.sum())} in the clean third (larger RUWE up to {edge:.4f}; the DR4 edge on record is 1.0127)"] + [f"{a:40s} canonical {b['canonical'][0]:.4f} +- {b['canonical'][1]:.4f}   alt {b['alt'][0]:.4f} +- {b['alt'][1]:.4f}" for a, b in o.items()]: print(s); print(s, file=F)
