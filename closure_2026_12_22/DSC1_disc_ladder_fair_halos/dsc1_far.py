#!/usr/bin/env python3
"""DSC1 addendum A1: giants measured far out. python3 -B dsc1_far.py. Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys; sys.dont_write_bytecode = True
import dsc1 as D, apf1 as P, numpy as np
if not D.ok(): sys.exit("rules not committed")
S = P.Out(); R = {}; keep = ("n", "r", "V", "eV", "st", "gs", "Ms", "Mg", "inc", "einc", "eD")
def table(ms=10.8, r0=30, lo=30, hi=90, star=1.0, sp=True):
    s = P.sparc(lo, hi); a = D.apertif(1.0); L = []
    for T, es, on in ((s, 0.10, sp), (a, 0.15, True)):
        k = (np.log10(T["Ms"]) >= ms) & (T["r"] >= r0) & (T["inc"] >= lo) & on; N = int(k.sum())
        if N: L.append(dict({q: np.asarray(T[q])[k] for q in keep}, rung=np.full(N, "F"), es=np.full(N, es), eg=np.full(N, 0.05)))
    T = {k: np.concatenate([l[k] for l in L]) for k in L[0]}; T["Ms"] = T["Ms"] * star; T["st"] = T["st"] * star; return T
def show(T, lab, ft):
    a = P.A0[ft]; o = {}; q = T["rung"][0]
    for m in ("law",) + D.FAIR: f = D.fit(T, m, a); o[m] = dict(f["rung"][q], own=f["own"][q])
    R[f"{ft}|{lab}"] = o; S(f"  [{ft:9s}] {lab:30s} {len(T['n']):3d}: " + "; ".join(f"{m} {v['A']:+.3f} +- {v['chance']:.3f} +- {v['shared']:.3f} ({v['z']:+.1f}) {v['word']}" for m, v in o.items()))
if __name__ == "__main__":
    H = D.rungs(picked=True); H = {k: v[H["rung"] == "H"] for k, v in H.items()}
    for ft in P.A0:
        show(table(), "F, frozen", ft); show(H, "H, speed-picked, frozen", ft)
        for lab, kw in (("F without SPARC", dict(sp=False)), ("F at tilt 40 to 80", dict(lo=40, hi=80)), ("F, star mass from 1e11", dict(ms=11.0)), ("F, stars x0.8", dict(star=0.8)), ("F, stars x1.25", dict(star=1.25))): show(table(**kw), lab, ft)
    D.save(R, S, "dsc1_far")
