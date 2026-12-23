#!/usr/bin/env python3
"""DSC1 after the fact, decides nothing: halos made fairer still. The star masses are MEASURED with error; at the steep giant end that makes halo forecasts too fast.
The mean halo mass is therefore taken at given measured star mass: the relation's own scatter and the measuring error (0.10 SPARC, 0.15 others) together. python3 -B dsc1_fairer.py
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, math; sys.dont_write_bytecode = True
import dsc1 as D, dsc1_far as X, apf1 as P, numpy as np
S = P.Out(); R = {}; plain = D.fore; TWO = {m: {e: D.averaged(D.Q.SH[m], math.hypot(s, e)) for e in (0.10, 0.15)} for m, s in (("moster", 0.15), ("behroozi", 0.218))}
def fore(T, model, a0, **k):
    if model not in TWO: return plain(T, model, a0, **k)
    o = np.empty(len(T["r"])); keep = D.TAB[model]
    for e in (0.10, 0.15):
        j = np.isclose(T["es"], e)
        if j.any(): D.TAB[model] = TWO[model][e]; o[j] = plain({q: v[j] for q, v in T.items()}, model, a0, **k)
    D.TAB[model] = keep; return o
D.fore = fore; rng = np.random.default_rng(41); S("mean log halo mass at measured star mass 10.5, 11, 11.3, 11.6: " + "; ".join(f"{m} scatter only {' '.join(f'{np.interp(x, *D.TAB[m]):.2f}' for x in (10.5, 11, 11.3, 11.6))}, with measuring error 0.10 {' '.join(f'{np.interp(x, *TWO[m][0.10]):.2f}' for x in (10.5, 11, 11.3, 11.6))}" for m in TWO))
F = X.table(); T = D.rungs()
for ft in P.A0:
    a = P.A0[ft]
    for lab, t in (("all rungs", T), ("without SPARC", {k: v[T["rung"] != "S"] for k, v in T.items()})):
        l = D.fit(t, "law", a); law = [D.fake(rng, t, "law", a, l["own"]) for _ in range(30)]; l0 = [D.fit(q, "law", a)["m2"] for q in law]
        for m in TWO: f = D.fit(t, m, a); G = f["m2"] - l["m2"]; gl = np.percentile([D.fit(q, m, a)["m2"] - v for q, v in zip(law, l0)], [2.5, 97.5]); gh = np.percentile([D.fit(q, m, a)["m2"] - D.fit(q, "law", a)["m2"] for q in (D.fake(rng, t, m, a, f["own"]) for _ in range(30))], [2.5, 97.5]); R[f"{ft}|{lab}|{m}"] = dict(G=G, law=gl.tolist(), halo=gh.tolist()); S(f"  [{ft:9s}] {lab:14s} law ahead of {m:9s} {G:+6.1f} (law true {gl[0]:+.0f} to {gl[1]:+.0f}, halos true {gh[0]:+.0f} to {gh[1]:+.0f}): {'LAW NEARER' if G > 10 and G > gh[1] else 'HALO NEARER' if G < -10 and G < gl[0] else 'CANNOT TELL'}")
    for m in ("law",) + D.FAIR: f = D.fit(F, m, a); A = f["rung"]["F"]; Z = [D.fit(D.fake(rng, F, m, a, f["own"]), m, a)["rung"]["F"]["A"] for _ in range(60)]; z = (A["A"] - np.mean(Z)) / np.std(Z); R[f"{ft}|F|{m}"] = dict(A=A["A"], expect=float(np.mean(Z)), sd=float(np.std(Z)), z=float(z)); S(f"  [{ft:9s}] far-out giants, {m:9s} miss {A['A']:+.3f}; if it were true {np.mean(Z):+.3f} +- {np.std(Z):.3f}: {z:+.1f} errors")
D.save(R, S, "dsc1_fairer")
