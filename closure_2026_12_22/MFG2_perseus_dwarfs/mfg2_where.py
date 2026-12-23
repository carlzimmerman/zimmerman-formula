#!/usr/bin/env python3
"""MFG2, added after the opening (post hoc): where does the measured difference between L and H lie among made-up samples with the real errors, if L is true and if H is true? 200 samples for each of the three start rules of the power table.
Also the galaxies that weigh most in the difference. python3 -B mfg2_where.py. Adopts nothing."""
import json, os
import numpy as np, mfg2_words as m
d = json.load(open(m.DATA)); y = np.array([np.log(d["R"][g["id"]][0] / g["Re"]) for g in m.S]); os.environ["ERR"] = "table"; err = m.errors(); F = m.Fit(y, err)
for b, foot in enumerate(m.FT):
    P = {w: m.forecast(w, foot, "base") for w in "LH"}; T = {w: F.terms(P[w]) for w in "LH"}; B = {w: F.best(T[w]) for w in "LH"}; D = B["H"][0] - B["L"][0]; v = [T[w][B[w][2]].ravel()[F.at(B[w][1][None])[0]] for w in "LH"]; v = v[0] - v[1]; o = np.argsort(-v); own = {w: [np.exp(np.interp(q, m.QG, p)) for q, p in zip(np.clip(B[w][1] @ F.X, m.QG[0], m.QG[-1]), P[w])] for w in "LH"}
    print(f"== {foot} == measured D {D:+.1f} (negative: H ahead). The five galaxies that weigh most for H add up to {v[o[:5]].sum():.1f}, the other 54 to {v[o[5:]].sum():+.1f}; {int((v > 0).sum())} galaxies lean to H, {int((v < 0).sum())} to L; light ones {v[m.light].sum():+.1f}, others {v[~m.light].sum():+.1f}")
    for q in o[:5]: g = m.S[q]; print(f"   {g['id']} {v[q]:+.1f}: log mass {g['logM']:.2f}, size {g['Re']:.2f} kpc, {g['NGC']:.0f} +- {g['eNGC']:.0f} clusters, nucleus {'yes' if g['nuc'] else 'no'}, disturbed {'yes' if g['dist'] else 'no'}, flag {g['flag']}, {g['Rcl']:.0f} kpc from the cluster's middle; spread over size {np.exp(y[q]):.2f} (error in ln {err[q]:.2f}), L's best fit {own['L'][q]:.2f}, H's {own['H'][q]:.2f}")
    for a, w in enumerate("LH"):
        s = np.array([[(lambda z: F.best(F.terms(P["H"], z))[0] - F.best(F.terms(P["L"], z))[0])(m.sample(w, foot, q0, err, np.random.default_rng([41, b, a, r, t]))) for t in range(200)] for r, (_, q0) in enumerate(m.RULES)]); print(f"   if {w} is true: D as low as measured in {', '.join(f'{x:.3f}' for x in (s <= D).mean(1))} of the samples (three start rules); median D {', '.join(f'{x:+.1f}' for x in np.median(s, 1))}", flush=True)
