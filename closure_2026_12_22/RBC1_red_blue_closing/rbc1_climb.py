#!/usr/bin/env python3
"""RBC1 after the words, post hoc; sets no word. Is word D (red galaxies' need climbs with central speed faster than their weighed stars do) the work of hidden company, of distance or of the pairs' weights? This program, both skies. python3 -W ignore -B rbc1_climb.py <a|c> <row> | thirds <a|c> | join -> _external_data/rbc1/out/, rbc1_climb.out. a = new sky, c = DESI sky. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json; sys.dont_write_bytecode = True; RBC_HERE = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(os.path.dirname(os.path.dirname(RBC_HERE)), "_external_data", "rbc1"); RBC_OUT = os.path.join(X, "out"); RBC_ARG = sys.argv[1:]
RBC_ROWS = (("as in the word", {}, {}), ("none within 0.7 dex", dict(dex=.7), {}), ("none within 1.0 dex", dict(dex=1.), {}), ("pairs 75 to 300 kpc", {}, dict(rmin=75.)), ("pairs 30 to 200 kpc", {}, dict(rmax=200.)), ("pairs weighted", {}, dict(pair=True)))
if RBC_ARG[0] != "join":
    t = RBC_ARG[1] if RBC_ARG[0] == "thirds" else RBC_ARG[0]; sys.path.insert(0, os.path.join(X, t, "repo", os.path.basename(os.path.dirname(RBC_HERE)), "KND1_what_kind")); sys.argv = ["x", "none"]; import knd1_real as kr; from knd1_real import *; from knd1_weigh import maps, baryons
if RBC_ARG[0] in ("a", "c"):
    nm, a, k = RBC_ROWS[int(RBC_ARG[1])]; S, M, CW = base(**a); S0 = zero(S, CW[0]); W = widths(S, CW, S0, **k); T = tables(S, CW[0], **{q: v for q, v in k.items() if q != "pair"}); er = peak(W["red"][0]); o = dict(name=nm, hosts=int(((CW[0] > 0) & S["red"]).sum()), pairs=int(S["red"][S["i"]].sum()))
    for f, ft in enumerate(FEET): y = W["red"][1][:, list(EG).index(0.)] if 0. in EG else at(W["red"][1], 0 * er); n = lnN(y, T["red"][f]); g = (lnN(y[0] + .05, T["red"][f]) - lnN(y[0] - .05, T["red"][f])) / .1; o[ft] = dict(N=[float(np.exp(n[0])), float(np.exp(n[1:]).std())], climb=[float(er[0] * g), float(er[1:].std() * g)])
    json.dump(o, open(os.path.join(RBC_OUT, f"climb_{RBC_ARG[0]}{RBC_ARG[1]}.json"), "w"))
elif RBC_ARG[0] == "thirds":                                                 # need, weighed stars and what is left, by thirds of central speed at equal star mass
    S, M, CW = base(); o = {}; g = np.isfinite(S["S"]) & (CW[0] > 0); d = maps(4)
    for q, c in (("red", True), ("blue", False)):
        k = g & (S["red"] == c); r = S["S"] - np.polyval(np.polyfit(S["lm"][k], S["S"][k], 1), S["lm"]); tt = np.percentile(r[k], [100 / 3, 200 / 3]); gal = np.flatnonzero(d["ok"] & (d["red"] == c))
        for j, u in enumerate((r < tt[0], (r >= tt[0]) & (r < tt[1]), r >= tt[1])):
            s = dict(S); kp = u[S["i"]] | (S["red"][S["i"]] != c)
            for x in ("i", "j", "R", "dv", "dl"): s[x] = S[x][kp]
            CWj = np.array([cells(s, m) for m in M]); W = widths(s, CWj, 2.3, eg=Z); T = tables(s, CWj[0]); h = k & u & (CWj[0] > 0); H = np.c_[np.ones(h.sum()), S["S"][h] - 2.3, S["lm"][h] - 11.1]
            for f, ft in enumerate(FEET):
                n = np.exp(lnN(W[q][1][:, 0], T[q][f])); Y = np.log(2 * baryons(d["Mt"][gal], d["r"][gal], A0[ft]) / 10 ** d["lm"][gal]); A = np.c_[np.ones(len(gal)), d["S"][gal] - 2.3, d["lm"][gal] - 11.1]; rng = np.random.default_rng(3); w = []
                for b in range(201):
                    i = np.arange(len(gal)) if b == 0 else rng.integers(0, len(gal), len(gal)); x, V = A[i], Y[i]; B = np.linalg.lstsq(x, V, rcond=None)[0]
                    for _ in range(8): e = V - x @ B; z = np.abs(e - np.median(e)) < 4 * 1.48 * np.median(np.abs(e - np.median(e))); B = np.linalg.lstsq(x[z], V[z], rcond=None)[0]
                    w.append(np.average(np.exp(.5 * (H @ B)), weights=CWj[0][h]) ** 2 * np.exp((V[z] - x[z] @ B).std() ** 2 / 4))
                o[f"{ft}|{q}|{j}"] = dict(v=float(10 ** np.average(S["S"][h], weights=CWj[0][h])), need=[float(n[0]), float(n[1:].std())], stars=[float(w[0]), float(np.std(w[1:]))])
    json.dump(o, open(os.path.join(RBC_OUT, f"thirds_{t}.json"), "w"))
else:
    import numpy as np; O = []; P = lambda s="": (print(s), O.append(s)); rd = lambda n: json.load(open(os.path.join(RBC_OUT, n + ".json"))); W = json.load(open(os.path.join(RBC_HERE, "rbc1_join.json"))); add = lambda a, b: ((a[0] / a[1] ** 2 + b[0] / b[1] ** 2) / (a[1] ** -2 + b[1] ** -2), (a[1] ** -2 + b[1] ** -2) ** -.5); P("RBC1 after the words, post hoc, sets no word: what word D hangs on. This program. kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
    for ft in ("canonical", "alt"):
        s = W[ft]["main"]["climb"][3]; P(f"\n[{ft}] red galaxies' need climbs with central speed to this power (pair counts are the whole sample's, before a row's cut in distance); weighed stars {s[0]:.2f} +- {s[1]:.2f}")
        for k in range(len(RBC_ROWS)): a, b = rd(f"climb_a{k}"), rd(f"climb_c{k}"); c = add(a[ft]["climb"], b[ft]["climb"]); d, e = c[0] - s[0], np.hypot(c[1], s[1]); P(f"  {a['name']:21s} pairs {a['pairs']:5d} + {b['pairs']:5d}: new sky {a[ft]['climb'][0]:.2f} +- {a[ft]['climb'][1]:.2f}, DESI {b[ft]['climb'][0]:.2f} +- {b[ft]['climb'][1]:.2f}, together {c[0]:.2f} +- {c[1]:.2f}, less the stars {d:+.2f} +- {e:.2f} ({d / e:.1f} errors); need {a[ft]['N'][0]:.2f}, {b[ft]['N'][0]:.2f}")
        A, B = rd("thirds_a"), rd("thirds_c"); P("  thirds of central speed at equal star mass, both skies: need, weighed stars, left for gas")
        for q in ("red", "blue"):
            for j in range(3): x, y = A[f"{ft}|{q}|{j}"], B[f"{ft}|{q}|{j}"]; l = lambda u: [np.log(u[0]), u[1] / u[0]]; n = add(l(x["need"]), l(y["need"])); w = (x["stars"][0] + y["stars"][0]) / 2; P(f"    {q:4s} {(x['v'] + y['v']) / 2:4.0f} km/s: need {np.exp(n[0]):.2f} +- {np.exp(n[0]) * n[1]:.2f} ({x['need'][0]:.2f}, {y['need'][0]:.2f}), stars {w:.2f} +- {x['stars'][1]:.2f}, left {np.exp(n[0]) - w:+.2f} +- {np.hypot(np.exp(n[0]) * n[1], x['stars'][1]):.2f}")
    open(os.path.join(RBC_HERE, "rbc1_climb.out"), "w").write("\n".join(O) + "\n")
