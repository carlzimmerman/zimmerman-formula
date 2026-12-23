#!/usr/bin/env python3
"""RBC1 step 4 (FROZEN_CRITERIA.md): the two skies added, words A to D, for both programs. Written before any need on the new sky was read. desi = the DESI sky on the common star mass and label (DEPARTURES D4), mss2 = as MSS2 left it (a row, no word). python3 -W ignore -B rbc1_join.py speeds <new|desi|mss2> | rows <k> | weigh | second <new|desi|mss2> | mix | join [main] -> _external_data/rbc1/out/, rbc1_join.out, .json. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, json; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); C22 = os.path.dirname(HERE); REPO = os.path.dirname(C22); X = os.path.join(REPO, "_external_data"); OUT = os.path.join(X, "rbc1", "out"); os.makedirs(OUT, exist_ok=True); import numpy as np
TA, TB, TC, TD = (os.path.join(X, "rbc1", t, "repo") for t in "abcd"); TREE = dict(new=TA, desi=TC, mss2=os.path.join(X, "mss2", "shadow", "repo")); CFG = dict(new="f0", desi="idx", mss2="main"); FEET = ("canonical", "alt"); BR = os.path.join("MSS2_all_repairs", "blind_repeat"); C = os.path.basename(C22); SKY = ("new", "desi")
PREP = dict(new=os.path.join(TB, "_external_data", "mss2_blind"), desi=os.path.join(TD, "_external_data", "mss2_blind"), mss2=os.path.join(X, "mss2_blind")); part = sys.argv[1]; J = lambda n: os.path.join(OUT, n + ".json"); dump = lambda o, n: json.dump(o, open(J(n), "w"), indent=1, default=float)
def core(sky): sys.path.insert(0, os.path.join(TREE[sky], C, "RBS1_red_blue_satellite_speeds")); import rbs1_core as r; assert r.HERE.startswith(TREE[sky]); return r
sm = lambda v: [float(v[0]), float(np.std(v[1:]))]
def speeds(r, S, nb=1000, seed=1, **k):
    m = r.measure(S, nb, np.random.default_rng(seed), **k); q = S["red"][S["i"]]; o = dict(pairs=[int(q.sum()), int((~q).sum())], s=[sm(m[c]["s"]) for c in ("red", "blue")], g=[sm(m[c]["g"]) for c in ("red", "blue")])
    for f in FEET:
        for nm, cm in (("one", True), ("own", False)): a, b, x, _ = r.grade(m, f, common=cm); o[f"{f}|{nm}"] = dict(Nr=sm(np.log(a)), Nb=sm(np.log(b)), X=sm(np.log(x)))
    return o
if part == "speeds": r = core(sys.argv[2]); dump(speeds(r, r.sample(r.load(), r.table())), "speeds_" + sys.argv[2])
ROWS = (("none within 0.7 dex", dict(dex=.7), {}), ("pairs 75 to 300 kpc", dict(R=(75., 300.)), {}), ("pairs weighted", {}, dict(pairw=True)), ("redshift below 0.07", dict(zr=(.02, .07)), {}), ("redshift above 0.07", dict(zr=(.07, .16)), {}), ("WFI4's label", dict(col="qc"), {}))
if part == "rows": k = int(sys.argv[2]); r = core("new"); n, a, b = ROWS[k]; dump(dict(name=n, **speeds(r, r.sample(r.load(), r.table(), **a), 400, **b)), f"row{k}")
if part == "weigh":                                                     # the larger set of weighed galaxies at each sky's own mix of hosts
    sys.path.insert(0, os.path.join(TA, C, "KND1_what_kind")); sys.argv = ["x", "none"]; import knd1_weigh as w; assert w.HERE_.startswith(TA); d = w.maps(); o = {}
    for sky, t in TREE.items():
        m = np.load(os.path.join(t, "_external_data", "knd1", "real", "main.npz")); S0 = float(m["S0"])
        for ft in FEET:
            y = np.log(2 * w.baryons(d["Mt"], d["r"], w.A0[ft]) / 10 ** np.where(d["ok"], d["lm"], 11.))
            for q, c in (("red", True), ("blue", False)):
                g = np.flatnonzero(d["ok"] & (d["red"] == c)); Y = y[g]; A = np.c_[np.ones(len(g)), d["S"][g] - S0, d["lm"][g] - 11.1]; h = (m["hr"] == c) & (m["hw"] > 0); H = np.c_[np.ones(h.sum()), m["hS"][h] - S0, m["hl"][h] - 11.1]; hw = m["hw"][h]
                for nm, it in (("settled", 20), ("once", 1)):
                    rng = np.random.default_rng(5); W, sl = [], []
                    for t_ in range(601):
                        i = np.arange(len(g)) if t_ == 0 else rng.integers(0, len(g), len(g)); x, V = A[i], Y[i]; B = np.linalg.lstsq(x, V, rcond=None)[0]; k0 = None
                        for _ in range(it):
                            e = V - x @ B; k = np.abs(e - np.median(e)) < 4 * 1.48 * np.median(np.abs(e - np.median(e)))
                            if k0 is not None and np.array_equal(k, k0): break
                            k0 = k; B = np.linalg.lstsq(x[k], V[k], rcond=None)[0]
                        n = int(k.sum()) if t_ == 0 else n; W.append(np.average(np.exp(.5 * (H @ B)), weights=hw) ** 2 * np.exp((V[k] - x[k] @ B).std() ** 2 / 4)); sl.append(B[1] / np.log(10))
                    o[f"{sky}|{ft}|{q}|{nm}"] = dict(W=sm(np.log(W)), slope=sm(sl), n=[len(g), n])
    dump(o, "weigh")
if part in ("second", "mix"):                                           # the second program, its own functions
    sky = sys.argv[2] if part == "second" else "new"; sys.path.insert(0, os.path.join(dict(new=TB, desi=TD, mss2=REPO)[sky], C, BR)); cfg = CFG[sky]; os.environ["MSS2_CFG"] = cfg
    if part == "mix":
        a, b = (dict(np.load(os.path.join(PREP[s], "knd1_" + c, "prep.npz"))) for s, c in (("desi", "idx"), ("new", "f0"))); t = os.path.join(PREP["new"], "knd1_mix"); os.makedirs(t, exist_ok=True); a.update({k: v for k, v in b.items() if k[0] == "m" or k[:2] == "rh"}); np.savez(os.path.join(t, "prep.npz"), **a)
    else:
        os.environ["MSS2_TMP"] = os.path.join(PREP[sky], "rbs1_" + cfg); import copy_rbs1 as K; T = K.ftab(); s = K.load(); o = {}; sd = lambda p: [float(np.log(p[3] / p[1]) / 2)]
        for f in FEET: a = K.analyse(s, K.A0[f], T, force=True); o[f + "|one"] = dict(Nr=[float(np.log(a["red"]["N"]))] + sd(a["red"]["N_pc"]), Nb=[float(np.log(a["blue"]["N"]))] + sd(a["blue"]["N_pc"]), X=[float(np.log(a["X"]))] + sd(a["X_pc"])); o[f + "|own"] = dict(X=[float(np.log(a["X_own_gamma"]))] + sd(a["X_own_gamma_pc"])); o["pairs"] = [a["red"]["pairs"], a["blue"]["pairs"]]
        dump(o, "second_" + sky)
def add(a, b):
    """inverse variance; returns value, error, difference in errors, weight of the first"""
    w = b[1] ** 2 / (a[1] ** 2 + b[1] ** 2); return w * a[0] + (1 - w) * b[0], (a[1] ** -2 + b[1] ** -2) ** -.5, (a[0] - b[0]) / np.hypot(a[1], b[1]), w
def left(N, W, w=None):
    """need less weight; N, W: [ln value, error] per sky. The weights inside share their galaxies, so their errors add straight"""
    if w is None: n, e, u, v = N[0][0], N[0][1], W[0][0], W[0][1]
    else: n, e = w * N[0][0] + (1 - w) * N[1][0], np.hypot(w * N[0][1], (1 - w) * N[1][1]); u, v = w * W[0][0] + (1 - w) * W[1][0], w * W[0][1] + (1 - w) * W[1][1]
    return np.exp(n) - np.exp(u), np.hypot(np.exp(n) * e, np.exp(u) * v), np.exp(n), np.exp(n) * e, np.exp(u), np.exp(u) * v
def wordA(x): L = np.log(2); return "MORE THAN TWICE" if all(v - 2 * e > L for v, e in x) else "LESS THAN TWICE" if all(v + 2 * e < L for v, e in x) else "NOT DECIDABLE HERE"
def wordB(r, b): return "SHORT" if r[0] - 2 * r[1] > 1.5 or b[0] - 2 * b[1] > .8 else "TOO HEAVY INSIDE" if r[0] + 2 * r[1] < 0 or b[0] + 2 * b[1] < 0 else "TOO COARSE" if max(r[1], b[1]) >= .5 else "MET WITHIN THE ERRORS"
def wordC(x0, xs, ed): a, b = xs[0] - 2 * xs[1] > 0, x0[0] - xs[0] - 2 * ed > 0; return "SHARED" if a and b else "COLOUR KEEPS IT" if a else "CENTRAL SPEED CARRIES IT" if b and abs(xs[0]) <= 2 * xs[1] else "CANNOT TELL"
def wordD(v, e): return "FASTER" if v > 2 * e else "SLOWER" if v < -2 * e else "NOT SEEN"
if part == "join":
    O = []; R = {}; P = lambda s="": (print(s), O.append(s)); rd = lambda n: json.load(open(J(n))); ex = lambda v: f"{np.exp(v[0]):.2f} [{np.exp(v[0] - 2 * v[1]):.2f}, {np.exp(v[0] + 2 * v[1]):.2f}]"; P("RBC1: the two skies added. X = need of red over blue at equal star mass; brackets are 2 errors. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing")
    ONE = len(sys.argv) > 2; main, sec = ({s: rd(n + s) for s in TREE} if n[0] == "s" and n[1] == "p" or not ONE else None for n in ("speeds_", "second_")); W = rd("weigh"); K = {s: np.load(os.path.join(t, "_external_data", "knd1", "real", "main.npz")) for s, t in TREE.items()}
    KJ = {} if ONE else {s: json.load(open(os.path.join(PREP[s], "knd1_" + CFG[s], "knd1_blind.json"))) for s in TREE}; KJ["mix"] = None if ONE else json.load(open(os.path.join(PREP["new"], "knd1_mix", "knd1_blind.json"))); sys.path.insert(0, os.path.join(TA, C, "KND1_what_kind")); from knd1_core import lnN, NS_
    P(f"pairs red / blue: new sky {main['new']['pairs']}, DESI {main['desi']['pairs']} (MSS2 {main['mss2']['pairs']})" + ("" if ONE else f"; second program {sec['new']['pairs']}, {sec['desi']['pairs']}")); RED = "slope from red alone"
    def need(p, s, f, q):                                                 # ln N at own central speeds, KND1's hosts
        if p == "main": return sm(K[s][q + "0"][:, FEET.index(f)])
        h = KJ[s]["headline"][f]; i = ("blue", "red").index(q); return [np.log(h["N_blue_red"][i]), h["N_err"][i] / h["N_blue_red"][i]]
    def wgt(p, s, f, q, nm="settled"):
        if p == "main": return W[f"{s}|{f}|{q}|{nm}"]["W"]
        h = KJ["new" if s == "new" else "mix"]["headline"][f]; i = ("blue", "red").index(q); return [np.log(h["W_blue_red"][i]), h["W_err"][i] / h["W_blue_red"][i]]
    def gap(p, s, f):
        if p == "main": j = FEET.index(f); a, b = (K[s]["red" + k][:, j] - K[s]["blue" + k][:, j] for k in ("0", "S")); return sm(a), sm(b), float((a - b)[1:].std())
        h = KJ[s]["headline"][f]; return [np.log(h["X0"]), h["X0_sig_ln"]], [np.log(h["XS"]), h["XS_sig_ln"]], (h["drop_2sig"][1] - h["drop_2sig"][0]) / 4
    def climb(p, s, f):                                                   # d ln need / d ln central speed, red alone
        if p == "main": j = FEET.index(f); m = K[s]; y = np.interp(m["red0"][0, j], np.log(NS_), m["Tr"][j]); return [float(x * (lnN(y + .05, m["Tr"][j]) - lnN(y - .05, m["Tr"][j])) / .1) for x in (m["er"][0], m["er"][1:].std())]
        h = KJ[s][RED][f]; return [h["slope_lnN"], h["slope_lnN_err"]]
    def climbW(p, f):
        if p == "main": return W[f"new|{f}|red|settled"]["slope"]
        h = KJ["new"]["headline"][f]; return [h["slope_lnW_blue_red"][1], h["slope_lnW_err"][1]]
    for f in FEET:
        R[f] = {}; P(f"\n===== {f} =====")
        for p, D in (("main", main), ("second", sec))[:1 if ONE else 2]:
            r = R[f][p] = {}; P(f"-- {'this program' if p == 'main' else 'second program'}"); x = {}; bad = []
            for nm in ("one", "own"): a, b = (D[s][f"{f}|{nm}"]["X"] for s in SKY); x[nm] = add(a, b); bad += [abs(x[nm][2]) > 2.5]; P(f"  A, {nm + ' slope' + ('s' if nm == 'own' else ''):10s}: X new sky {ex(a)}, DESI {ex(b)}, apart {x[nm][2]:+.1f} errors, together {ex(x[nm])}"); r["X_" + nm] = [a, b, x[nm][:3]]
            r["A_new"] = wordA([D["new"][f"{f}|{n}"]["X"] for n in x]); r["A"] = "SKIES DISAGREE" if any(bad) else wordA([v[:2] for v in x.values()]); P(f"  WORD A: {r['A']}   (new sky alone: {r['A_new']})"); lf = {}; bad = []
            for q in ("red", "blue"):
                N, w_ = [need(p, s, f, q) for s in SKY], [wgt(p, s, f, q) for s in SKY]; j = add(*N); bad += [abs(j[2]) > 2.5]; lf[q] = [left(N[:1], w_[:1]), left(N[1:], w_[1:]), left(N, w_, j[3])]; r["left_" + q] = lf[q]
                for t, v in zip(("new sky", "DESI", "together"), lf[q]): P(f"  B, {q}, {t:8s}: need {v[2]:.2f} +- {v[3]:.2f}, weighed {v[4]:.2f} +- {v[5]:.2f}, left for gas {v[0]:+.2f} +- {v[1]:.2f}")
                P(f"     {q}: skies apart {j[2]:+.1f} errors in the need")
            r["B_new"], r["B_desi"] = (wordB(lf["red"][k], lf["blue"][k]) for k in (0, 1)); r["B"] = "SKIES DISAGREE" if any(bad) else wordB(lf["red"][2], lf["blue"][2]); P(f"  WORD B: {r['B']}   (new sky alone: {r['B_new']}; DESI alone: {r['B_desi']})")
            if p == "main":
                o = {q: left([need(p, s, f, q) for s in SKY], [wgt(p, s, f, q, "once") for s in SKY], add(*[need(p, s, f, q) for s in SKY])[3]) for q in lf}; r["B_once"] = wordB(o["red"], o["blue"]); P(f"     weighed galaxies clipped once: left red {o['red'][0]:+.2f} +- {o['red'][1]:.2f}, blue {o['blue'][0]:+.2f} +- {o['blue'][1]:.2f} -> {r['B_once']}; weighed galaxies {W[f'new|{f}|red|settled']['n']} red, {W[f'new|{f}|blue|settled']['n']} blue (all, kept)")
            G = [gap(p, s, f) for s in SKY]; x0, xs = add(G[0][0], G[1][0]), add(G[0][1], G[1][1]); ed = (G[0][2] ** -2 + G[1][2] ** -2) ** -.5; r["C_new"] = wordC(*G[0]); r["C"] = "SKIES DISAGREE" if max(abs(x0[2]), abs(xs[2])) > 2.5 else wordC(x0, xs, ed); r["X0"], r["XS"] = [g[0] for g in G] + [x0[:3]], [g[1] for g in G] + [xs[:3]]
            P(f"  C: X0 new sky {ex(G[0][0])}, DESI {ex(G[1][0])}, apart {x0[2]:+.1f}, together {ex(x0)}; X_S new sky {ex(G[0][1])}, DESI {ex(G[1][1])}, apart {xs[2]:+.1f}, together {ex(xs)}; fall {x0[0] - xs[0]:.2f} +- {ed:.2f}"); P(f"  WORD C: {r['C']}   (new sky alone: {r['C_new']})")
            a, b, w_ = climb(p, "new", f), climb(p, "desi", f), climbW(p, f); c = add(a, b); v, e = c[0] - w_[0], np.hypot(c[1], w_[1]); r["D_new"] = wordD(a[0] - w_[0], np.hypot(a[1], w_[1])); r["D"] = "SKIES DISAGREE" if abs(c[2]) > 2.5 else wordD(v, e); r["climb"] = [a, b, c[:3], w_, [v, e]]
            P(f"  D, red: need climbs with central speed to the power {a[0]:.2f} +- {a[1]:.2f} on the new sky, {b[0]:.2f} +- {b[1]:.2f} on DESI, apart {c[2]:+.1f}, together {c[0]:.2f} +- {c[1]:.2f}; weighed stars {w_[0]:.2f} +- {w_[1]:.2f}; difference {v:+.2f} +- {e:.2f}"); P(f"  WORD D: {r['D']}   (new sky alone: {r['D_new']})")
            o = {n: (D["mss2"][f"{f}|{n}"]["X"], add(D["new"][f"{f}|{n}"]["X"], D["mss2"][f"{f}|{n}"]["X"])) for n in x}; g = [need(p, "mss2", f, q) for q in ("red", "blue")]; h = [need(p, "desi", f, q) for q in ("red", "blue")]; r["mss2"] = {n: [v[0], v[1][:3]] for n, v in o.items()}
            o2 = {n: add([D["new"][f"{f}|{n}"]["X"][0] - .13, D["new"][f"{f}|{n}"]["X"][1]], D["desi"][f"{f}|{n}"]["X"]) for n in x}; P("  row, 0.13 taken off the new sky's ln X (DEPARTURES D6, no word): X together " + "; ".join(f"{n} {ex(v)}" for n, v in o2.items()))
            P("  row, MSS2's DESI star masses (no word): " + "; ".join(f"X {n} {ex(v[0])}, with the new sky {ex(v[1])}" for n, v in o.items()) + f"; need red {np.exp(g[0][0]):.2f} -> {np.exp(h[0][0]):.2f}, blue {np.exp(g[1][0]):.2f} -> {np.exp(h[1][0]):.2f} on the common star mass")
        if ONE: continue
        R[f]["final"] = {w: R[f]["main"][w] if R[f]["main"][w] == R[f]["second"][w] else "NOT DECIDABLE HERE (the programs differ)" for w in "ABCD"}; P(f"FINAL [{f}]: " + "; ".join(f"{w}: {v}" for w, v in R[f]["final"].items()))
    P("\nRows, new sky alone, this program, X with one slope / own slopes (no word)")
    for k in range(len(ROWS)): v = rd(f"row{k}"); P(f"  {v['name']:22s} pairs {v['pairs'][0]:5d} / {v['pairs'][1]:4d}   " + "   ".join(f"[{f}] {ex(v[f + '|one']['X'])} / {ex(v[f + '|own']['X'])}" for f in FEET))
    open(os.path.join(HERE, f"rbc1_join{'_main' if ONE else ''}.out"), "w").write("\n".join(O) + "\n"); json.dump(R, open(os.path.join(HERE, f"rbc1_join{'_main' if ONE else ''}.json"), "w"), indent=1, default=float)
