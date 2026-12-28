#!/usr/bin/env python3
"""EVP1: every part of the universe at once, every kind of theory on record against all of it (FROZEN_CRITERIA.md).
    python3 -W ignore -B evp1.py known                    known answers and sabotage                       -> evp1_known.out
    python3 -W ignore -B evp1.py search canonical|alt     random sets, local search, excluded groups       -> evp1_search_<foot>.out / .json
    python3 -W ignore -B evp1.py card                     named theories and the best set, how wrong each measurement would have to be -> evp1_card.out / .json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, time, json, math, os, itertools
T0 = time.time(); import evp1_lib as E; import numpy as np; from multiprocessing import get_context
OUT, OK = [], []; mode = sys.argv[1]; HERE = E.HERE
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, c, t=""): OK.append(bool(c)); P(f"  {'PASS' if c else 'FAIL'}  {n}: {t}")
def end(name, js=None):
    P("Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(HERE, name + ".out"), "w").write("\n".join(OUT) + "\n"); print("%.0f s" % (time.time() - T0))
    if js is not None: json.dump(js, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
MAIN = ["p1", "p2", "p3", "p4", "p5", "p6", "p7", "p8"]; ALL9 = MAIN + ["p19", "p1b"]
# ---- the space: unit cube to rule set
KEYS = ["X0", "a", "b", "s0", "k", "p", "w", "q", "reads", "lim"]
def unpack(u, hold=None):
    u = np.clip(u, 0, 1); d = dict(X0=10 ** (np.log10(2) + u[0] * np.log10(150)), a=-.6 + 1.2 * u[1], b=2 * u[2], s0=0. if u[3] < .15 else 10 ** (-2 + 2 * (u[3] - .15) / .85), k=3 * u[4], p=15 ** u[5], w=1. if u[6] > .6 else .4 + u[6], q=float(u[7]), reads=int(u[8] > .5))
    if u[9] > .97: d["X0"] = np.inf
    if u[9] < .03: d["X0"] = 0.
    if hold: d.update(hold)
    return d
SKY = None; FOOT = None; HOLD = None
def one(u):
    g = E.grade(unpack(u, HOLD), FOOT, sky=SKY, sl=slice(2, None, 5)); return [min(float(g[k]), 99.) if np.isfinite(g[k]) else 99. for k in ALL9]
def cost(v, idx): x = np.maximum(np.asarray(v)[idx] - 1, 0); return float(np.sum(np.minimum(x, 3)) + .02 * np.sum(np.minimum(np.asarray(v)[idx], 3)))
def climb(a):
    """local search: shrinking random steps from a start"""
    u, idx, seed, n = a; rg = np.random.default_rng(seed); v = one(u); c = cost(v, idx); st = .18; miss = 0
    for _ in range(n):
        if all(np.asarray(v)[idx] <= 1) and _ > 40: break
        w = np.clip(u + st * rg.normal(size=len(u)) * (rg.random(len(u)) < .5), 0, 1); x = one(w); y = cost(x, idx)
        if y < c: u, v, c, miss = w, x, y, 0
        else: miss += 1
        if miss > 12: st = max(st * .6, .004); miss = 0
    return u.tolist(), v
def txt(d): X = d["X0"]; return ("no calm part" if X == 0 else "no limit" if not np.isfinite(X) else "supply %.3g at 1e10 Msun with half its mass in stars, times (M/1e10)^%+.2f (2 s)^%.2f" % (X, d["a"], d["b"])) + ("; free halo share %.2f (v/500)^-%.1f, spread %.1f times%s" % (d["s0"], d["k"], d["p"], ", read by the law" if d["reads"] else "") if d["s0"] else "; no free halo") + ("; gas counts %.2f in the law" % d["w"] if d["w"] < 1 else "") + "; flat share %.2f" % d["q"]
row = lambda v: " ".join("[%s] %.2f%s" % (k[1:], x, "*" if x > 1 else "") for k, x in zip(ALL9, v))
PARTS = dict(E.WORDS, p9="pairs of stars", p10="small star clusters", p11="ultra-faint satellites", p12="planets", p13="X-ray clusters", p14="groups", p15="heavy clusters' shear", p16="galaxies inside clusters", p17="colliding clusters", p18="microwave background", p20="a galaxy grown from lumps", p21="two galaxies merge", p22="satellites near a big galaxy"); ORD = ["p1", "p1b"] + ["p%d" % i for i in range(2, 23)]
TH = {"T1": ("law on ordinary matter alone", dict(E.base)), "T2": ("form B", dict(E.base, q=0.)), "T3": ("action on record, one push", dict(E.base, X0=20.)), "T4": ("GRH6's law in full", dict(E.base, X0=20.)), "T5": ("T4, only calm breaks calm", dict(E.base, X0=20.)), "T6": ("T4 with the speed limit", dict(E.base, X0=20.)), "T7": ("ordinary gravity, halos as counted", dict(E.base, X0=0., s0=1., q=0.)), "T8": ("the same, halos tightened", dict(E.base, X0=0., s0=1., q=0.))}
if mode == "known":
    P("EVP1 known answers"); B = E.base; ST = dict(canonical=(.0541, 127.0), alt=(.0537, 95.1)); MS = dict(canonical=(43.8, 67.4), alt=(41.4, 65.5)); HX = {12.5: None, 20.: None, 30.: None, 60.: None}
    G16 = json.load(open(os.path.join(E.REPO, "closure_2026_12_23", "GWP16_light_of_lone_galaxies", "gwp16_grade.json")))
    for f in E.FEET:
        g, v = E.grade(B, f, raw=True); check(f"{f}: the law alone", abs(v["p1"] - ST[f][0]) < 1e-4 and abs(v["p7"] - ST[f][1]) < .1, f"part 1 {v['p1']:.4f} (stored {ST[f][0]}), part 7 {v['p7']:.1f} (stored {ST[f][1]})")
        b = E.ST2[f]["models"]["law"]["beta"]; check(f"{f}: gas-share slope of the law", abs(v["p2"] - b) < .001, f"{v['p2']:+.4f} (GSH1 {b:+.4f})"); check(f"{f}: our lone galaxies' light, the law on its own answer table", max(abs(v["near"] - 1), abs(v["shape"] - 1)) < .1, f"near {v['near']:.3f}, far over near {v['shape']:.3f}; both must be 1 within 0.1")
        g, v = E.grade(dict(B, X0=0., s0=1., q=0.), f, raw=True); check(f"{f}: counted halos, no law", abs(v["p1"] - .0684) < 1.5e-4 and abs(v["p7"] - 428.8) < .6, f"part 1 {v['p1']:.4f} (HEQ1 0.0684), part 7 {v['p7']:.1f} (HEQ1 428.8)")
        m = {(r["q"], r["free20"]): r["chi2"] for r in E.MW["fits"] if r["foot"] == f}; check(f"{f}: MWF1's fits come back", abs(m[0., 0.] - MS[f][0]) < .2 and abs(m[1., 0.] - MS[f][1]) < .2, f"round {m[0., 0.]:.1f} ({MS[f][0]}), flat {m[1., 0.]:.1f} ({MS[f][1]})")
        o = {X: E.lone(dict(B, X0=X), f) for X in HX}; s = {X: G16[f]["rows"][str(X)] for X in HX}; check(f"{f}: a supply that ends sharply against GWP16's runs", all(abs(o[X][0] - s[X]["height"]) < .15 for X in HX), "; ".join(f"supply {X:g}: near {o[X][0]:.2f} ({s[X]['height']:.2f}), far over near {o[X][2] / o[X][1]:.2f} ({s[X]['shape']:.2f})" for X in HX))
        x = E.part1(B, f, mult=2.); check(f"{f}: SABOTAGE, ordinary masses doubled", x > .066, f"part 1 {x:.4f} for the law, line 0.0660: fails as it must")
    # a made-up sky in which one hidden set is true
    f = "canonical"; H = dict(E.base, X0=30., a=.1, b=1.2, s0=.1, k=0., p=2., q=.3); rg = np.random.default_rng(1228); g = E.pull(E.GST, E.GAS, E.S_["Mb"], E.SSH, E.R1, H, E.AK[f]); k0 = int(np.argmin(abs(np.log10(E.UPS / .5)))); L = E.L; own = np.repeat(rg.normal(size=len(L.GALS)) * .03, [len(q["R"]) for q in L.GALS]); GO = np.log10(g[:, k0] / E.CV) + own + .03 * rg.normal(size=len(own))
    t = E.T2G; yy = .5 * np.log10(E.pull(t["gs"], t["gg"], t["M"], t["s"], E.T2["r"], H, E.AK[f]) / E.LAW(t["gs"] + t["gg"], E.AK[f])) + .07 * rg.normal(size=len(E.Y2[f])); n, a, b = E.lone(H, f); obs = dict(E.OBS[f], near=a, far=b, h=n); C = np.linalg.cholesky(L.COV + 1e-9 * np.trace(L.COV) / 60 * np.eye(60)); DK = E.light(H, f) + C @ rg.normal(size=60) * .8
    SKY = dict(GO=GO, y=yy, d3=(E.part3(H, f), .082), d4=(E.part4(H, f), .13), obs=obs, DK=DK); FOOT = f; vt = [E.grade(H, f, sky=SKY)[k] for k in ALL9]; P("  the hidden set on its own sky: " + row(vt)); rg = np.random.default_rng(5); U = rg.random((400, 10)); ctx = get_context("fork")
    with ctx.Pool(4) as Q: V = np.array(Q.map(one, U, chunksize=20)); idx = list(range(8)); c = [cost(v, idx) for v in V]; R = Q.map(climb, [(U[i], idx, 100 + n, 160) for n, i in enumerate(np.argsort(c)[:8])], chunksize=1)
    best = min(R, key=lambda r: cost(r[1], idx)); check("a made-up sky with one hidden set: the search finds a set that meets parts 1 to 8", all(np.array(best[1])[idx] <= 1), row(best[1])); P("     found: " + txt(unpack(np.array(best[0])))); P("     hidden: " + txt(H)); P(f"known answers: {sum(OK)} of {len(OK)} pass"); end("evp1_known"); sys.exit(0 if all(OK) else 1)
if mode == "search":
    FOOT = sys.argv[2]; N = int(sys.argv[3]) if len(sys.argv) > 3 else 20000; tag = sys.argv[4] if len(sys.argv) > 4 else ""; HOLD = json.loads(sys.argv[5]) if len(sys.argv) > 5 else None; rg = np.random.default_rng(20261228 + E.FEET.index(FOOT)); U = rg.random((N, 10)); ctx = get_context("fork"); J = {}
    P(f"EVP1 search [{FOOT}] {tag}: {N} random rule sets, value over line for parts 1 to 8 and 19 (* = over the line)" + (f"; held: {HOLD}" if HOLD else ""))
    with ctx.Pool(4) as Q:
        V = np.array(Q.map(one, U, chunksize=50)); M = V <= 1; np.savez_compressed(os.path.join(E.REPO, "_external_data", "evp1", f"search_{FOOT}{tag}.npz"), U=U.astype("f4"), V=V.astype("f4")); n8 = M[:, :8].sum(1); P("  sets that meet 8, 7, 6, 5 of parts 1 to 8 (and the cosmic amount): " + ", ".join(str(int(((n8 == k) & M[:, 8]).sum())) for k in (8, 7, 6, 5))); P("  share of sets that meet each part: " + " ".join("%s %.3f" % (k[1:], x) for k, x in zip(ALL9, M.mean(0))))
        def seek(idx, starts=8, n=160): c = [cost(v, idx) for v in V]; R = Q.map(climb, [(U[i], idx, 7000 + 97 * m + sum(idx), n) for m, i in enumerate(np.argsort(c)[:starts])], chunksize=1); return min(R, key=lambda r: (int((np.array(r[1])[idx] > 1).sum()), cost(r[1], idx)))
        full = list(range(9)); no7 = [i for i in full if i != 6]
        for nm, idx in (("all of 1 to 8 and 19", full), ("the same without part 7, the light as printed", no7), ("with row 1b", full + [9]), ("with row 1b, without part 7", no7 + [9])): u, v = seek(idx, 12, 240); bad = [ALL9[i] for i in idx if v[i] > 1]; J[nm] = dict(set=unpack(np.array(u), HOLD), values=v, over=bad); P(f"  BEST for {nm}: over the line: {', '.join(E.WORDS[b] for b in bad) or 'none'}"); P("     " + row(v)); P("     " + txt(unpack(np.array(u), HOLD)))
        if not HOLD:
            ex = []; P("  groups of parts no set meets together (after a local search on the group):")
            for r in (1, 2, 3):
                for idx in itertools.combinations(list(range(8)) + [9], r):
                    if any(set(e) <= set(idx) for e in ex) or M[:, list(idx)].all(1).any(): continue
                    u, v = seek(list(idx) + [8], 8, 80)
                    if any(v[i] > 1 for i in idx + (8,)): ex.append(idx); P(f"     {' + '.join(E.WORDS[ALL9[i]] for i in idx)}: nearest misses by " + ", ".join("%.2f" % v[i] for i in idx) + " of the line" + (", cold stuff %.2f of all there is" % v[8] if v[8] > 1 else ""))
            J["excluded"] = [[ALL9[i] for i in e] for e in ex]; P("     none" if not ex else "")
    J["met"] = M.mean(0).tolist(); J["n8"] = {int(k): int((n8 == k).sum()) for k in range(9)}; end(f"evp1_search_{FOOT}{tag}", J)
if mode == "card":
    REC = json.load(open(os.path.join(HERE, "evp1_record.json"))); SR = {f: json.load(open(os.path.join(HERE, f"evp1_second_look_{f}.json"))) for f in E.FEET if os.path.exists(os.path.join(HERE, f"evp1_second_look_{f}.json"))}; J = {}; SY = dict(ok="ok", fail="FAIL", strained="strained", open="open", never="NEVER RUN")
    HM = dict(canonical=39.4, alt=39.4)       # MWF1: an ordinary halo of free mass and shape, ONE MILKY WAY DOES IT
    for i, f in enumerate(E.FEET):
        TT = dict(TH); J[f] = {}; P(f"== {f} ==")
        if f in SR: best = SR[f]["the same, all gas-rich ultra-diffuse galaxies left out"]["set"]; best["X0"] = float(best["X0"]); TT["S"] = ("the set found when parts 3, 4 and 7 are left out", dict(best)); P("  S, the set found when parts 3, 4 and 7 are left out, supply 5.41 or more everywhere: " + txt(TT["S"][1]))
        if f in SR: best = SR[f]["the same, without part 2 (gas-rich against star-rich discs)"]["set"]; best["X0"] = float(best["X0"]); TT["P"] = ("the plain set found when part 2 is left out too", dict(best)); P("  P, the plain set (calm part at rest, gas in full, supply not by stars) when part 2 is left out too: " + txt(TT["P"][1]))
        for t, (nm, p) in TT.items():
            g, v = E.grade(p, f, raw=True); c = {}
            for k in ORD:
                if k in REC[t]: r = REC[t][k]; c[k] = (r[i], r[2], r[3])
                elif k == "p8" and t in ("T7", "T8"): c[k] = ("ok", "MWF1 with a halo of free mass and shape: chi-square 39.4; by gate G12's own rule both miss", "closure_2026_12_24/MWF1_milky_way_with_free_ordinary_matter/RESULT.md")
                else: x = g[k]; c[k] = ("ok" if x <= 1 else "fail", "%.2f of the line" % x, "computed")
            J[f][t] = dict(name=nm, set=p, cells=c, over={k: g[k] for k in g}, raw={k: (x if isinstance(x, (int, float)) else str(x)) for k, x in v.items()})
        P("  %-42s" % "part" + " ".join("%-9s" % t for t in TT))
        for k in ORD: P("  %-42s" % (k[1:] + " " + PARTS[k]) + " ".join("%-9s" % SY[J[f][t]["cells"][k][0]] for t in TT))
        for w in ("ok", "strained", "fail", "open", "never"): P("  %-42s" % ("COUNT " + SY[w]) + " ".join("%-9d" % sum(J[f][t]["cells"][k][0] == w for k in ORD) for t in TT))
        for t in TT: P(f"  {t} {TT[t][0]}: fails " + ("; ".join(f"{PARTS[k]} ({J[f][t]['cells'][k][1]})" for k in ORD if J[f][t]["cells"][k][0] == "fail") or "nothing graded"))
    P("== How wrong would the measurement have to be =="); s0 = E.T2; T = E.G1
    for f in E.FEET:
        for t in [t for t in ("T2", "T4", "T8", "S", "P") if t in J[f]]:
            p, v, o = J[f][t]["set"], J[f][t]["raw"], J[f][t]["over"]; P(f"  [{f}] {t} {J[f][t]['name']}")
            if o["p2"] > 1: P(f"    gas-share slope {v['p2']:+.4f} +- {E.E2[f]:.4f}: {abs(v['p2']) / E.E2[f]:.1f} errors; it has to move by {abs(v['p2']) - 2 * E.E2[f]:.4f}")
            if o["p3"] > 1: d, e = E.D3[f]; P(f"    gas-rich ultra-diffuse class: measured {d:+.3f}, the set gives {v['p3']:+.3f}, {abs(v['p3'] - d) / e:.1f} errors; has to rise by {abs(v['p3'] - d) - 2 * e:.3f} dex in pull, {(10 ** ((abs(v['p3'] - d) - 2 * e) / 2) - 1) * 100:.0f} per cent in speed")
            if o["p4"] > 1:
                d, e = E.D4[f]; x = v["p4"] - d; sn = math.sin(math.radians(31.7)); P(f"    AGC 114905: measured {d:+.3f}, the set gives {v['p4']:+.3f}, {x / e:.1f} errors; on the nose it needs a tilt of {math.degrees(math.asin(min(1, sn * 10 ** (-x / 2)))):.1f} degrees, at two errors of the rest {math.degrees(math.asin(min(1, sn * 10 ** (-(x - 2 * e) / 2)))):.1f}; five tilts on record: 25 to 38, mean 31.7 +- 1.9")
            if o["p7"] > 1: P(f"    light to 2.7 Mpc as printed: chi-square {v['p7']:.0f}, line 73.7; our own lone galaxies: far over near {E.OBS[f]['far'] / E.OBS[f]['near']:.2f} of the law's, this set {v['shape']:.2f}")
            if o["p8"] > 1: P(f"    Milky Way: {o['p8']:.2f} of the line between strained and fails")
    end("evp1_card", J)
