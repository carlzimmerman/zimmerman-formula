#!/usr/bin/env python3
"""BRC4 question 3: is a law needed at all? The same halos with no law, T1 alone, T2 alone and both, under seven halo set-ups; then with sigma counted as a fitted number (the halos alone get one free number too: all halo masses times s).
nice -n 10 python3 -W ignore -B brc4_need.py FOOTING [SETUPS] -> cache/need_FOOTING_X.json ; `report` -> brc4_need.out, .json. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from brc4_grade import *
SET = {"A": ("cut at R200, nothing round it", dict(), None), "B": ("the same, concentration 0.8", dict(cf=.8), None), "C": ("halo on to 4 R200", dict(edge="long"), None), "D": ("soft edge", dict(edge="soft"), None), "E": ("soft edge, simulated surroundings added", dict(edge="soft"), "add"), "F": ("the same with scatter in halo mass", dict(edge="soft", scat=True), "add"), "G": ("soft edge, surroundings inside the balls", dict(edge="soft"), "in")}
SIGS = (.02, .03, .04, .05, .06, .07, .08); SS = (.6, .7, .8, .9, 1., 1.1, 1.2, 1.3, 1.4, 1.6); CJ = os.path.join(HERE, "cache"); os.makedirs(CJ, exist_ok=True)
def rows(f, o, S, s=1., hot=True):
    _, k, env = SET[S]; t = table(f, o, s=s, **k); v = {}
    if env is None: v["krr"], v["li"] = krr(t, f), li(t)
    elif env == "add": v["krr"], v["li"] = krr(t, f, env=True, t0=table(f, None, s=s, **k) if o is not None else None), li(t, True)
    else: v["krr"], v["li"] = krr(t, f, t_lens=table(f, o, s=s, env="kids3", **k)), li(table(f, o, s=s, env="li3", **k))
    if hot: h = {q: k[q] for q in ("edge", "cf") if q in k}; v["xcop"] = xcop(f, o, s=s, **h); v["groups"] = groups(f, o, s=s, **h)
    return v
if sys.argv[1] in FEET:
    f = sys.argv[1]
    for S in (sys.argv[2] if len(sys.argv) > 2 else "ABCDEFG"):
        fn = os.path.join(CJ, f"need_{f}_{S}.json")
        if os.path.exists(fn): continue
        R = {}; h = {q: SET[S][1][q] for q in ("edge", "cf") if q in SET[S][1]}
        for n, o in (("no law", None), ("T1 alone", Opt(sig=0)), ("T2 alone", Opt(t1=False)), ("both", Opt())): R[n] = rows(f, o, S, hot=S not in "EFG")
        for sg in SIGS: R[f"both sigma {sg}"] = rows(f, Opt(sig=sg), S, hot=False) if sg != .05 else R["both"]
        for s in SS: R[f"no law s {s}"] = rows(f, None, S, s=s, hot=False) if s != 1. else R["no law"]
        for pre in ("both sigma", "no law s"):                                 # hot rows only down to the best one that keeps X-COP's line
            for k in sorted((k for k in R if k.startswith(pre)), key=lambda k: R[k]["krr"] + R[k]["li"]):
                x = float(k.split()[-1]); o, s = (Opt(sig=x), 1.) if pre[0] == "b" else (None, x); R[k]["xcop"] = xcop(f, o, s=s, **h); R[k]["groups"] = groups(f, o, s=s, **h)
                if abs(R[k]["xcop"]) <= .05: break
        json.dump(R, open(fn, "w"), default=float); print(f, S, "done", flush=True)
    sys.exit()
P = Out("brc4_need"); RES = {}
P("BRC4: is a law needed? Lines: KRR 73.68, Li et al. 30.58, X-COP 0.05 dex, groups R2500 FOLLOW, G13a 2 (set-ups A to C). Set-ups D to G share D's hot rows. Rule: CANDIDATES.md section 4. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
G13 = json.load(open(os.path.join(HERE, "brc4_g13a.json"))) if os.path.exists(os.path.join(HERE, "brc4_g13a.json")) else {}
def passes(v): return {k for k, c in (("KRR", v["krr"] <= 73.68), ("Li", v["li"] <= 30.58), ("X-COP", abs(v["xcop"]) <= .05), ("groups", v["groups"][2] == "FOLLOW"), ("G13a", v.get("g13a", 0) <= 2)) if c}
def word(n, l):
    a, b = passes(n), passes(l); worse = n["krr"] >= l["krr"] + 9
    return "NEEDED" if (b - a) and worse else "NOT NEEDED" if not (b - a) and not worse else "UNDECIDED"
def show(v): return f"KRR {v['krr']:6.1f} | Li {v['li']:6.1f}{' ok' if v['li'] <= 30.58 else '   '} | X-COP {v['xcop']:+.3f}{' ok' if abs(v['xcop']) <= .05 else '   '} | groups {v['groups'][0]:+.3f} {v['groups'][2]}" + (f" | G13a {v['g13a']:.2f}" if "g13a" in v else "")
for f in FEET:
    W = {"law as frozen": [], "one free number each": [], "one free number each, T2 alone": []}
    for S in SET:
        R = json.load(open(os.path.join(CJ, f"need_{f}_{S}.json"))); D = R if S in "ABCD" else json.load(open(os.path.join(CJ, f"need_{f}_D.json")))
        for k in R:
            if "xcop" not in R[k] and k in ("no law", "T1 alone", "T2 alone", "both"): R[k]["xcop"], R[k]["groups"] = D[k]["xcop"], D[k]["groups"]
        nm = {"A": "cut_1", "B": "cut_0.8", "C": "long_1"}.get(S)
        for k, a in (("no law", "none"), ("T1 alone", "T1o"), ("T2 alone", "T2o0.05"), ("both", "both0.05")):
            if nm and f"{nm}_{a}" in G13: R[k]["g13a"] = max(abs(z) for z in G13[f"{nm}_{a}"][f].values())
        P(f"\n[{f}] {S}: {SET[S][0]}")
        for k in ("no law", "T1 alone", "T2 alone", "both"): P(f"   {k:22s} {show(R[k])}")
        best = lambda pre: min((k for k in R if k.startswith(pre) and "xcop" in R[k] and abs(R[k]["xcop"]) <= .05), key=lambda k: R[k]["krr"] + R[k]["li"], default=None); bl, bn = best("both sigma"), best("no law s")
        lo = min((k for k in R if k.startswith("no law s")), key=lambda k: R[k]["krr"] + R[k]["li"])
        P(f"   best {bl:18s} {show(R[bl])}\n   best {bn:18s} {show(R[bn])}" + (f"\n   (without X-COP's line: {lo} {show(R[lo])})" if lo != bn else ""))
        w1, w2 = word(R["no law"], R["both"]), word(R[bn], R[bl]); W["law as frozen"].append(w1); W["one free number each"].append(w2); P(f"   sigma 0.05 against no law: {w1}. One free number each: {w2} (KRR + Li {R[bn]['krr'] + R[bn]['li']:.0f} without, {R[bl]['krr'] + R[bl]['li']:.0f} with)"); RES[f"{f}|{S}"] = dict(R=R, w1=w1, w2=w2, best_law=bl, best_no=bn)
    P(f"\n[{f}] over the seven set-ups:"); 
    for k, v in W.items():
        if v: P(f"   {k}: " + ", ".join(v) + f" -> {v[0] if len(set(v)) == 1 else 'UNDECIDED'}")
P.end(RES)
