#!/usr/bin/env python3
"""TOR1, part B: the words of FROZEN_CRITERIA.md section 3 from the finished runs. Written while the first runs were going, before any outcome was read.   python3 -B grade.py
Inner mass: log10 of the mass inside 4/3 Re, mean of the last five outputs, cluster less alone with the same draw."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(HERE, "..", "..", "_external_data"); LINE = (-.035, .045); SC = dict(round500=.002, o1000_150=.008, o1500_300=.008)
def get(S, g, o, d, rule):
    """orig and alone of set P: LBL1's finished run if it is there, else this lane's; all else this lane's"""
    c = [f"{X}/tor1/runs/{S}_{g}_{o}_d{d}_{rule}.json"]
    if S == "P" and rule == "orig": c.insert(0, f"{X}/lbl1/runs/{S}_{g}_{o}_d{d}_{rule}.json" if d != 101 else f"{X}/lbl1/pilot/{S}_{g}_{o}_10000_d{d}_{rule}.json")   # draw 101: LBL1's pilot (DEPARTURES.md)
    for f in c:
        if os.path.exists(f): z = json.load(open(f)); assert len(z["out"]) == 51 and z["N"] == 10000 and z["grid"] == [6, 256, 16], f; return z
M = lambda z: np.log10([[max(a, 1) for a in o["all"]] for o in z["out"][-5:]]).mean(0)
ORB = dict(P=[("3e10", "round500"), ("1e11", "o1000_150"), ("3e10", "o1000_150"), ("1e11", "round500")], J=[("3e10", "round500"), ("1e11", "o1000_150")]); inside = lambda a: LINE[0] <= a <= LINE[1]; WORD = {}
def table(S, draws):
    V = {}; print(f"\nset {S}: cluster less alone, dex: inside 4/3 Re (the vote) | 10, 30, 100 kpc | end shares calm in the galaxy, in the cluster, broken | books")
    for g, o in ORB[S]:
        for d in draws:
            al = get(S, g, "alone", d, "orig")
            for rule in ("orig", "paid", "nil", "dear"):
                z = get(S, g, o, d, rule)
                if z is None or al is None:
                    if rule in ("orig", "paid") and d == 1: print(f"  {g} {o:9s} draw {d} {rule:5s} missing")
                    continue
                v = M(z)-M(al); V[g, o, d, rule] = v; b = z["out"][-1].get("book"); ref = V.get((g, o, d, "orig")); less = f"; less orig {v[0]-ref[0]:+.4f}, {v[1]-ref[1]:+.3f}, {v[2]-ref[2]:+.3f}, {v[3]-ref[3]:+.3f}" if rule != "orig" and ref is not None else ""
                bk = "" if not b else f"let go {b[0]:.0f}, height there {b[1]/max(b[0], 1):.0f}, "+(f"F rose by {b[4]/max(b[0], 1):.0f} for nothing; " if rule == "orig" else f"paid {b[3]/max(b[0], 1):.0f} each, by the cluster's charge {b[9]:.0f} of them; waited {b[5]*.004/max(b[0], 1):.2f} billion years each; ")+f"broken in touches {b[6]:.0f} at {b[8]/max(b[6], 1):.0f} (on spheres {b[7]/max(b[6], 1):.0f})"
                print(f"  {g} {o:9s} draw {d} {rule:5s} {v[0]:+.4f} {'inside ' if inside(v[0]) else 'OUTSIDE'} | {v[1]:+.3f} {v[2]:+.3f} {v[3]:+.3f} | {' '.join(f'{q:.2f}' for q in z['out'][-1]['share'])} | {bk}{less}")
    return V
def word(S, V, draws):
    need = [(g, o) for g, o in ORB[S]]; mean = lambda g, o, r: (lambda a: np.mean(a) if a else None)([V[g, o, d, r][0] for d in draws if (g, o, d, r) in V and (g, o, d, "orig") in V and (g, o, d, "paid") in V]); why, rest = [], []
    for g, o in need:
        a, b = mean(g, o, "orig"), mean(g, o, "paid"); n = sum((g, o, d, "paid") in V for d in draws)
        if a is None or b is None: why.append(f"{g} {o} missing"); continue
        if inside(b): continue
        if not inside(a): why.append(f"{g} {o}: orig itself is outside ({a:+.4f})")
        elif b < LINE[0] and b-a <= -2*SC[o]/np.sqrt(n): rest.append(f"{g} {o} {b:+.4f}, orig {a:+.4f}")
        else: why.append(f"{g} {o}: {b:+.4f} is outside by less than chance allows (less orig {b-a:+.4f}, twice the scatter {2*SC[o]/np.sqrt(n):.4f})")
    return ("THE PASS RESTS ON A FREE STEP: "+"; ".join(rest)+(" | also: "+"; ".join(why) if why else "")) if rest else ("CANNOT TELL: "+"; ".join(why)) if why else "THE PASS IS PAID FOR"
if __name__ == "__main__":
    V = {}
    for S, dr in (("P", (1, 101)), ("J", (1, 2))): V[S] = table(S, dr); WORD[S] = word(S, V[S], dr)   # second draws: DEPARTURES.md
    print("\nsabotage, set P"); seen = {}
    for (g, o, d, r), v in V["P"].items():
        ref = V["P"].get((g, o, d, "orig")); pd = V["P"].get((g, o, d, "paid"))
        if r == "nil" and ref is not None: ok = abs(v[0]-ref[0]) <= 2*SC[o]; print(f"  nil, {g} {o} draw {d}: less orig {v[0]-ref[0]:+.4f}, line {2*SC[o]:.3f}: {'SEEN' if ok else 'NOT SEEN'}"); seen[g, o, d, r] = ok
        if r == "dear" and pd is not None: ok = v[0]-pd[0] <= SC[o]; print(f"  dear, {g} {o} draw {d}: less paid {v[0]-pd[0]:+.4f}, line {SC[o]:+.3f}: {'SEEN' if ok else 'NOT SEEN'}"); seen[g, o, d, r] = ok
    if not seen: print("  no run yet")
    for S in "PJ": print(f"\nWORD, set {S}: {WORD[S]}"+("" if seen and all(seen.values()) else "   [sabotage "+("missing" if not seen else "NOT SEEN: no word by the letter")+"]"))
