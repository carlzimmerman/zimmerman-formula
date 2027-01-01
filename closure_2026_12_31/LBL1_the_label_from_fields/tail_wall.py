#!/usr/bin/env python3
"""LBL1, on paper, after the burst was seen: what holds the calm bits of the tail? One snapshot, the same bits, the push and the wall read in the two ways and crossed.
python3 -B tail_wall.py GAL ORB RULE T   reads _external_data/lbl1/runs/P_GAL_ORB_d1_RULE_tT.npz; no run is made, no rule is changed
1. 'held by the galaxy' (rule 1) with Y and W each on spheres or at the place; climb P and frame u at the place, and once more all on spheres.
2. the same with shapes up to l = 1, 2, 3, 4, 6: does it hang on l = 2?
3. the same from one half of the bits (each of twice the mass) and from the other half, each bit's motion the same: is it noise of few bits?"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import lbl1 as L
gal, orb, rule, t = sys.argv[1:5]; z = np.load(os.path.join(HERE, "..", "..", "_external_data", "lbl1", "runs", f"P_{gal}_{orb}_d1_{rule}_t{t}.npz")); D0 = L.D0
s = L.Sim("P", gal, orb, 10000, 1, grid=dict(lm=6, ns=256, nth=16), rule="place_t"); ns = s.ns; c = slice(ns, None)
s.cen[:], s.vc[:] = z["cen"], z["vc"]; s.x[:] = z["x"]+z["cen"]; s.v[:] = z["v"]+z["vc"]; s.st[:] = z["st"]; s.spheres(); st = s.st[c].copy(); held = s.held[c] > 0; r = np.linalg.norm(z["x"][ns:], axis=1); g = st == 1
q = {l: s.local(l) for l in (0, 1, 2, 3, 4, 6)}; ok = lambda Y, W, P, w: .5*w*w+Y-W < P
bins = [(0, 30), (30, 60), (60, 100), (100, 300)]; say = lambda n, h: print(f"  {n:58s} | "+" | ".join(f"{np.mean(h[g & (r >= a) & (r < b)]):6.3f}" if (g & (r >= a) & (r < b)).any() else "     -" for a, b in bins)+f" | {np.mean(h[g]):6.3f}")
print(f"{gal} {orb}, run {rule}, {t} billion years: {g.sum()} calm bits of the galaxy; by radius 0-30, 30-60, 60-100, 100-300 kpc, all: {[int((g & (r >= a) & (r < b)).sum()) for a, b in bins]}\nshare of them held by the galaxy")
say("RULES.md, the count over the whole", held); a, b = q[0], q[2]
say("rule 1: push on spheres, wall on spheres (P, u at the place)", ok(a["Y1"], a["W1"], b["P1"], b["w1"])); say("rule 1: push at the place, wall on spheres", ok(b["Y1"], a["W1"], b["P1"], b["w1"]))
say("rule 1: push on spheres, wall at the place", ok(a["Y1"], b["W1"], b["P1"], b["w1"])); say("rule 1: push at the place, wall at the place (the law)", ok(b["Y1"], b["W1"], b["P1"], b["w1"])); say("rule 1: all on spheres", ok(a["Y1"], a["W1"], a["P1"], a["w1"]))
for l in (1, 3, 4, 6): say(f"the law with shapes up to l = {l}", ok(q[l]["Y1"], q[l]["W1"], q[l]["P1"], q[l]["w1"]))
m = lambda k: "  "+k.ljust(58)+" | "+" | ".join(f"{np.median(a_[g & (r >= x) & (r < y)]):6.0f}" if (g & (r >= x) & (r < y)).any() else "     -" for x, y in bins)
for k, a_ in (("middle value: push Y on spheres", a["Y1"]), ("push Y at the place", b["Y1"]), ("wall W on spheres", a["W1"]), ("wall W at the place", b["W1"]), ("climb P at the place", b["P1"]), ("motion w^2/2", .5*b["w1"]**2)): print(m(k))
for l in (0, 2, 4, 6): D = q[l]["D1"]; print(f"  share with D between D0/2 and D0, shapes up to l = {l}".ljust(60)+" | "+" | ".join(f"{np.mean(((D >= D0/2) & (D < D0))[g & (r >= x) & (r < y)]):6.3f}" if (g & (r >= x) & (r < y)).any() else "     -" for x, y in bins))
rng = np.random.default_rng(7); half = np.zeros(s.N, bool)
i = np.flatnonzero(g)[np.argsort(r[g])]; pair = rng.random(len(i)//2) < .5; half[i[0:2*len(pair):2]] = pair; half[i[1:2*len(pair):2]] = ~pair                       # of each two neighbours in radius one goes into each half
for l in (2, 4, 6):
    H, D = [], []
    for on in (half, ~half):
        keep = s.st[c].copy(), s.m[c].copy(); k = keep[0].copy(); k[g & ~on] = 3; s.st[c] = k; s.m[c] = keep[1]*2; h = s.local(l); s.st[c], s.m[c] = keep; H.append(.5*q[l]["w1"]**2+h["Y1"]-h["W1"] < h["P1"]); D.append(h["W1"])
    say(f"l = {l}: held, fields made by one half of the bits", H[0]); say(f"l = {l}: held, fields made by the other half", H[1]); say(f"l = {l}: the two halves give the same answer", H[0] == H[1])
    for n, a_ in (("one half", D[0]), ("the other", D[1])): print(m(f"l = {l}: middle value of the wall W, {n}"))
