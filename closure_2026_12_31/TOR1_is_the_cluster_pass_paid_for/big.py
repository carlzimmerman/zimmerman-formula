#!/usr/bin/env python3
"""TOR1, part A, the strongest defence of the record: is the wall of the torn-off tail only the roughness of few bits?   python3 -B big.py GAL ORB N T0 T1
RULES.md (orig, set P, draw 1) with N cold bits from the start to T1 billion years; the rounds in which bits are let go between T0 and T1 are written down as rounds.py does (at most 30 of them, those with most bits)."""
import os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import tor1 as T
gal, orb = sys.argv[1:3]; n, t0, t1 = int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]); out = os.path.join(HERE, "..", "..", "_external_data", "tor1", "rounds"); os.makedirs(out, exist_ok=True); a = time.time()
s = T.Sim("P", gal, orb, n, 1, grid=dict(lm=6, ns=256, nth=16), rule="orig"); k = round(t0*250)
for i in range(round(t1*250)):
    if i == k: s.dump = []
    s.go(1)
    if s.dump is not None and len(s.dump) > 30: j = int(np.argmin([q["gone"].sum() for q in s.dump])); s.dump.pop(j)
    if i % 25 == 24: print(f"t {(i+1)/250:.1f} R {np.linalg.norm(s.cen):.0f} share of calm bits {np.mean(s.st[s.ns:] == 1):.3f}, let go so far {s.book[0]:.0f}, height there (l = 6) {s.book[1]/max(s.book[0], 1):.0f}, F rose by {s.book[4]/max(s.book[0], 1):.0f}, {time.time()-a:.0f} s", flush=True)
d = s.dump
if d: np.savez_compressed(f"{out}/{gal}_{orb}_N{n}_{t0:g}_{t1:g}.npz", x=np.array([q["x"] for q in d]), v=np.array([q["v"] for q in d]), cen=np.array([q["cen"] for q in d]), vc=np.array([q["vc"] for q in d]), st=np.array([q["stm"] for q in d]), gone=np.array([q["gone"] for q in d]), H6=np.array([q["H6"] for q in d]), held=np.array([q["held"] for q in d]), m=s.m[-1])
print("rounds kept", len(d), "bits", sum(int(q["gone"].sum()) for q in d))
