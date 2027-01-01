#!/usr/bin/env python3
"""TOR1, part A: the bits that RULES.md lets go next, with all places, for energy_made.py.   python3 -B rounds.py GAL ORB T [SKIP]   SKIP: billion years to go on before writing down begins
RULES.md's own run (orig, 10,000 bits, draw 1, LBL1's snapshot at T billion years) goes on for 0.1 billion years, nothing changed. Every round in which bits are let go is written down:
places of all cold bits round the galaxy's middle, their states before the letting go, which went, the height at the place by lbl1.py's fields (l = 6), for comparison only."""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import checks as C, tor1 as T
gal, orb, t = sys.argv[1:4]; skip = float(sys.argv[4]) if len(sys.argv) > 4 else 0; out = os.path.join(HERE, "..", "..", "_external_data", "tor1", "rounds"); os.makedirs(out, exist_ok=True)
s = C.take(T, "orig", gal, orb, int(t)); s.go(round(skip*250)); s.book[:] = 0; s.dump = []; s.go(25); d = s.dump; t = f"{float(t)+skip:g}"; n = [int(q["gone"].sum()) for q in d]
if d: np.savez_compressed(f"{out}/{gal}_{orb}_t{t}.npz", x=np.array([q["x"] for q in d]), v=np.array([q["v"] for q in d]), cen=np.array([q["cen"] for q in d]), vc=np.array([q["vc"] for q in d]), st=np.array([q["stm"] for q in d]), gone=np.array([q["gone"] for q in d]), H6=np.array([q["H6"] for q in d]), held=np.array([q["held"] for q in d]), m=s.m[-1])
print(f"{gal} {orb} {t}: rounds with letting go {len(d)} of 25, bits {sum(n)}, most in one round {max(n) if n else 0}; height there (l = 6) {s.book[1]/max(s.book[0], 1):.0f}, rise of F by the program's own sum {s.book[4]/max(s.book[0], 1):.0f}; broken in touches {s.book[6]:.0f}: priced on spheres {s.book[7]/max(s.book[6],1):.0f}, at the place {s.book[8]/max(s.book[6],1):.0f} (km/s)^2", flush=True)
