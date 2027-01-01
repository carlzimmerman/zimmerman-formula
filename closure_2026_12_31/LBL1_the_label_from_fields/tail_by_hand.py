#!/usr/bin/env python3
"""LBL1, by hand, after the burst was seen: how deep is the wall of a round piece of calm charge that stands alone? D = G M/(r^2 a0) outside it, so the wall lies where D goes from D0 to D0/2, and
W = integral of a0 b S'(D) dr = c sqrt(G M a0),  c = 1/2 integral of b S'(D) D^(-3/2) dD.   It goes with the root of the piece's charge. No program, no grid, no middle; the piece has to be smaller than sqrt(G M/(a0 D0)).
python3 -B tail_by_hand.py"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import lbl1 as L
D0, B = L.D0, L.B; D = np.linspace(D0/2, D0, 200001); S1 = lambda D: 6*(D-D0/2)*(D0-D)/(D0/2)**3*B           # b S'(D): a parabola between D0/2 and D0 with area b
c = .5*np.trapz(S1(D)*D**-1.5, D)
print(f"W = {c:.3f} sqrt(G M a0)")
for g in ("3e10", "1e11"):
    s = L.Sim("P", g, "alone", 10000, 1, grid=dict(lm=0, ns=256, nth=16), rule="place_t"); s.spheres(); w = float(np.median(s.local(0)["W1"])); m = s.m[s.ns:]; M = m.sum(); q = D0*.75
    print(f"{g}: the program's own wall slope at 0.75 D0 {s.L.fbS1(q):.4f}, by hand {S1(q):.4f}; calm charge {M:.3e} Msun; wall of the whole halo by hand {c*np.sqrt(L.G*M*L.A0):.0f}, in the program at the start {w:.0f} (km/s)^2")
    for n in ((3529, 3409) if g == "3e10" else (4014, 3582)): x = n/len(m); print(f"   a piece of {n} bits ({x:.2f} of the charge): wall {c*np.sqrt(L.G*M*x*L.A0):.0f} (km/s)^2, holds a bit at rest in it up to {np.sqrt(2*c*np.sqrt(L.G*M*x*L.A0)):.0f} km/s; radius at which D = D0 {np.sqrt(L.G*M*x/L.A0/D0):.0f} kpc")
    for x in (.1, .03, .01): print(f"   a piece with {x:.2f} of the charge: wall {c*np.sqrt(L.G*M*x*L.A0):.0f}, up to {np.sqrt(2*c*np.sqrt(L.G*M*x*L.A0)):.0f} km/s, D = D0 at {np.sqrt(L.G*M*x/L.A0/D0):.0f} kpc")
