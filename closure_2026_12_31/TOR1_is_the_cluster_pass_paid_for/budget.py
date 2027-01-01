#!/usr/bin/env python3
"""TOR1, part A: what was made from nothing over whole runs of RULES.md (orig, with the books of tor1.py), against the energies of the galaxy.   python3 -B budget.py
The program's own sum of F (shapes to l = 6) is too high: my grid gives 0.79 (3e10) and 0.885 (1e11) of it for the same bits (energy_made.out, smoothing 3 and 5 kpc, weighed by the bits let go). Both totals are printed."""
import glob, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import tor1 as T, energy as N
R = os.path.join(HERE, "..", "..", "_external_data", "tor1", "runs"); GR = dict(lm=6, ns=256, nth=16); FIX = {"3e10": .79, "1e11": .885}
for f in sorted(glob.glob(R+"/*_orig.json")):
    z = json.load(open(f)); b = z["out"][-1]["book"]
    if z["orb"] == "alone": continue
    s = T.Sim(z["set"], z["gal"], z["orb"], z["N"], z["draw"], grid=GR, rule="orig"); m, v = s.m, s.v-s.vc; K = .5*(m[:, None]*v**2).sum(); W = s.L.Eout[0]; M = m.sum(); V = np.linalg.norm(s.vc); mb = m[-1]; q = N.law(z["gal"]); push = s.U0; wall = abs(s.F0-s.U0); bind = abs(W)-K; R0, R1 = (500, 500) if z['orb'] == 'round500' else map(float, z['orb'][1:].split('_')); V1 = V*R0/R1; mot = .5*M*V*V; mot1 = .5*M*V1*V1   # V1: speed at the inner radius, from the turning momentum
   
    print(f"{z['set']} {z['gal']} {z['orb']} draw {z['draw']}: {b[0]:.0f} of {z['N']} cold bits let go for nothing, {b[0]*mb:.3e} Msun; height at the place (l = 6) {b[1]/max(b[0],1):.0f}, rise of F by the program's own sum {b[4]/max(b[0],1):.0f} for a unit of mass")
    for n, e in (("program's own sum", b[4]*mb), ("with my grid's ratio", b[4]*mb*FIX[z["gal"]])): print(f"    made in all, {n}: {e:.2e} Msun (km/s)^2 = {e/push:.2f} x push part of F at the start ({push:.2e}) = {e/wall:.3f} x its wall part ({wall:.2e}) = {e/bind:.2f} x what gravity binds the galaxy with ({bind:.2e}) = {e/mot1:.4f} x its motion through the cluster where it is fastest ({mot1:.2e}, {V1:.0f} km/s; at the start {mot:.2e}, {V:.0f} km/s)")
    print(f"    the other way: {b[6]:.0f} breakings in touches, priced on spheres at {b[7]/max(b[6],1):.0f}, at the place they cost {b[8]/max(b[6],1):.0f} (l = 6): {(b[7]-b[8])*mb:.2e} paid too much", flush=True)
