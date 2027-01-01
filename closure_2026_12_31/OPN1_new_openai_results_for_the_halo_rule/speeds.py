#!/usr/bin/env python3
"""OPN1, two small tables for the limits of lemmas A: (1) touches against turns; (2) below which relative speed clause 3(b) of set P lets a touch of two labels do nothing. python3 -B speeds.py > speeds.out
Nothing is moved in time. Push, recipe and bodies as in lemma_check.py (RULES.md of LTF1, sections 2, 4, 5). Units kpc, km/s, Msun; alt a0.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED."""
import os, re
import numpy as np
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "lemma_check.py")).read()
exec(src[src.index("D0, EPS, B, G, A0"):src.index("E1 = D0")]); E1 = D0/(1-D0); exec(src[src.index("def Eh(x)"):src.index("KNOWN = {")].rstrip().rstrip(";"))   # constants, push, halo recipe and the four bodies: the same lines
F = (.1, .25, .5, .75, .95); r = np.geomspace(.1, 1500, 30000)
print("at 0.1, 0.25, 0.5, 0.75, 0.95 of the edge")
for k, (Ms, Re) in BOD.items():
    mc, i = halo(Ms, Re, r); D = G*mc/(r*r*A0); a = Re/1.8153; g = G*Ms*np.minimum((r/(r+a))**2/(60/61)**2, 1)/(r*r); nu = KM*GYR*np.gradient(mc, r)/(4*np.pi*r*r); at = lambda f, y: float(np.interp(f*r[i], r, y))
    v = [np.sqrt(f*r[i]*(at(f, g)+A0*at(f, D))) for f in F]; turn = [2*np.pi*f*r[i]/q/GYR for f, q in zip(F, v)]
    print(f"{k:5s} one turn at the round speed {', '.join(f'{x:.2f}' for x in turn)} billion years | touches in one turn {', '.join(f'{x*at(f, nu):.1f}' for f, x in zip(F, turn))}")
    Y = lambda x: outward(A0*E(x*D), r)                         # depth of push of a label with the share x
    for x in (.5, .7, .9, 1.): y = (Y(x)+Y(1-x))/2; print(f"      shares {x:.1f} and {1-x:.1f}: a touch of the two labels does nothing below {', '.join(f'{np.sqrt(.2*at(f, y)):.0f}' for f in F)} km/s; with the smaller of the two depths in place of the mean {', '.join(f'{np.sqrt(.2*at(f, np.minimum(Y(x), Y(1-x)))):.0f}' for f in F)}")
print("Termination line: OPN1; information only; adopts nothing; moves no gate word.")
