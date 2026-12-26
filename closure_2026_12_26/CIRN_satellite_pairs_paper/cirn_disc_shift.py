"""CIRN: what the limits lose if the big galaxy itself moves against its disc. In CIR1's skies the discs of satellites are built with the big galaxy at rest in them. Here every big galaxy gets one further motion along the line of sight, a part f of the satellites' spread of speeds, and the pairs are chosen by the wider rules again. No vote; made while the deposit was prepared.
python3 -B -W ignore cirn_disc_shift.py AXIS -> cirn_disc_shift.out (one side of the UniverseMachine sky; f = 0, 0.10, 0.27)
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys, time; sys.dont_write_bytecode = True
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "CIR1_do_companions_circle"))
import numpy as np, cir1_sky as K
from cir1_lib import *
t0 = time.time(); ax = int(sys.argv[1]); Q = K.sky("um", ax); disc0 = K.disc; o = []; base = None
for f in (0., .10, .27):
    g = np.random.default_rng(77); K.disc = lambda R, vc, rng: (lambda p: (p[0], p[1] + f * vc / 1.55 * g.normal()))(disc0(R, vc, rng)); T = K.claim_a(Q, CUT["wide"], plant=True); T = T[T[:, 6] == 1]; a, ag = T[:, 1], T[:, 2] < 0; n, r = a < 15, (a >= 60) & (a < 120); D = ag[n].mean() - ag[r].mean(); base = D if base is None else base
    o.append("further motion of the big galaxy %.2f of the spread: every galaxy with a disc gives D = %.4f (%d and %d pairs), %.3f of the value at rest" % (f, D, n.sum(), r.sum(), D / base)); print(o[-1], "%.0fs" % (time.time() - t0), flush=True)
o.append("UniverseMachine from side %d, wider rules, whole thin discs" % ax); o.append(END.replace("CIR1", "CIRN")); open(os.path.join(H, "cirn_disc_shift.out"), "w").write("\n".join(o) + "\n")
