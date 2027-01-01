#!/usr/bin/env python3
"""TOR1, added after set P's outcome (DEPARTURES.md, 5): which partners paid for letting go in the runs "paid". The program is tor1.py with a counter in its round of touches; snapshots of the finished runs are taken up and go on for a tenth of a billion years.   python3 -B who_pays.py"""
import ctypes, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import tor1 as T
R = os.path.join(HERE, "..", "..", "_external_data", "tor1", "runs"); a = "s=c->paid?pay(c,i,-1,si,0,w,s,tch):lgo(c,i,si,w,s,tch);"; b = "void meet(int n,ctx*c,"
assert T.SRC.count(a) == 1 and T.SRC.count(b) == 1
T.SRC = T.SRC.replace(b, "long KN[4];\n"+b).replace(a, "{int b0=tch[i];"+a+"if(c->paid&&tch[i]==3&&b0!=3)KN[k]++;}")
tot = np.zeros(5)
for gal, orb, t in (("3e10", "round500", 2), ("1e11", "o1000_150", 1), ("1e11", "o1000_150", 2), ("1e11", "o1000_150", 3), ("1e11", "round500", 2), ("3e10", "o1000_150", 2)):
    z = np.load(f"{R}/P_{gal}_{orb}_d1_paid_t{t}.npz"); s = T.Sim("P", gal, orb, 10000, 1, grid=dict(lm=6, ns=256, nth=16), rule="paid"); K = (ctypes.c_long*4).in_dll(s.L, "KN"); K[:] = [0]*4
    s.cen[:], s.vc[:] = z["cen"], z["vc"]; s.x[:] = z["x"]+z["cen"]; s.v[:] = z["v"]+z["vc"]; s.st[:] = z["st"]; s.force(); s.book[:] = 0; R0 = np.linalg.norm(s.cen); s.go(25); k = np.array(K[:]); own = s.book[0]-k.sum(); tot += np.r_[k, own]
    print(f"{gal} {orb} from {t} billion years, R {R0:.0f} to {np.linalg.norm(s.cen):.0f} kpc: {s.book[0]:.0f} let go; paid by the cluster's loose charge {k[0]}, its calm charge {k[1]}, calm charge of other galaxies {k[2]}, its broken charge {k[3]}; by a bit of this galaxy {own:.0f}", flush=True)
print("all together, shares: loose %.2f, calm %.2f, other galaxies %.2f, BROKEN %.2f, own %.2f" % tuple(tot/tot.sum()))
