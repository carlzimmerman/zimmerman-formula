"""W1: does s39_fit.fit reach the minimum? Same data and template, started from its default point and from the A = 0 solution. python3 w1_fitcheck.py"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,"..")); os.chdir(os.path.join(H,".."))
import numpy as np, s39_fit as F, s39_vars as W, s39_ord as O, s39_try as Y
N=F.names("A")
for z,n in (("clean","ln R (kpc)"),("clean","ln R/Rd"),("beyond","ln y")):
    S=F.build(N,tabs=[W.VAR[n],O.ord_("10")],cut=Y.SAM[z]); b=F.fit(S,A=[0.,1.],q=None,nb=50)
    for nm,st in (("default start",None),("start at the A = 0 solution",b["p"])):
        u=F.fit(S,A=[None,1.],q=None,nb=50,start=st); print(f"{z}, {n}, {nm}: -2 ln L {u['f']:.1f} (A = 0: {b['f']:.1f}); values {np.round(u['val'],3)}",flush=True)
        if st is None:                                   # trace: value along the last direction, and repeatability of eval at the A = 0 point
            free=[0,1,3]
            for t0 in ("zero","as left"):
                if t0=="zero":
                    for g in S: g.t=np.zeros(4)
                e=[g.eval(b["p"],free)[0] for g in S]; print(f"     eval at the A = 0 solution, nuisances started {t0}: {sum(e):.1f}")
