"""W1: the noise matrix of s39_fit is built from a curve that contains A = 0.5 of the first table (T). Do the scores depend on that 0.5? python3 w1_white.py"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,"..")); os.chdir(os.path.join(H,".."))
import numpy as np, s39_fit as F, s39_ord as O, s39_try as Y
N=F.names("A")
for h in (0.,.5,1.):
    tabs=[lambda x,h=h:2*h*x["T"],Y.T,O.ord_("10")]
    for z in ("clean","clean inside","beyond"):
        S=F.build(N,tabs=tabs,cut=Y.SAM[z]); r=F.fit(S,A=[0.,0.,1.],q=None,nb=200)["f"]; a=F.fit(S,A=[0.,1.,1.],q=None,nb=200)["f"]; t=F.fit(S,A=[0.,None,1.],q=None,nb=200); print(f"noise matrix from A = {h}: {z:13s} round {r:.1f}; action over round {r-a:+.1f}; free size of T {t['val'][1]:+.2f} +- {t['err'][1]:.2f}, gain {r-t['f']:.1f}",flush=True)
