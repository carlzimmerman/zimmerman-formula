"""SYN24: a row whose start search wanders: full runs side by side from a grid of starts; the one that meets today's speeds best is kept (chosen by the speeds only, the drift is not looked at).
python3 -B syn24_grid.py canonical t3 460,41.8 460,42.4 ..."""
import sys,json
import numpy as np
import syn24_return as R, hub
S=R.S; ft,tag=sys.argv[1:3]; Q=[[float(z) for z in q.split(",")] for q in sys.argv[3:]]
def search(ft,row,guess,J=None,full=None,eng=None,**k):
    T=S.target(row)
    def shot(q):
        s=S.one(ft,row,q[0],q[1],full[0],nt=1,dt=2.,nstar=full[1],eng=eng); r,H=S.fly(s); e=np.array([r["vr"],r["vt"]])-T; print(tag,ft,"start",q,"speeds off by",e.round(1) if r["reached"] else "not reached",f"closest {r['low']:.1f}, {r['t']:.0f} Myr",flush=True); return (e if r["reached"] else e+999.,r,s,H,np.array(q))
    Z=hub.par([lambda q=q:shot(q) for q in Q]); return min(Z,key=lambda z:abs(z[0]).max()),np.array(J),None
S.search=search; hub.run([lambda:R.row(ft,tag)])
