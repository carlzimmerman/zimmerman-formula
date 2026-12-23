"""SYN24, addendum A2: the far stars take the same shift and kick as the disc. Stars have no mass, so the starts of the rows without it serve; a row whose speeds today miss by more than 4 km/s goes back to the ordinary search.
SYN23_CHIP=1 python3 -B syn24_plus.py canonical:u1 alt:y3 ..."""
import sys
import numpy as np
import syn24_return as R, hub
S=R.S; old=S.search
def search(ft,row,guess,J=None,full=None,eng=None,**k):
    T=S.target(row); q=np.array(guess,float); s=S.one(ft,row,q[0],q[1],full[0],nt=1,dt=2.,nstar=full[1],eng=eng); r,H=S.fly(s); e=np.array([r["vr"],r["vt"]])-T; print(eng.tag,ft,"start",q.round(1),"speeds off by",e.round(1),f"closest {r['low']:.1f}",flush=True)
    if r["reached"] and abs(e).max()<4: return (e,r,s,H,q),np.array(J),None
    return old(ft,row,guess,J=J,full=full,eng=eng,known=[(q,e)] if r["reached"] else (),**{a:b for a,b in k.items() if a!="known"})
S.search=search; hub.run([lambda z=q.split(":"):R.row(z[0],z[1]) for q in sys.argv[1:]])
