"""HFL3: halo signals of HFL1's red galaxy models with rounder outer light. python3 hfl3_tables.py OUT.npz [processes]
Change-over of the outer light: A from 1.5 to 6 half-light radii (as HFL1), B from 1 to 4. Laws in one table: FLAT-A, FLAT-Q, ROUND (HFL1's solver), P, T(5.55), T(178), S-gauss, S-poisson (HFL2's)."""
import os,sys,time; HERE=os.path.dirname(os.path.abspath(__file__)); [sys.path.insert(0,os.path.join(HERE,"..",d)) for d in ("HFL1_halo_flattening","HFL2_window_law_halo_shape")]
import hfl2_tables as T2, hfl1_tables as T1, hfl1_law as H; import numpy as np, multiprocessing as mp
LAWS=["FLAT-A","FLAT-Q","ROUND"]+T2.LAWS; RAMP=dict(A=3,B=2)
def one(j):
    ramp,F,i,q=j; parts=[(1,T1.TR[i],q,H.sersic(4))]; o=(RAMP[ramp],F); t=H.table(H.Shape(H.Body(parts,outer=o))); a=[[np.interp(np.log(T1.X),np.log(t[k][0]),t[k][c]) for c in (1,2)] for k in "AQR"]
    T2.JOBS=[(j,parts,dict(outer=o))]; return j,np.concatenate([np.array(a),T2.one(0)[1]])
def jobs(): return [(r,.3,i,q) for r in "AB" for i in range(len(T1.TR)) for q in (.4,.7)]+[("A",.5,i,q) for i in (1,6) for q in (.4,.7)]
if __name__=="__main__":
    J=jobs(); t0=time.time(); [T2.S.Hm1(s,1.) for s in ("gauss","poisson")]; o={}; print(len(J),"models",flush=True)
    with mp.get_context("fork").Pool(int(sys.argv[2]) if len(sys.argv)>2 else 4) as P:
        for n,(k,a) in enumerate(P.imap_unordered(one,J,chunksize=1)): o["|".join(str(x) for x in k)]=a.astype(np.float32); print(n+1,k,"%.0f s"%(time.time()-t0),flush=True) if n%6==5 else None
    np.savez_compressed(sys.argv[1],X=T1.X,**o); print("done %.0f s"%(time.time()-t0))
