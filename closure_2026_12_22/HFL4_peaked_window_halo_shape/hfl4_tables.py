"""HFL4: shape and round signals of HFL1's red galaxy models under the peaked window law, m = 3 and 4. python3 hfl4_tables.py OUT.npz [processes]
Same keys as HFL1's and HFL2's tables, and HFL3's rounder outer light (A: change-over 1.5 to 6 half-light radii, B: 1 to 4) at F = 0.3."""
import hfl4_peak as P, sys,time; import numpy as np, multiprocessing as mp, hfl1_tables as TB
def jobs():
    J=[j for j in TB.jobs() if j[0][0] in ("red","seen") and j[0][1]!="efe"]
    return J+[(("red",r,i,q),[(1,TB.TR[i],q,P.H1.sersic(4))],dict(outer=(o,.3))) for r,o in (("A",3),("B",2)) for i in range(len(TB.TR)) for q in (.4,.7)]
def one(j):
    key,parts,kw=JOBS[j]; r,T,_=P.table(P.H1.Body(parts,outer=kw.get("outer"))); return key,np.array([[np.interp(np.log(TB.X),np.log(r),v) for v in t] for t in T])
if __name__=="__main__":
    JOBS=jobs(); t0=time.time(); [P.strength(m,1.) for m in (3,4)]; b=P.H1.Body([(1,1.,.6,P.H1.sersic(1))]); P.table(b); o={}; print(len(JOBS),"models, ready after %.0f s"%(time.time()-t0),flush=True)
    with mp.get_context("fork").Pool(int(sys.argv[2]) if len(sys.argv)>2 else 4) as Q:
        for n,(k,a) in enumerate(Q.imap_unordered(one,range(len(JOBS)),chunksize=1)):
            o["|".join(str(x) for x in k)]=a.astype(np.float32)
            if n%20==19: print(n+1,"%.0f s"%(time.time()-t0),flush=True)
    np.savez_compressed(sys.argv[1],X=TB.X,**o); print("done %.0f s"%(time.time()-t0))
