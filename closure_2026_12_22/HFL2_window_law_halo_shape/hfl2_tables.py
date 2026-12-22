"""HFL2: tables of A(R) and DeltaSigma(R) for HFL1's galaxy models under the window law. python3 hfl2_tables.py OUT.npz [processes]. Laws: P, T(5.55) (extra part in balls up to 50 r_M), T(178) (15 r_M), S-gauss, S-poisson."""
import sys,time; import hfl2_window as W, hfl2_soft as S
import numpy as np, multiprocessing as mp, hfl1_tables as TB
LAWS=["P","T(5.55)","T(178)","S-gauss","S-poisson"]
def one(i):
    key,parts,kw=JOBS[i]; b=W.H1.Body(parts,outer=kw.get("outer")); r,T,_=W.table(b,(None,50.,15.)); q=[t for t in T]+[S.table(b,s)[1] for s in ("gauss","poisson")]
    return key,np.array([[np.interp(np.log(TB.X),np.log(r),v) for v in t] for t in q])
if __name__=="__main__":
    JOBS=[j for j in TB.jobs() if not str(j[0][1]).startswith("efe")]; t0=time.time(); print(len(JOBS),"models",flush=True); [S.Hm1(s,1.) for s in ("gauss","poisson")]; P=mp.get_context("fork").Pool(int(sys.argv[2]) if len(sys.argv)>2 else 5); o={}
    for n,(k,a) in enumerate(P.imap_unordered(one,range(len(JOBS)),chunksize=1)):
        o["|".join(str(x) for x in k)]=a.astype(np.float32)
        if n%20==19: print(n+1,"%.0f s"%(time.time()-t0),flush=True)
    np.savez_compressed(sys.argv[1],X=TB.X,**o); print("done","%.0f s"%(time.time()-t0))
