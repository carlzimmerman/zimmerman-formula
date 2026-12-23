"""MSS2 blind: LVM1's motion side. N of all lone hosts from the speeds by the KND1 blind program's fit (no central speed asked),
each colour with its measured number profile, every pair counted with its chance to be a true companion (R5).
usage: MSS2_CFG=.. MSS2_TMP=<knd1 folder with prep.npz> nmotion.py draws ; writes nmotion.json (the table LVM1 reads)"""
import sys, json, os
import numpy as np
from multiprocessing import Pool
import copy_knd1 as K
R={"headline":{}, "one number slope":dict(single=True), "orbits beta -0.25":dict(beta=(-.25,-.25)), "orbits beta +0.25":dict(beta=(.25,.25)),
   "two-body force":dict(two=True), "pairs weighted":dict(pairw=True), "old average":dict(oldavg=True)}
def one(a):
    k,s=a; D=K.load(); o=K.measure(D,K.Cfg(needv=False,**R[k]),None if s is None else np.random.default_rng(s),part2=False)
    return [o[f]["N0"][c] for f in K.A0 for c in (1,0)]+[o["s0"][1],o["s0"][0]]
if __name__=="__main__":
    n=int(sys.argv[1]); out=dict(N_HAND={},RANGE={},OLD={})
    with Pool(K.S_.NP) as p:
        X=dict(zip(R,p.map(one,[(k,None) for k in R],chunksize=1))); b=np.array(p.map(one,[("headline",s+K.S_.SEED+50000) for s in range(n)],chunksize=4))
    for k in R:
        t=out["OLD"] if k=="old average" else out["N_HAND"]; v={f:X[k][2*i:2*i+2] for i,f in enumerate(K.A0)}
        if k=="old average": out["OLD"]=v
        else: t[k]=v
        print("%-20s N red/blue canonical %.2f / %.2f  alt %.2f / %.2f"%(k,*X[k][:4]))
    for i,f in enumerate(K.A0):
        q=np.percentile(b[:,2*i:2*i+2],[2.5,97.5],axis=0).T; out["RANGE"][f]=q.tolist(); print("95 per cent",f,"red",np.round(q[0],2),"blue",np.round(q[1],2),"sd",np.round(b[:,2*i:2*i+2].std(0),2))
    json.dump(out,open(os.path.join(K.TMP,"nmotion.json"),"w"),indent=1)
