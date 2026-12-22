"""MSS1 blind: N of all lone hosts from the speeds (what LVM1 was handed), by the KND1 blind program's own fit, no central speed asked.
usage: MSS1B_TMP=<knd1 folder with prep.npz> nmotion.py draws ; writes nmotion.json there"""
import sys, json, os
import numpy as np
from multiprocessing import Pool
import copy_knd1 as K
R={"headline":{}, "pairs weighted":dict(pairw=True), "one number profile":dict(own=False)}
def one(a):
    k,s=a; D=K.load(); o=K.measure(D,K.Cfg(needv=False,**R[k]),None if s is None else np.random.default_rng(s),part2=False)
    return [o[f]["N0"][c] for f in K.A0 for c in (1,0)]
if __name__=="__main__":
    n=int(sys.argv[1]); J={}
    with Pool(2) as p:
        for k in R:
            x=one((k,None)); J[k]={f:dict(N=x[2*i:2*i+2]) for i,f in enumerate(K.A0)}
            if k=="headline":
                b=np.array(p.map(one,[(k,s) for s in range(n)],chunksize=4))
                for i,f in enumerate(K.A0): J[k][f]["pc"]=np.percentile(b[:,2*i:2*i+2],[2.5,50,97.5],axis=0).T.tolist()
            print(k,J[k],flush=True)
    json.dump(J,open(os.path.join(K.TMP,"nmotion.json"),"w"),indent=1)
