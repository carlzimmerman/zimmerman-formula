"""NWT35 quick look: one kick v_k for every cold bit, graded on NWT33's rows. nwt35_rows.py FOOT v1,v2,... [shear]   (needs NWT33's caches; "shear" adds G13a, about a minute per speed)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json,sys,math,os
import numpy as np
HERE_=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE_,"..","NWT33_wanted_share"))
import nwt33_lib as L
K=os.path.join(HERE_,""); f=sys.argv[1]; vs=[float(v) for v in sys.argv[2].split(",")]
T={}
for c in (4.5,7.5):
    o={}
    for t in "abd":
        q=json.load(open(K+f"tab_{c}_{t}.json")); o.update({float(k):v["3.0"] for k,v in q["res"].items()}); RG=np.array(q["RG"])
    xs=np.array(sorted(o)); A=np.array([np.array(o[x])/np.where(np.array(o[0.0])>0,np.array(o[0.0]),1) for x in xs]); T[c]=(xs,np.minimum(A[:,:-1],1.05))
RL=np.log(RG[:-1])
def share(x,y,c):
    def one(cc):
        xs,A=T[cc]; i=np.clip(np.searchsorted(xs,x)-1,0,len(xs)-2); u=np.clip((x-xs[i])/(xs[i+1]-xs[i]),0,1); j=np.clip(np.searchsorted(RL,y)-1,0,len(RL)-2); w=np.clip((y-RL[j])/(RL[j+1]-RL[j]),0,1)
        return (1-u)*((1-w)*A[i,j]+w*A[i,j+1])+u*((1-w)*A[i+1,j]+w*A[i+1,j+1])
    q=np.clip((c-4.5)/3,-.3,1.3); return np.clip((1-q)*one(4.5)+q*one(7.5),0,1.05)
def mk(vk):
    def keep(M200,r,kind):
        c,R=L.pars(M200,L.ZT[kind]); v=np.sqrt(L.G*M200*L.MSUN/(R*L.KPC))/1e3; return share(vk/v,np.log(np.maximum(r/R,1e-3)),c)
    return keep
for vk in vs:
    R=L.rows(mk(vk),f,shear=len(sys.argv)>3); k=mk(vk); s=lambda M,fr,kd: float(k(np.array([M]),np.array([fr*L.pars(M,0)[1]]),kd)[0])
    print(f"[{f}] v_k {vk:5.0f}: {L.show(R)} | failed {R['failed']} | kept at 0.1 R200 of 3e11, 3e12, 7e12: {s(3e11,.1,'disc'):.2f} {s(3e12,.1,'disc'):.2f} {s(7e12,.1,'disc'):.2f}; at 0.28 R200 of 1.1e14, 2.2e14, 1.2e15: {s(1.1e14,.28,'group'):.2f} {s(2.2e14,.28,'group'):.2f} {s(1.2e15,.4,'cluster'):.2f}",flush=True)
