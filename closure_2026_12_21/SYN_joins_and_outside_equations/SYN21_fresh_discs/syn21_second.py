"""SYN21: the peaks law in SHO41's second, separately written fit (I1_independent/i1_fit.py), on the same locked galaxies. Only the law's tables are replaced, for the main mass model and for the round and heavier centre.
python3 -B syn21_second.py -> syn21_second.out. Settings as in i1_locked.py; errors from 40 resamplings of the galaxies. Decides nothing. kappa = 1/2 FITTED."""
import os,sys,copy
sys.dont_write_bytecode=True; HERE=os.path.dirname(os.path.abspath(__file__)); I=os.path.abspath(HERE+"/../../SHO_shutoff_swing/SHO41_probes/I1_independent"); FD=os.environ["SYN21_SCRATCH"]+"/fields"; sys.path.insert(0,I); import i1_fit as F, numpy as np
from multiprocessing import get_context
h=np.log([.015,.062,.067,.617,1.16]); M,D,gk,C=F.data(); KEEP={d:D[d]["T"] for d in ("","_ball","_sphere")}; NEW={d:np.array([np.load(f"{FD}{d}/{n.replace('/','_')}.npz")["T"] for n in M["n"]]) for d in KEEP}
def use(new):
    for d in KEEP: D[d]=dict(D[d],T=(NEW if new else KEEP)[d])
FREE=F.SP.copy(); FREE[6]=.1*F.L10                                              # star scale free by 0.1 dex
def job(a):
    kind,sp,seed,p=a; use(True); s=F.Sam("locked","A"); r=np.random.default_rng(seed); s.w=np.bincount(r.integers(0,s.ng,s.ng),minlength=s.ng).astype(float); return kind,s.fit(h,p=np.array(p),sp=sp,hess=False)[0][7]
if __name__=="__main__":
    O=open(HERE+"/syn21_second.out","w"); w=lambda t:(print(t,flush=True),print(t,file=O,flush=True)); w("SYN21, SHO41's second fit with the peaks law's tables; decides nothing. Size: 0 round relation, 1 the law; gains in -2 ln L at full strength"); J=[]
    for nm,sp in (("star scale held",F.SP),("star scale free by 0.1 dex",FREE)):
        use(True); s=F.Sam("locked","A"); p,f,e,_=s.fit(h,sp=sp); z={q:s.fit(h,fixed={7:q},sp=sp,hess=False) for q in (0.,1.)}; use(False); a=F.Sam("locked","A"); act=a.fit(h,fixed={7:1.},sp=sp,hess=False); w(f"   {nm}: {s.ng} galaxies, size of this law {p[7]:+.2f} (curvature error {e[7]:.2f}), a0 {np.exp(p[0]):.2f}, star scale {np.exp(p[6]):.2f}; this law over the round relation {z[0.][1]-z[1.][1]:+.1f}, over the action's own field {act[1]-z[1.][1]:+.1f}"); J+=[(nm,sp,i,p.tolist()) for i in range(40)]
    with get_context("fork").Pool(4) as po: R=po.map(job,J,chunksize=2)
    for nm in ("star scale held","star scale free by 0.1 dex"): v=np.array([r[1] for r in R if r[0]==nm]); w(f"   {nm}: resampled galaxies give {v.mean():+.2f}, spread {v.std(ddof=1):.2f}")
