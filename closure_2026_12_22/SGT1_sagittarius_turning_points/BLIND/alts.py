# other readings of the sky's three numbers against the existing pools; best candidates re-drawn (upper limits on the lowest chi2)
import sys; _g=sys.argv[:]; sys.argv=["x",_g[1],"main"]
from fit2 import *
import glob
A=np.vstack([np.load(f)[:,:15] for f in glob.glob(WORK+"pool_%s_*.npy"%F)]); rng=np.random.default_rng(77); out={}; cache={}
def draws(p,n=5):
    k=tuple(np.round(p,6))
    if k not in cache: ms=np.array([measure_sim(stream(p,6000,int(rng.integers(1<<30)))[0]) for _ in range(n)]); ok=np.isfinite(ms).all(1); cache[k]=ms[ok].mean(0) if ok.sum()>=3 else np.full(3,np.nan)
    return cache[k]
for nm,sub in (("cloud free",np.ones(len(A),bool)),("no cloud",A[:,8]<0.02)):
    if sub.sum()<50: continue
    for ds in ("mine","phase","min4","belo","hern"):
        o,e=DATA[ds]; er=[math.hypot(a,b) for a,b in zip(e,ACC)]; X=A[sub]; c=np.array([chi2(r[11:14],r[:11],o,er) for r in X]); best=(1e9,)
        for i in np.argsort(c)[:7]:
            m=draws(X[i,:11]); q=chi2(m,X[i,:11],o,er)
            if q<best[0]: best=(q,X[i,:11],m)
        P_=pval(best[0]); out[nm+" "+ds]=dict(chi2=best[0],p=P_,word="PASSES" if P_>=0.05 else "LEANS AGAINST" if P_>=0.0027 else "FAILS",numbers=best[2].tolist(),lgM=best[1][5],a=best[1][6],T=best[1][7],ML=best[1][8],data=o,single_best=float(c.min())); print(F,nm,ds,"data",np.round(o,1),"chi2 %.2f p %.3f %s"%(best[0],P_,out[nm+" "+ds]["word"]),"numbers",np.round(best[2],1),"lgM %.2f a %.2f T %.2f ML %.2f"%tuple(best[1][5:9]),flush=True)
json.dump(out,open(WORK+"alts_%s.json"%F,"w"),indent=1)
