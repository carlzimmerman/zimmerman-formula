from ripfit import *
import sys,json
foot=sys.argv[1]; G=load(); S=Sample(G,A0[foot]); R=json.load(open("real_%s.json"%foot))["main"]; nz=tuple(R["noise"]); rng=np.random.default_rng(77)
orig=[it[0].copy() for it in S.items]; N=len(G); X=[np.log(g["r"]) for g in G]; U=[(x-x[0])/(x[-1]-x[0]) for x in X]
res=[]; x=np.log(np.clip(nz,1e-9,None))
# columns: X(3) y S D dMS dMD dGS dGD
for k in range(40):
    while True:
        p=rng.permutation(N)
        if not np.any(p==np.arange(N)): break
    for i in range(N):
        M=orig[i].copy()
        for c in (5,7,9): 
            d=orig[p[i]][:,c]; z=d-orig[p[i]][:,:3]@np.linalg.lstsq(orig[p[i]][:,:3],d,rcond=None)[0]
            M[:,c]=np.interp(U[i],U[p[i]],z)
        S.items[i]=(M,)+S.items[i][1:]
    S.cache=None
    f=lambda p:-S.lnLg((p[0],p[1]),nz).sum()       # q and B = q t kept apart (linear)
    r=minimize(f,[.7,0.],method="BFGS",options=dict(gtol=1e-3))
    F=dict(p=r.x,x=x,free=[],fix_ell=None,white=False,coef=lambda p:(p[0],p[1]),gauss=False,nuis=True)
    cs,ch,_=robust(S,F,noisepar=False); q,b=r.x; t=b/q; J=np.array([-b/q**2,1/q]); res.append((t,np.sqrt(J@cs@J),b,np.sqrt(cs[1,1])))
res=np.array(res); m=res[:,0].mean(); sd=res[:,0].std(ddof=1); 
out=dict(mean_t=m,err_mean=sd/40**.5,scatter=sd,claimed_med=float(np.median(res[:,1])),ratio=float(sd/np.median(res[:,1])),ratio_to_main_err=float(sd/R["se"]),mean_b=float(res[:,2].mean()),ratio_b=float(res[:,2].std(ddof=1)/np.median(res[:,3])),max_t=float(res[:,0].max()))
print(foot,out); json.dump(out,open("k1_%s.json"%foot,"w"))
