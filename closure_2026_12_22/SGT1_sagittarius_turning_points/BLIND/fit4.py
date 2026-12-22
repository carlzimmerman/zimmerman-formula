# LIKE FOR LIKE: every computed stream is measured exactly as the sky is (from the Sun, frozen longitude windows and distance windows, |B|<9, Gaussian + power law, 3 per cent distance errors, >=8 stars per bin)
# usage: fit4.py FIELD main per_gen gens seed dataset nstars
import sys; _b=sys.argv[:]
from fit2 import *
import glob
NS=int(_b[7]) if len(_b)>7 else 10000
def seen(x,seed,frac=0.03):
    r=np.random.default_rng(seed); X=x-SUN; d=np.linalg.norm(X,axis=1); V=X@A_SGR.T; L=np.degrees(np.arctan2(V[:,1],V[:,0]))%360; return (360-L)%360,np.degrees(np.arcsin(V[:,2]/d)),d*(1+frac*r.normal(size=len(d)))
def skynum(x,seed=0,st=0.):
    lt,Bt,d=seen(x,seed); out=[]; near=np.abs(Bt)<9
    for lo,hi,a,b in ((30,110,30.,70.),(130,200,60.,130.)):
        ph,rr,ee=[],[],[]; w=near&(d>=a)&(d<=b)
        for l in np.arange(lo+st,hi,5):
            q=d[w&(lt>=l)&(lt<l+5)]
            if len(q)<8: continue
            c=fitmix(q,a,b,nstart=4); Y=pos_from_lamtilde(np.array([l+2.5]),np.array([0.]),np.array([c[1]])); r_,p_=rphi(Y); ph.append(p_[0]);rr.append(r_[0]);ee.append(max(c[2]/math.sqrt(max(c[0]*len(q),1.)),0.05))
        out.append(turn(ph,rr,ee) if len(ph)>=4 else None)
    a,b=out; return np.array([a[0] if a else np.nan,b[0] if b else np.nan,abs((b[1]-a[1]+180)%360-180) if a and b else np.nan])
def one(p,N,seed):
    o,_=stream(p,N,seed,dtmyr=3.0); s=np.linalg.norm(o['x']-o['c'],axis=1); return skynum(o['x'],seed),measure_sim(o),float((s<5).mean()*10**p[5])
if __name__=="__main__":
    rng=np.random.default_rng(9000+SEED+__import__("zlib").crc32((F+DS).encode())%997); t0=time.time(); tag="%s_%s_%s_%d"%(F,VAR,DS,SEED)
    old=np.vstack([np.load(f)[:,:15] for f in glob.glob(WORK+"pool_%s_*.npy"%F)]); c=np.array([chi2(r[11:14],r[:11]) for r in old]); el=old[np.argsort(c)[:200:4]]; mu,cov=el[:,:11].mean(0),np.cov(el[:,:11].T)*2.5; mu[~free]=mu0[~free]; cov[~free]=0; cov[:,~free]=0; ALL=[]; fl=0.15*sd0*free
    for g in range(NGEN):
        Pp=rng.multivariate_normal(mu,cov+np.diag(fl**2),NP)
        if g==0:
            k=NP//2; Pp[:k,5]=rng.uniform(8.6,9.69,k); Pp[:k,6]=rng.uniform(0.3,2,k); Pp[:k,7]=rng.uniform(1.5,5,k)
            if free[8]: Pp[:k,8]=rng.uniform(0,2,k)
        Pp=np.where(Pp<LO,2*LO-Pp,Pp); Pp=np.where(Pp>HI,2*HI-Pp,Pp); Pp=np.clip(Pp,LO,HI); Pp[:,~free]=mu0[~free]
        for p in Pp: m,mg,M5=one(p,NS,int(rng.integers(1<<30))); ALL.append(np.concatenate([p,m,[chi2(m,p),g,M5],mg]))
        A=np.array(ALL); o=np.argsort(A[:,14]); el=A[o[:max(24,NP//4)]] if g<3 else A[o[:24]]; mu=el[:,:11].mean(0); cov=np.cov(el[:,:11].T)*1.3; cov[~free]=0; cov[:,~free]=0
        print("gen",g,"n",len(A),"found",int(np.isfinite(A[:,13]).sum()),"best",np.round(A[o[:4],14],2),"numbers",np.round(A[o[0],11:14],1),"GC way",np.round(A[o[0],17:20],1),"elite",np.round(mu[free],2),"t %.0f"%(time.time()-t0),flush=True); np.save(WORK+"skyfit_%s.npy"%tag,A)
    def rep(p,nd):
        z=[one(p,NS,int(rng.integers(1<<30))) for _ in range(nd)]; ms=np.array([a[0] for a in z]); mg=np.array([a[1] for a in z]); ok=np.isfinite(ms).all(1); m=np.median(ms[ok],0) if ok.sum()>=nd/2 else np.full(3,np.nan); return chi2(m,p),p,m,ms[ok].std(0) if ok.sum()>1 else np.full(3,np.nan),np.mean([a[2] for a in z]),np.nanmean(mg,0),int(ok.sum()),float(np.median([chi2(x,p) for x in ms]))
    C=[rep(A[k,:11],5) for k in o[:10]]; C.sort(key=lambda z:z[0]); print("repeated",[round(z[0],2) for z in C],flush=True); z=min([rep(C[k][1],8) for k in (0,1,2)],key=lambda z:z[0]); p=z[1]
    res=dict(field=F,variant=VAR,measure="sky way",data=DS,chi2=z[0],p=pval(z[0]),word="PASSES" if pval(z[0])>=0.05 else "LEANS AGAINST" if pval(z[0])>=0.0027 else "FAILS",median_single_draw_chi2=z[7],params={n:float(x) for n,x,fr in zip(NAMES,p,free) if fr or n=="ML"},numbers=list(map(float,z[2])),draw_sd=list(map(float,z[3])),M5=float(z[4]),gc_way=list(map(float,z[5])),draws_found=z[6],terms=[round(float(x),2) for x in chi2(z[2],p,parts=True)[1][1]] if z[0]<900 else None,streams=len(A),secs=time.time()-t0)
    json.dump(res,open(WORK+"fit4_%s.json"%tag,"w"),indent=1); print(json.dumps(res),flush=True)
