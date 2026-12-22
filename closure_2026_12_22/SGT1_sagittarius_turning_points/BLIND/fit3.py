# ATTACK variant (mine, not frozen): the dwarf must end as light as Sagittarius is: mass within 5 kpc today <= 4e8 Msun (one-sided, 0.1 dex)
# usage: fit3.py FIELD today per_gen gens seed dataset ;  Cloud free 0-2e11
import sys; _b=sys.argv[:]
from fit2 import *
import glob
def one(p,N,seed):
    o,_=stream(p,N,seed); m=measure_sim(o); s=np.linalg.norm(o['x']-o['c'],axis=1); los=(o['c']-SUN)/np.linalg.norm(o['c']-SUN); k=s<1.5; return m,float((s<5).mean()*10**p[5]),float(((o['v'][k]-o['u'])@los).std()) if k.sum()>10 else np.nan
def pen(M5): return (max(0.,math.log10(max(M5,1e3)/4e8))/0.1)**2
rng=np.random.default_rng(7000+SEED+__import__("zlib").crc32((F+DS).encode())%997); t0=time.time(); tag="%s_today_%s_%d"%(F,DS,SEED)
old=np.vstack([np.load(f)[:,:15] for f in glob.glob(WORK+"pool_%s_*.npy"%F)]); c=np.array([chi2(r[11:14],r[:11]) for r in old])+(np.maximum(old[:,5]-9.0,0)/0.25)**2
el=old[np.argsort(c)[:50]]; mu,cov=el[:,:11].mean(0),np.cov(el[:,:11].T)*2.5; mu[~free]=mu0[~free]; cov[~free]=0; cov[:,~free]=0; ALL=[]; fl=0.15*sd0*free
for g in range(NGEN):
    Pp=rng.multivariate_normal(mu,cov+np.diag(fl**2),NP)
    if g==0: k=NP//2; Pp[:k,5]=rng.uniform(8.4,9.5,k); Pp[:k,6]=rng.uniform(0.3,2,k); Pp[:k,7]=rng.uniform(1.5,5,k); Pp[:k,8]=rng.uniform(0,2,k)
    Pp=np.where(Pp<LO,2*LO-Pp,Pp); Pp=np.where(Pp>HI,2*HI-Pp,Pp); Pp=np.clip(Pp,LO,HI); Pp[:,~free]=mu0[~free]
    for p in Pp: m,M5,sg=one(p,4000,int(rng.integers(1<<30))); ALL.append(np.concatenate([p,m,[chi2(m,p)+pen(M5),g,M5,sg]]))
    A=np.array(ALL); o=np.argsort(A[:,14]); el=A[o[:max(25,NP//4)]] if g<3 else A[o[:25]]; mu=el[:,:11].mean(0); cov=np.cov(el[:,:11].T)*1.3; cov[~free]=0; cov[:,~free]=0
    print("gen",g,"n",len(A),"found",int(np.isfinite(A[:,13]).sum()),"best %.2f"%A[o[0],14],"numbers",np.round(A[o[0],11:14],1),"M5 %.1e sig %.1f"%(A[o[0],16],A[o[0],17]),"elite",np.round(mu[free],2),"t %.0f"%(time.time()-t0),flush=True); np.save(WORK+"today_%s.npy"%tag,A)
def rep(p,nd,N=6000):
    z=[one(p,N,int(rng.integers(1<<30))) for _ in range(nd)]; ms=np.array([a[0] for a in z]); ok=np.isfinite(ms).all(1); m=ms[ok].mean(0) if ok.sum()>=nd/2 else np.full(3,np.nan); M5=np.mean([a[1] for a in z]); return chi2(m,p)+pen(M5),p,m,ms[ok].std(0) if ok.sum()>1 else np.full(3,np.nan),M5,float(np.nanmean([a[2] for a in z])),int(ok.sum())
C=[rep(A[k,:11],4) for k in o[:10]]; C.sort(key=lambda z:z[0]); print("repeated",[round(z[0],2) for z in C],flush=True); z=min([rep(C[k][1],8) for k in (0,1)],key=lambda z:z[0]); p=z[1]; ch=chi2(z[2],p) 
res=dict(field=F,variant="today",data=DS,chi2=z[0],chi2_frozen_part=ch,p=pval(z[0]),word="PASSES" if pval(z[0])>=0.05 else "LEANS AGAINST" if pval(z[0])>=0.0027 else "FAILS",params={n:float(x) for n,x,fr in zip(NAMES,p,free) if fr or n=="ML"},numbers=list(map(float,z[2])),draw_sd=list(map(float,z[3])),M5=float(z[4]),sig=z[5],draws=z[6],terms=[round(float(x),2) for x in chi2(z[2],p,parts=True)[1][1]] if ch<900 else None,streams=len(A),secs=time.time()-t0)
json.dump(res,open(WORK+"fit3_%s.json"%tag,"w"),indent=1); print(json.dumps(res),flush=True)
