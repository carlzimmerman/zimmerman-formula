# usage: fit.py FIELD VARIANT [streams per generation] [generations] [seed] [dataset]
from sgt import *
import time
F,VAR=(sys.argv[1],sys.argv[2]) if len(sys.argv)>2 else ("B_canonical","main"); NP=int(sys.argv[3]) if len(sys.argv)>3 else 120; NGEN=int(sys.argv[4]) if len(sys.argv)>4 else 8; SEED=int(sys.argv[5]) if len(sys.argv)>5 else 1; DS=sys.argv[6] if len(sys.argv)>6 else "mine"
ACC=(1.5,5.5,3.0)
DATA={"undoC":((47.38+4.2,101.13+10.0,106.96-1.7),(0.15,0.8,2.7)),"phase":((47.35,99.9,99.6),(0.15,0.8,2.7)),"min4":((47.4,99.1,95.0),(0.15,0.8,2.0)),"mine":((47.38,101.13,106.96),(0.15,0.80,2.69)),"belo":((47.8,102.5,93.2),(0.5,2.5,3.5)),"hern":((45.9,98.4,99.0),(0.5,0.3,1.3))}
OBS,ED=DATA[DS]; ERR=[math.hypot(a,b) for a,b in zip(ED,ACC)]
def chi2(m,p,obs=OBS,err=ERR,parts=False):
    if not np.all(np.isfinite(m)): return (1e3,None) if parts else 1e3
    d,vr,a,b,vs=p[:5]; w=[1/err[0]**2,1/err[1]**2]
    s=(obs[0]*m[0]*w[0]+obs[1]*m[1]*w[1]+26.5*d+1/0.03**2)/(obs[0]**2*w[0]+obs[1]**2*w[1]+26.5**2+1/0.03**2)
    t=[((m[0]-s*obs[0])/err[0])**2,((m[1]-s*obs[1])/err[1])**2,((m[2]-obs[2])/err[2])**2,(d-26.5*s)**2,((s-1)/0.03)**2,((vr-142)/2)**2,((a+2.692)/0.03)**2,((b+1.359)/0.03)**2,((vs-245.6)/3)**2]
    return (sum(t),(s,t)) if parts else sum(t)
def pval(c,k=3):
    from scipy.stats import chi2 as X; return float(X.sf(c,k))
# parameters: d vr pma pmd vsun | log10M  a  T  Mlmc/1e11 | log10 M200  c
NAMES=["d","vr","pma","pmd","vsun","lgM","a","T","ML","lgM200","c"]
LO=np.array([22.5,134,-2.812,-1.479,233.6,8.0,0.2,1.5,0.0,11.3,3.]); HI=np.array([30.5,150,-2.572,-1.239,257.6,math.log10(5e9),2.0,5.0,2.0,12.4,30.])
mu0=np.array([26.5,142,-2.692,-1.359,245.6,9.2,1.0,3.0,1.0,11.9,12.]); sd0=np.array([1.0,2,0.03,0.03,3,0.35,0.45,1.0,0.6,0.2,6.])
free=np.ones(11,bool)
if F!="NFW2": free[9:]=False
if VAR=="v1": free[8]=False; mu0[8]=0.0
if VAR=="v2": free[8]=False; mu0[8]=1.5
if VAR=="m1e9": HI[5]=9.0
if VAR=="m5e8": HI[5]=math.log10(5e8)
if F!="NFW2": V2=field(F)
WL=phase(LMC_EQ,49.6,262.,1.91,0.23)   # the Sun's motion enters the Cloud too: recomputed below
def stream(p,N,seed,mode=0,**kw):
    v2=field("NFW2",M200=10**p[9],c=p[10]) if F=="NFW2" else V2
    uv=(UVW[0],p[4],UVW[2]); ws=phase(SGR_EQ,p[0],p[1],p[2],p[3],uv); wl=phase(LMC_EQ,49.6,262.,1.91,0.23,uv)
    o,inf=simulate(v2,ws,wl,p[8]*1e11,10**p[5],p[6],p[7],N,seed,mode=mode,dtmyr=kw.pop('dtmyr',2.0),**kw); return o,inf
def main():
    import glob
    rng=np.random.default_rng(1000*SEED+__import__("zlib").crc32((F+VAR+DS).encode())%997); t0=time.time(); ALL=[]; tag="%s_%s_%s_%d"%(F,VAR,DS,SEED); sd_floor=0.12*sd0*free
    files=[f for f in glob.glob(WORK+"pool_%s_*.npy"%F)]; old=np.vstack([np.load(f)[:,:15] for f in files]); fix=mu0[8]
    c=np.array([chi2(r[11:14],r[:11]) for r in old]); 
    if VAR in("v1","v2"): c=c+((old[:,8]-fix)/0.35)**2
    if VAR[0]=="m" and VAR!="main": c=c+(np.maximum(old[:,5]-HI[5],0)/0.1)**2
    el=old[np.argsort(c)[:40]]; mu,cov=el[:,:11].mean(0),np.cov(el[:,:11].T)*1.8; mu[~free]=mu0[~free]; cov[~free]=0; cov[:,~free]=0; print("warm start from",len(old),"streams, best",np.sort(c)[:4],flush=True)
    for g in range(NGEN):
        n=NP
        Pp=rng.multivariate_normal(mu,cov+np.diag(sd_floor**2),n)
        if False:
            for j in (5,6,7,8,9,10):
                if free[j]: Pp[:,j]=rng.uniform(LO[j],HI[j],n)
        Pp=np.where(Pp<LO,2*LO-Pp,Pp); Pp=np.where(Pp>HI,2*HI-Pp,Pp); Pp=np.clip(Pp,LO,HI); Pp[:,~free]=mu0[~free]
        for i in range(n):
            o,_=stream(Pp[i],4000,int(rng.integers(1<<30))); m=measure_sim(o); ALL.append(np.concatenate([Pp[i],m,[chi2(m,Pp[i]),g]]))
        A=np.array(ALL); o=np.argsort(A[:,14]); el=A[o[:30]]
        mu=el[:,:11].mean(0); cov=np.cov(el[:,:11].T)*1.3; cov[~free]=0; cov[:,~free]=0
        print("gen",g,"n",len(A),"mean",np.round(A[o[:10],11:14].mean(0),1),"found",int(np.isfinite(A[:,13]).sum()),"best chi2 %.2f"%A[o[0],14],"elite mean",np.round(mu[free],3),"t %.0f s"%(time.time()-t0),flush=True); np.save(WORK+"pool_%s.npy"%tag,A)
    def avg(p,nd,N=6000):
        ms=np.array([measure_sim(stream(p,N,int(rng.integers(1<<30)))[0]) for _ in range(nd)]); ok=np.isfinite(ms).all(1); m=ms[ok].mean(0) if ok.sum()>=max(2,nd//2) else np.full(3,np.nan); return m,(ms[ok].std(0) if ok.sum()>1 else np.full(3,np.nan)),int(ok.sum())
    o=np.argsort(A[:,14])[:8]; cand=[]
    for k in o: m,s,nk=avg(A[k,:11],4); cand.append((chi2(m,A[k,:11]),A[k,:11],m,s,nk))
    cand.sort(key=lambda z:z[0]); print("best of repeated draws",[round(z[0],2) for z in cand],flush=True)
    # local surrogate: linear + square terms from the streams around the best, then minimise and test with draws
    from scipy.optimize import minimize
    for it in range(3):
        b=cand[0][1]; idx=np.where(free)[0]; sc=sd0[idx]; Z=(A[:,:11][:,idx]-b[idx])/sc; w=np.exp(-0.5*(Z**2).sum(1)/ (len(idx)*0.5))*np.isfinite(A[:,13])*(A[:,14]<60)
        k=w>1e-4
        if k.sum()<40: break
        def X(Z): return np.column_stack([np.ones(len(Z)),Z,Z**2])
        Y=np.nan_to_num(A[:,11:14]); W=np.sqrt(w[k])[:,None]; co=np.linalg.lstsq(np.vstack([X(Z[k])*W,np.diag([0.]+[0.02]*len(idx)+[0.3]*len(idx))]),np.vstack([Y[k]*W,np.zeros((2*len(idx)+1,3))]),rcond=None)[0]
        co[0]+=cand[0][2]-(X(np.zeros((1,len(idx))))@co)[0]
        def f(z):
            p=b.copy(); p[idx]=b[idx]+z*sc; pen=1e2*np.sum(np.maximum(LO-p,0)**2/sd0**2+np.maximum(p-HI,0)**2/sd0**2); p=np.clip(p,LO,HI); return chi2((X(((p[idx]-b[idx])/sc)[None])@co)[0],p)+pen+0.02*np.sum(z**2)
        r=minimize(f,np.zeros(len(idx)),method="Powell",bounds=[(-1.2,1.2)]*len(idx),options=dict(maxiter=30)); p=b.copy(); p[idx]=np.clip(b[idx]+r.x*sc,LO[idx],HI[idx]); m,s,nk=avg(p,6); cand.append((chi2(m,p),p,m,s,nk)); cand.sort(key=lambda z:z[0]); print("refine",it,"surrogate %.2f got %.2f best %.2f"%(r.fun,chi2(m,p),cand[0][0]),flush=True)
        # more streams round the best
        for i in range(40):
            q=np.clip(b+rng.normal(size=11)*0.3*sd0*free,LO,HI); o_,_=stream(q,4000,int(rng.integers(1<<30))); mm=measure_sim(o_); A=np.vstack([A,np.concatenate([q,mm,[chi2(mm,q),99]])])
        np.save(WORK+"pool_%s.npy"%tag,A)
    c,p,_,_,_=cand[0]; m,s,nk=avg(p,8); c,(sc_,t)=chi2(m,p,parts=True); 
    res=dict(field=F,variant=VAR,data=DS,chi2=c,p=pval(c),word="PASSES" if pval(c)>=0.05 else "LEANS AGAINST" if pval(c)>=0.0027 else "FAILS",params={n:float(x) for n,x,fr in zip(NAMES,p,free) if fr or n=="ML"},numbers=list(map(float,m)),draw_sd=list(map(float,s)),draws=nk,scale=sc_,terms=[round(float(x),2) for x in t],streams=len(A),cands=[float(z[0]) for z in cand[:5]],secs=time.time()-t0)
    json.dump(res,open(WORK+"fit_%s.json"%tag,"w"),indent=1); print(json.dumps(res),flush=True)
if __name__=="__main__": main()
