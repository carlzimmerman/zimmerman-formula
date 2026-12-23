"""RBS1 blind second program. Written from FROZEN_CRITERIA.md and the catalogue only.
Stages, in this order:  sample | mocks | real | robust | after | mocks2 | report
(rbs1_blind.out is their printed output joined; intermediate files sit in a temporary folder, RBS1B_CACHE)
Information only; kappa = 1/2, 5.41 and L* FITTED; the two footings are never pooled."""
import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v,"1")
import sys, json, tempfile, time
from multiprocessing import Pool
import numpy as np
import sel as S_; LM=S_.LM   # MSS2
from scipy.spatial import cKDTree
from scipy.integrate import cumulative_trapezoid, trapezoid

HERE=os.path.dirname(os.path.abspath(__file__))
FITS=os.path.join(HERE,"..","..","..","_external_data","desi_dr1_bgs_groups_v1.0","bgs-groups-dr1-v1.0.fits")
CACHE=os.environ["MSS2_TMP"]; os.makedirs(CACHE,exist_ok=True)
C=299792.458; GMSUN=1.32712440018e20; KPC=3.0856775814913673e19
A0={"canonical":9.3603e-11,"alt":1.1312e-10}
EDGES=np.array([30.,75.,130.,200.,300.]); LINE=2.0
MB=np.arange(10.9,11.3001,0.1); ZB=np.arange(0.02,0.1601,0.02)
np.seterr(divide="ignore",over="ignore",invalid="ignore")   # false flags of the macOS matmul; results are checked finite in ka3
GG=np.round(np.arange(1.3,4.001,0.1),3); LY=np.linspace(-3,3.5,131)      # slope grid, ln-free log10 y grid
NG=np.exp(np.linspace(np.log(0.02),np.log(60),50))

# ---------- sample ----------
def sample():
    from astropy.io import fits
    d=fits.open(FITS)[1].data
    c={k:np.asarray(d[k]) for k in ("RA","DEC","Z","Z_ASSIGNED_FLAG","LOGMSTAR","QUIESCENT","ABS_MAG_R","APP_MAG_R","G_R")}; c["LOGMSTAR"]=LM; c["QUIESCENT"]=S_.Q; c["ABS_MAG_R"]=S_.ABSR; c["G_R"]=S_.GR
    fl,n=np.unique(c["Z_ASSIGNED_FLAG"],return_counts=True); info={"flags":dict(zip(map(str,fl),map(int,n)))}
    ra,de=np.radians(c["RA"]),np.radians(c["DEC"])
    xyz=np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]
    z=c["Z"]; meas=np.isin(c["Z_ASSIGNED_FLAG"],(0,-1)); absr=c["ABS_MAG_R"]; app=c["APP_MAG_R"]; lm=c["LOGMSTAR"]
    zg=np.linspace(0,0.6,6001); Dc=cumulative_trapezoid(C/70/np.sqrt(0.3*(1+zg)**3+0.7),zg,initial=0)*1e3
    DA=lambda q: np.interp(q,zg,Dc)/(1+q)                        # proper kpc
    cand=np.where(meas&(z>0.02)&(z<0.16)&(lm>=10.9)&(lm<11.3)&S_.HOST)[0]
    info["host_candidates"]=[int((c["QUIESCENT"][cand]).sum()),int((~c["QUIESCENT"][cand]).sum())]
    lone=np.ones(len(cand),bool); unm=np.zeros(len(cand),bool); dupl=np.zeros(len(cand),bool); L=[]
    for z0 in np.arange(0.02,0.16,0.005):
        hi=np.where((z[cand]>=z0)&(z[cand]<z0+0.005))[0]
        gi=np.where(meas&(z>z0-0.012)&(z<z0+0.017))[0]; tr=cKDTree(xyz[gi])
        nb=tr.query_ball_point(xyz[cand[hi]],2*np.sin(np.minimum(1000/DA(z[cand[hi]]),1)/2))
        for h,q in zip(hi,nb):
            i=cand[h]; j=gi[np.array(q,int)]; j=j[j!=i]
            if not len(j): continue
            R=2*np.arcsin(np.clip(np.linalg.norm(xyz[j]-xyz[i],axis=1)/2,0,1))*DA(z[i]); dv=C*(z[j]-z[i])/(1+z[i])
            br=S_.near(j,i); a=br&(R<1000)&(abs(dv)<1500)
            if a.any(): lone[h]=False; dupl[h]=(a.sum()==1) and R[a][0]/DA(z[i])<3/206265.
            k=S_.comp(j,i)&(R>=30)&(R<300)&(abs(dv)<3000)
            if k.any(): L.append(np.c_[np.full(k.sum(),h),j[k],R[k],dv[k]])
    L=np.concatenate(L)
    ui=np.where(~meas)[0]; tu=cKDTree(xyz[ui])
    for h,q in enumerate(tu.query_ball_point(xyz[cand],2*np.sin(300/DA(z[cand])/2))):
        if len(q) and (app[ui[np.array(q)]]<app[cand[h]]+1).any(): unm[h]=True
    un1=np.array([len(q)>0 and bool((app[ui[np.array(q,int)]]<app[cand[h]]+1).any()) for h,q in enumerate(tu.query_ball_point(xyz[cand],2*np.sin(np.minimum(1000/DA(z[cand]),1)/2)))])
    ok=lone&~unm
    info.update(killed_measured=int((~lone).sum()),killed_only_by_possible_duplicate=int(dupl.sum()),killed_unmeasured_only=int((lone&unm).sum()))
    new=np.full(len(cand),-1); new[ok]=np.arange(ok.sum()); L=L[ok[L[:,0].astype(int)]]
    h=cand[ok]; g=L[:,1].astype(int)
    np.savez(os.path.join(CACHE,"s.npz"),lm=lm[h],z=z[h],q=c["QUIESCENT"][h],gr=c["G_R"][h],un1=un1[ok],absr=absr[h],
        ph=new[L[:,0].astype(int)],pg=g,R=L[:,2],dv=L[:,3],pq=c["QUIESCENT"][g],pabs=absr[g],plm=lm[g],info=json.dumps(info))
    print(json.dumps(info)); print("lone hosts red, blue:",c["QUIESCENT"][h].sum(),(~c["QUIESCENT"][h]).sum())

def load(W=2000.,keep=None):
    s=dict(np.load(os.path.join(CACHE,"s.npz"))); m=abs(s["dv"])<W
    p={k:s[k][m] for k in ("ph","pg","R","dv","pq","pabs","plm")}
    o=np.argsort(p["R"],kind="stable"); _,f=np.unique(p["pg"][o],return_index=True); o=o[np.sort(f)]   # nearer host; also sorts by R
    p={k:v[o] for k,v in p.items()}; s.update(p); s["W"]=W; s["ring"]=np.digitize(s["R"],EDGES)-1
    return s

# ---------- Jeans ----------
def jeans(gam,v2,ly=LY):
    """los variance at log10 radius ly for tracers r^-gam in circular speed^2 v2(y), isotropic"""
    t=np.linspace(0,30/gam,1201); lr=np.linspace(ly[0],ly[-1]+14,1401)
    sr=trapezoid(np.exp(-gam*t)*v2(10**lr[:,None]*np.exp(t)),t,axis=1)
    q=np.linspace(0,min(12/(gam-1),30),1501); w=np.exp((1-gam)*np.log(np.cosh(q)))
    r=ly[:,None]+np.log10(np.cosh(q)); return trapezoid(w*np.interp(r,lr,sr),q,axis=1)/trapezoid(w,q)
vlaw=lambda y: 1/(2*y)+np.sqrt(1/(4*y*y)+1)      # V^2/(V_h^2 sqrt N), y=r/(r_M sqrt N)
def ftab():
    f=os.path.join(CACHE,"f.npy")
    if not os.path.exists(f): np.save(f,np.array([jeans(g,vlaw) for g in GG]))
    return np.load(f)
def var_law(N,gam,y1,T):
    """los variance / V_h^2 for pairs with y1 = R/r_M"""
    x=(np.log10(y1/np.sqrt(N))-LY[0])/(LY[1]-LY[0]); x=np.clip(x,0,len(LY)-1.001); i=x.astype(int); a=x-i
    g=np.clip((gam-GG[0])/0.1,0,len(GG)-1.001); k=int(g); b=g-k
    t=T[k]*(1-b)+T[k+1]*b; return np.sqrt(N)*(t[i]*(1-a)+t[i+1]*a)

# ---------- weights, fit ----------
def cellof(s): return np.clip(np.digitize(s.get("lm0",s["lm"]),MB)-1,0,3)*7+np.clip(np.digitize(s["z"],ZB)-1,0,6)
def hostw(mult,q,cell,use):
    """mult (draws,hosts); red hosts reweighted to blue cell counts, per draw"""
    out=mult.astype(float)*use; r,b=np.zeros((len(mult),28)),np.zeros((len(mult),28))
    for c in range(28):
        m=cell==c; r[:,c]=out[:,m&q].sum(1); b[:,c]=out[:,m&~q].sum(1)
    k=np.where(r>0,b/np.maximum(r,1e-9),0); out[:,q]*=k[:,cell[q]]; return out
def em(u,F,ring,w,it=500,tol=2e-5,s0=0.7):
    """w (draws,pairs), pairs sorted by ring. One s, four shares."""
    B=len(w); s=np.full(B,s0); f=np.full((B,4),0.5); e=np.searchsorted(ring,np.arange(5)); u2=u*u
    rs=[slice(e[k],e[k+1]) for k in range(4)]; S=np.stack([w[:,r].sum(1) for r in rs],1); act=np.arange(B)
    for _ in range(it):
        ww=w[act] if len(act)<B else w; G=np.exp(-u2[None]/(2*s[act,None]**2))/(np.sqrt(2*np.pi)*s[act,None])
        a=np.zeros(len(act)); bb=a.copy(); fn=np.zeros((len(act),4))
        for k,r in enumerate(rs):
            fk=f[act,k][:,None]; g=fk*G[:,r]; E=ww[:,r]*g/(g+(1-fk)*F[r]); sm=E.sum(1)
            fn[:,k]=sm/np.maximum(S[act,k],1e-30); a+=E@u2[r]; bb+=sm
        sn=np.sqrt(a/np.maximum(bb,1e-30)); d=np.maximum(abs(sn-s[act]),abs(fn-f[act]).max(1)); s[act]=sn; f[act]=fn
        act=act[d>tol]
        if not len(act): break
    return s,f,S
def em_many(u,F,ring,w):
    o=[em(u,F,ring,w[i:i+50]) for i in range(0,len(w),50)]; return [np.concatenate(x) for x in zip(*o)]
def slope(cnt):
    g=np.linspace(1.3,4,541); e=3-g[:,None]; e=np.where(abs(e)<1e-6,1e-6,e)
    p=(EDGES[1:]**e-EDGES[:-1]**e)/e; on=cnt.sum(0)>0; p/=p[:,on].sum(1,keepdims=True); return g[np.argmax(cnt[:,on]@np.log(p[:,on]).T,axis=1)]
def fitcol(s,sel,wh,a0,pairw=False,u=None):
    """sel = pair mask of the colour; wh (draws,hosts)"""
    ph=s["ph"][sel]; M=10**s["lm"][ph]; Vh=(GMSUN*M*a0)**0.25/1e3; u=(s["dv"][sel]/Vh) if u is None else u
    n=np.bincount(s["ph"],minlength=len(s["lm"]))[ph]; o=np.argsort(s["ring"][sel],kind="stable")
    w=wh[:,ph]/(1 if pairw else n); w=w/w.sum(1,keepdims=True)
    sg,f,S=em_many(u[o],(Vh/(2*s["W"]))[o],s["ring"][sel][o],w[:,o])
    return dict(s=sg,f=f,S=S,gam=slope(f*S),w=w,y1=s["R"][sel]*KPC/np.sqrt(GMSUN*M/a0),ring=s["ring"][sel])
def solveN(r,gam,T,K=None):
    """N for each draw at slope gam (draws,)"""
    if K is None: K=np.array([[var_law(N,g,r["y1"],T) for N in NG] for g in GG],np.float32).reshape(-1,len(r["y1"]))
    wm=r["w"]*np.stack([r["f"][i][r["ring"]] for i in range(len(r["w"]))]) if len(r["w"])<=1001 else None
    wm/=wm.sum(1,keepdims=True); A=(wm.astype(np.float32)@K.T).reshape(len(wm),len(GG),len(NG))
    g=np.clip((gam-GG[0])/0.1,0,len(GG)-1.001); k=g.astype(int); b=(g-k)[:,None]; i=np.arange(len(wm))
    a=A[i,k]*(1-b)+A[i,k+1]*b
    return np.array([np.exp(np.interp(np.log(v),np.log(x),np.log(NG))) for v,x in zip(r["s"]**2,a)])
def pc(x): return [float(v) for v in np.percentile(x,[2.5,16,50,84,97.5])]
def analyse(s,a0,T,nb=1000,seed=1,pairw=False,u=None,q=None,full=True,force=None,alllone=False):
    """draw 0 = the sample itself, others host bootstraps"""
    q=s["q"] if q is None else q; H=len(q); rng=np.random.default_rng(seed+S_.SEED); use=np.bincount(s["ph"],minlength=H)>0
    if alllone: use=np.ones(H,bool)
    mult=np.ones((nb+1,H),np.int16)
    for i in range(1,nb+1): mult[i]=np.bincount(rng.integers(0,H,H),minlength=H)
    wh=hostw(mult,q,cellof(s),use); out={}; r={}
    for nm,m in (("red",q[s["ph"]]),("blue",~q[s["ph"]])): r[nm]=fitcol(s,m,wh,a0,pairw,None if u is None else u[m])
    if nb:
        er={k:r[k]["gam"][1:].std() for k in r}; d=abs(r["red"]["gam"][0]-r["blue"]["gam"][0])/np.hypot(er["red"],er["blue"])
    else: er={"red":1,"blue":2.4}; d=0
    com=bool(d<2) if force is None else force; wr,wb=er["red"]**-2.,er["blue"]**-2.; gc=(wr*r["red"]["gam"]+wb*r["blue"]["gam"])/(wr+wb)
    N={};NS={}
    for k in r:
        K=np.array([[var_law(n,g,r[k]["y1"],T) for n in NG] for g in GG],np.float32).reshape(-1,len(r[k]["y1"]))
        N[k]=solveN(r[k],gc if com else r[k]["gam"],T,K); NS[k]=solveN(r[k],r[k]["gam"],T,K) if full else N[k]
        out[k]=dict(hosts=int((use&(q if k=="red" else ~q)).sum()),pairs=int(r[k]["w"].shape[1]),s=float(r[k]["s"][0]),s_pc=pc(r[k]["s"][1:]) if nb else None,
            share=[float(x) for x in r[k]["f"][0]],share_err=[float(x) for x in r[k]["f"][1:].std(0)] if nb else None,
            gamma=float(r[k]["gam"][0]),gamma_err=float(er[k]),N=float(N[k][0]),N_pc=pc(N[k][1:]) if nb else None,N_own_gamma=float(NS[k][0]))
    X=N["red"]/N["blue"]; out.update(gamma_sep_sigma=float(d),common_gamma=com,gamma_common=float(gc[0]),X=float(X[0]),X_s4=float((r["red"]["s"][0]/r["blue"]["s"][0])**4))
    if nb:
        out["X_pc"]=pc(X[1:]); out["X_2275"]=[float(v) for v in np.percentile(X[1:],[2.275,97.725])]; out["X_own_gamma"]=float(NS["red"][0]/NS["blue"][0]); out["X_own_gamma_pc"]=pc(NS["red"][1:]/NS["blue"][1:])
        out["ratio_s_pc"]=pc(r["red"]["s"][1:]/r["blue"]["s"][1:]); out["word"]=word(out["X_pc"])
    out["_r"]=r; out["_wh"]=wh; return out
def word(p):
    if p[0]>LINE: return "GAP CONFIRMED BY SPEEDS"
    if p[4]<LINE: return "NO SUCH GAP, "+("NONE AT ALL" if p[0]<=1<=p[4] else "A SMALLER ONE")
    return "NOT SETTLED"
def clean(o): return {k:v for k,v in o.items() if k[0]!="_"}
def ringfit(s,o,a0,T,nb=300):
    """s in each ring alone, same host weights; law's own rms at the fitted N"""
    out={}
    for k in ("red","blue"):
        m=s["q"][s["ph"]]==(k=="red"); res=[]
        ph=s["ph"][m]; Vh=(GMSUN*10**s["lm"][ph]*a0)**0.25/1e3; u=s["dv"][m]/Vh; F=Vh/(2*s["W"]); r=o["_r"][k]
        for j in range(4):
            c=r["ring"]==j; w=r["w"][:nb+1,c]; sg=np.concatenate([em(u[c],F[c],np.zeros(c.sum(),int),w[i:i+50])[0] for i in range(0,nb+1,50)])
            v=var_law(o[k]["N"],o["gamma_common"] if o["common_gamma"] else o[k]["gamma"],r["y1"][c],T); res.append([float(sg[0]),float(sg[1:].std()),int(c.sum()),float(np.sqrt(np.average(v,weights=w[0])))])
        out[k]=res
    return out

# ---------- mocks ----------
def ka3():
    """same lone hosts, redshift moved by +6000 km/s; the distance kept for the ring edges. Also checks matmul against einsum"""
    from astropy.io import fits
    d=fits.open(FITS)[1].data; s=load(); rng=np.random.default_rng(6000+S_.SEED)
    a=np.random.default_rng(0).random((60,3000)); assert np.allclose(a@a.T,np.einsum("ij,kj->ik",a,a)) and np.isfinite(a@a.T).all()
    z=np.asarray(d["Z"]); me=np.isin(np.asarray(d["Z_ASSIGNED_FLAG"]),(0,-1))&(z<0.22); z=z[me]; mag=S_.ABSR[me]; mi=np.where(me)[0]
    ra,de=np.radians(np.asarray(d["RA"])[me]),np.radians(np.asarray(d["DEC"])[me]); xyz=np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]
    k=LM[me]; key={(x,y,w):i for i,(x,y,w) in enumerate(zip(z,mag,k))}; hi=np.array([key[t] for t in zip(s["z"],s["absr"],s["lm"])])
    zg=np.linspace(0,0.6,6001); Dc=cumulative_trapezoid(C/70/np.sqrt(0.3*(1+zg)**3+0.7),zg,initial=0)*1e3; DA=np.interp(z[hi],zg,Dc)/(1+z[hi])
    tr=cKDTree(xyz); nb=tr.query_ball_point(xyz[hi],300/DA); P=[]
    for h,q in enumerate(nb):
        j=np.array(q); zh=z[hi[h]]; zs=zh+6000/C*(1+zh); dv=C*(z[j]-zs)/(1+zs); R=np.linalg.norm(xyz[j]-xyz[hi[h]],axis=1)*DA[h]
        g=(abs(dv)<2000)&(R>=30)&(R<300)&S_.comp(mi[j],mi[hi[h]]); P+=[(h,v) for v in dv[g]]
    P=np.array(P); ph=P[:,0].astype(int); out={}
    for f,a0 in A0.items():
        Vh=(GMSUN*10**s["lm"][ph]*a0)**0.25/1e3; G=np.exp(-(P[:,1]/Vh/0.75)**2/2)/np.sqrt(2*np.pi)/0.75; F=Vh/4000; n=np.bincount(ph,minlength=len(hi))[ph]; fg=np.linspace(-0.15,0.6,301)
        for c in (True,False):
            m=s["q"][ph]==c; L=np.log(np.maximum(fg[:,None]*(G[m]-F[m])+F[m],1e-9))/n[m]; H=len(hi)
            w=np.stack([np.ones(H)]+[np.bincount(rng.integers(0,H,H),minlength=H) for _ in range(300)])[:,ph[m]]; b=fg[np.argmax(w@L.T,axis=1)]
            out[f+(" red" if c else " blue")]=dict(pairs=int(m.sum()),share=float(b[0]),err=float(b[1:].std()))
    return out
SH=[0.85,0.70,0.50,0.35]
def mocku(s,a0,T,rng,Nr,Nb,sh=None,fixed=None):
    """draw dv/V_h at the real pair places; law variance at the slope the shares imply, or a fixed s"""
    ph=s["ph"]; q=s["q"][ph]; M=10**s["lm"][ph]; Vh=(GMSUN*M*a0)**0.25/1e3; U=s["W"]/Vh; y=s["R"]*KPC/np.sqrt(GMSUN*M/a0)
    n=np.bincount(ph,minlength=len(s["lm"]))[ph]; u=rng.uniform(-1,1,len(ph))*U
    for c,N in ((True,Nr),(False,Nb)):
        m=q==c; f=np.array(SH if sh is None else sh[c]); cnt=np.bincount(s["ring"][m],1/n[m],minlength=4)*f
        g=slope(cnt[None])[0]; sd=np.sqrt(var_law(N,g,y[m],T)) if fixed is None else fixed
        mem=rng.random(m.sum())<f[s["ring"][m]]; u[m]=np.where(mem,rng.normal(size=m.sum())*sd,u[m])
    return u
def mjob(a):
    foot,kind,seed,n,sh=a; a0=A0[foot]; T=ftab(); s=load(); rng=np.random.default_rng(seed+S_.SEED+99); o=[]
    for i in range(n):
        if kind=="KA1": u=mocku(s,a0,T,rng,0,0,sh,fixed=0.75)
        else: u=mocku(s,a0,T,rng,{"T":1.5,"G":4.95}[kind],1.5,sh)
        r=analyse(s,a0,T,nb=100,seed=seed+i,u=u,full=False); o.append([r["red"]["s"],r["red"]["s_pc"],r["blue"]["s"],r["blue"]["s_pc"],r["X"],r["X_pc"],r["word"]])
    return a[:2],o
def mocks(tag,sh=None,kinds=("KA1","T","G"),n=100):
    res={}
    if tag=="mocks":
        d=[abs(np.sqrt(jeans(g,lambda y:np.ones_like(y)))*np.sqrt(g)-1).max() for g in (1.6,2,2.5,3,3.5)]; res["KA2_max_dev"]=float(max(d)); print("KA2 flat speed, largest deviation from V/sqrt(gamma):",max(d))
        ftab(); res["KA3"]=ka3(); print("KA3 hosts moved by +6000 km/s, share of a Gaussian of width 0.75 V_h (may go negative):",json.dumps(res["KA3"]))
    jobs=[(f,k,1000*j+17*len(k)+(f=="alt")*7+(k=="G")*333,(2*n if k=="KA1" else n)//4,None if sh is None else sh[f]) for f in A0 for k in kinds for j in range(1,5)]
    with Pool(S_.NP) as p: R=p.map(mjob,jobs,chunksize=1)
    for f in A0:
        for k in kinds:
            o=sum([x for a,x in R if a==(f,k)],[]); e={}
            if k=="KA1":
                for i,c in ((0,"red"),(2,"blue")):
                    v=np.array([x[i] for x in o]); p=np.array([x[i+1] for x in o]); hw=(p[:,3]-p[:,1])/2
                    e[c]=dict(put_in=0.75,mean=float(v.mean()),scatter=float(v.std()),mean_boot_err=float(hw.mean()),cover68=float((abs(v-0.75)<hw).mean()))
            else:
                w=[x[6] for x in o]; e=dict(X_true=1. if k=="T" else 3.3,X_median=float(np.median([x[4] for x in o])),X_16_84=[float(v) for v in np.percentile([x[4] for x in o],[16,84])],words={v:w.count(v)/len(w) for v in sorted(set(w))},
                    wanted=float(np.mean([v.startswith("NO SUCH" if k=="T" else "GAP") for v in w])))
            res[f+" "+k]=dict(n=len(o),**e); print(f,k,json.dumps(res[f+" "+k]))
    json.dump(res,open(os.path.join(CACHE,tag+".json"),"w"),indent=1)

# ---------- real ----------
VAR=[("main",2000.,False),("pair weighted",2000.,True),("window 1000",1000.,False),("window 3000",3000.,False)]
if os.environ.get("MSS2_SHORT"): VAR=VAR[:1]
def rjob(a):
    f,(nm,W,pw)=a; T=ftab(); s=load(W); o=analyse(s,A0[f],T,pairw=pw); 
    if nm=="main": o["rings"]=ringfit(s,o,A0[f],T)
    return f,nm,clean(o)
def real():
    with Pool(S_.NP) as p: R=p.map(rjob,[(f,v) for v in VAR for f in A0],chunksize=1)
    res={f:{nm:o for g,nm,o in R if g==f} for f in A0}
    json.dump(res,open(os.path.join(CACHE,"real.json"),"w"),indent=1); print(json.dumps(res,indent=1))
ROWS=["pairs 30 to 200 kpc","pairs 75 to 300 kpc","seed 2","seed 3","seed 4","seed 5","common gamma forced","cell weights from all lone hosts","no unmeasured bright target within 1 Mpc","hosts with at most 4 pairs","z below 0.1","z above 0.1","red star masses +0.15 dex (same hosts)","blue star masses -0.2 dex (same hosts)","GAP1 scale: red -0.055, blue -0.10 (same hosts)"]
def bjob(a):
    f,nm=a; T=ftab(); s=load(); k={}; q=s["q"]; H=len(q); keep=np.ones(H,bool)
    if nm[:4]=="seed": k["seed"]=int(nm[5:])
    if nm[:6]=="common": k["force"]=True
    if nm[:4]=="cell": k["alllone"]=True
    if nm[:5]=="no un": keep=~s["un1"]
    if nm[:5]=="hosts": keep=np.bincount(s["ph"],minlength=H)<=4
    if nm=="z below 0.1": keep=s["z"]<0.1
    if nm=="z above 0.1": keep=s["z"]>=0.1
    if "same hosts" in nm:
        s["lm0"]=s["lm"]; s["lm"]=s["lm"]+(np.where(q,0.15,0) if nm[:3]=="red" else np.where(q,0,-0.2) if nm[:4]=="blue" else np.where(q,-0.055,-0.10))
    m=keep[s["ph"]]
    if nm=="pairs 30 to 200 kpc": m=m&(s["R"]<200)
    if nm=="pairs 75 to 300 kpc": m=m&(s["R"]>=75)
    for x in ("ph","R","dv","ring"): s[x]=s[x][m]
    return f,nm,clean(analyse(s,A0[f],T,**k))
def robust():
    with Pool(S_.NP) as p: R=p.map(bjob,[(f,n) for n in ROWS for f in A0],chunksize=1)
    res={f:{n:o for g,n,o in R if g==f} for f in A0}; json.dump(res,open(os.path.join(CACHE,"robust.json"),"w"),indent=1)
    for f in A0:
        for n,o in res[f].items(): print(f"{f:9s} {n:50s} pairs {o['red']['pairs']}/{o['blue']['pairs']} s {o['red']['s']:.3f}/{o['blue']['s']:.3f} gamma {o['red']['gamma']:.2f}/{o['blue']['gamma']:.2f} N {o['red']['N']:.2f}/{o['blue']['N']:.2f} X {o['X']:.2f} [{o['X_pc'][0]:.3f}, {o['X_pc'][4]:.3f}] {o['word']}")
def sjob(a):
    f,seed,n=a; T=ftab(); s=load(); rng=np.random.default_rng(seed+S_.SEED+199); cell=cellof(s); use=np.bincount(s["ph"],minlength=len(cell))>0; X=[]
    for _ in range(n):
        q=s["q"].copy()
        for c in range(28): m=np.where((cell==c)&use)[0]; q[m]=rng.permutation(q[m])
        X.append(analyse(s,A0[f],T,nb=0,q=q,full=False)["X"])
    return f,X
def after():
    res={}; real_=json.load(open(os.path.join(CACHE,"real.json")))
    with Pool(S_.NP) as p: R=p.map(sjob,[(f,50+j,50) for f in A0 for j in range(4)],chunksize=1)
    for f in A0:
        x=np.array(sum([a for g,a in R if g==f],[])); res["shuffle "+f]=dict(n=len(x),X_pc=pc(x),share_at_or_above_real=float((x>=real_[f]["main"]["X"]).mean())); print("shuffled labels",f,res["shuffle "+f])
    # what differs between the colours
    s=load(); q=s["q"]; H=len(q); n=np.bincount(s["ph"],minlength=H); wh=hostw(np.ones((1,H)),q,cellof(s),n>0)[0]; D={}
    for k,m in (("red",q),("blue",~q)):
        a=lambda v,h=m:float(np.average(v[h&(n>0)],weights=wh[h&(n>0)])); pm=m[s["ph"]]; pw=wh[s["ph"]]/n[s["ph"]]
        pa=lambda v:float(np.average(v[pm],weights=pw[pm]))
        D[k]=dict(lone_hosts=int(m.sum()),with_pairs=int((m&(n>0)).sum()),mean_logM=a(s["lm"]),mean_z=a(s["z"]),mean_absr=a(s["absr"]),pairs_per_host=a(n.astype(float)),
          companions_red_share=pa(s["pq"].astype(float)),mean_mag_gap=pa(s["pabs"]-s["absr"][s["ph"]]),mean_mass_ratio=pa(10**(np.clip(s["plm"],6,13)-s["lm"][s["ph"]])),
          far_window_share_1200_2000=pa((abs(s["dv"])>1200).astype(float)),blue_or_red_cells_without_partner=int(sum(((cellof(s)==c)&(n>0)&m).sum() for c in range(28) if not ((cellof(s)==c)&(n>0)&~m).any())),mean_dv=pa(np.where(abs(s["dv"])<600,s["dv"],0)))
        print(k,D[k])
    res["samples"]=D; json.dump(res,open(os.path.join(CACHE,"after.json"),"w"),indent=1)
def mocks2():
    r=json.load(open(os.path.join(CACHE,"real.json"))); mocks("mocks2",{f:{True:r[f]["main"]["red"]["share"],False:r[f]["main"]["blue"]["share"]} for f in A0},("T","G"),100)
def report():
    J={k:json.load(open(os.path.join(CACHE,k+".json"))) for k in ("mocks","real","robust","after","mocks2")}
    for f in A0:
        rows={**J["real"][f]}; w=rows["main"]["word"]; ch=[k for k in list(rows)[1:] if rows[k]["word"]!=w]
        J.setdefault("words",{})[f]=w+(" (FRAGILE: "+", ".join(ch)+")" if ch else "")
        for n,o in rows.items():
            print(f"{f:9s} {n:14s}",*[f"{c}: s {o[c]['s']:.3f} [{o[c]['s_pc'][0]:.3f},{o[c]['s_pc'][4]:.3f}] gamma {o[c]['gamma']:.2f}+-{o[c]['gamma_err']:.2f} N {o[c]['N']:.2f} [{o[c]['N_pc'][0]:.2f},{o[c]['N_pc'][4]:.2f}] |" for c in ("red","blue")],
                  f"X {o['X']:.2f} median {o['X_pc'][2]:.2f} 16-84 [{o['X_pc'][1]:.2f},{o['X_pc'][3]:.2f}] 2.5-97.5 [{o['X_pc'][0]:.3f},{o['X_pc'][4]:.3f}] {o['word']}")
        for c in ("red","blue"): print(f"{f:9s} rings {c:4s}"," ".join(f"{a:.3f}+-{e:.3f} (law {l:.3f}, {n} pairs)" for a,e,n,l in rows["main"]["rings"][c]))
        print(f,"WORD:",J["words"][f])
    print("Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
    json.dump(J,open(os.path.join(CACHE,"rbs1_blind.json"),"w"),indent=1)
if __name__=="__main__":
    t=time.time(); st=sys.argv[1]; print("== stage",st)
    {"sample":sample,"mocks":lambda:mocks("mocks"),"real":real,"after":after,"mocks2":mocks2,"robust":robust,"report":report}[st](); print("seconds",round(time.time()-t))
