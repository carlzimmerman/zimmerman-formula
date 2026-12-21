"""SHO7 real fit: grids of per-galaxy marginal likelihoods, bootstrap over whole galaxies, systematic shifts, families."""
import sys, json, warnings
warnings.filterwarnings("ignore",message=".*encountered in matmul")  # known spurious flags of this BLAS
from sho7_core import *
from multiprocessing import Pool
A=np.linspace(0.05,2.0,40); LA=np.linspace(-10.6,-9.5,45); F=np.array([.01,.03,.045,.06,.075,.09,.11,.15])
SH=dict(F1=A,F2=np.geomspace(0.3,4,40),F3=np.geomspace(0.4,6,40),F4=np.geomspace(1,300,40))
NBOOT=2000
def cut(gal,k):
    out=[]
    for x in gal:
        m=k(x)
        if m.sum(): out.append({q:(v[m] if isinstance(v,np.ndarray) else v) for q,v in x.items()})
    return out
def flow(gal):
    """flow distances (method 1) moved from H0 = 73 to 67.4: R scales by q, every Vbar^2 by q"""
    out=[]
    for x in gal:
        q=73/67.4 if x["fD"]==1 else 1.0
        out.append(dict(x,R=x["R"]*q,g=x["g"]*q,d=x["d"]*q,b=x["b"]*q,D=x["D"]*q,eD=x["eD"]*q))
    return out
def grid(P,fam,mode,logdet=True,FF=F):
    sh=SH[fam]; ff=FF if mode=="f" else np.array([0.0])
    L=np.empty((P.N,len(sh),len(LA),len(ff)),np.float32)
    for k,f in enumerate(ff):
        s=P.sig(mode,f)
        for i,p in enumerate(sh):
            P.t[:]=0
            for j,la in enumerate(LA): L[:,i,j,k]=P.m2lnL(table(fam,p),la,s,logdet=logdet)
    return L,ff
def refine(L,ax,W):
    """for each weight row: grid minimum, then one Newton step from central differences (uneven spacing handled by a
    parabola per axis plus cross terms). Returns points (nW, ndim) and edge flags."""
    shp=L.shape[1:]; Lf=L.reshape(L.shape[0],-1).astype(np.float64); out=[];edge=[]
    for s in range(0,len(W),100):
        S=W[s:s+100]@Lf
        for row in S:
            row=row.reshape(shp); ix=np.unravel_index(row.argmin(),shp); x=np.array([a[i] for a,i in zip(ax,ix)],float)
            free=[d for d in range(len(shp)) if 0<ix[d]<shp[d]-1]; edge.append([ix[d] in (0,shp[d]-1) and shp[d]>1 for d in range(len(shp))])
            if free:
                n=len(free); pts=[];val=[]
                import itertools
                for o in itertools.product((-1,0,1),repeat=n):
                    j=list(ix)
                    for d,q in zip(free,o): j[d]+=q
                    pts.append([ax[d][j[d]]-x[d] for d in free]); val.append(row[tuple(j)])
                pts=np.array(pts); sc=np.abs(pts).max(0); u=pts/sc; val=np.array(val)-row[ix]
                cols=[np.ones(len(u))]+[u[:,i] for i in range(n)]+[u[:,i]*u[:,j] for i in range(n) for j in range(i,n)]
                c=np.linalg.lstsq(np.array(cols).T,val,rcond=None)[0]; b=c[1:n+1]; H=np.zeros((n,n)); k=n+1
                for i in range(n):
                    for j in range(i,n): H[i,j]+=c[k]; H[j,i]+=c[k]; k+=1
                try: st=np.linalg.solve(H,-b)
                except np.linalg.LinAlgError: st=np.zeros(n)
                if np.linalg.eigvalsh(H).min()>0:
                    x[free]+=np.clip(st,-1,1)*sc
            out.append(x)
    return np.array(out),np.array(edge)
hw=lambda x:0.5*(np.percentile(x,84.135)-np.percentile(x,15.865))
def job(j):
    name,fam,mode,Yc,var,logdet=j; gal,_=load()
    if var=="flow": gal=flow(gal)
    if var=="rin": gal=cut(gal,lambda x:x["R"]>=1.0)
    P=Pack(gal,Yc); L,ff=grid(P,fam,mode,logdet); ax=[SH[fam],LA,ff]
    N=P.N; W0=np.ones((1,N)); r=dict(fam=fam,mode=mode,Yc=Yc,var=var,n_gal=N)
    x,e=refine(L,ax,W0); r["best"]=x[0].tolist(); r["edge"]=e[0].tolist(); r["m2lnL"]=float(L.astype(float).sum(0).min())
    rng=np.random.default_rng(11); W=np.array([np.bincount(rng.integers(0,N,N),minlength=N) for _ in range(NBOOT)],float)
    if name in("base","ml06","abs5","none","F2","F3","F4","profile"):
        b,e=refine(L,ax,W); np.save(os.path.join(TMP,name+"_boot.npy"),b); r["edge_frac"]=e.mean(0).tolist()
        r["boot_sd"]=[hw(b[:,k]) for k in range(3)]; r["corr"]=float(np.corrcoef(b[:,0],b[:,1])[0,1])
        r["pct"]=[np.percentile(b[:,k],[0.135,2.5,16,50,84,97.5,99.865]).tolist() for k in range(2)]
    if name=="base":
        S=L.astype(float).sum(0); p=np.exp(-0.5*(S-S.min())); p/=p.sum(); g=np.meshgrid(*ax,indexing="ij")
        m=[(p*q).sum() for q in g]; c=np.array([[(p*(g[i]-m[i])*(g[k]-m[k])).sum() for k in (0,1)] for i in (0,1)])
        r["curvature_mean"]=m[:2]; r["curvature_sd"]=np.sqrt(np.diag(c)).tolist(); r["curvature_corr"]=float(c[0,1]/np.sqrt(c[0,0]*c[1,1]))
        bl=np.array([x["b"].max()>0 for x in gal]); q1=np.array([x["Q"]==1 for x in gal])
        r["subsets"]={}
        for n,w in (("no_bulge",~bl),("bulge_only",bl),("quality1",q1)):
            y,_=refine(L,ax,w[None].astype(float)); r["subsets"][n]=dict(n=int(w.sum()),best=y[0].tolist())
        y,_=refine(L,ax,1-np.eye(N)); TT=T_R1(y[:,0],y[:,1],"canonical"); d=TT-T_R1(*r["best"][:2],"canonical")
        k=np.argsort(-np.abs(d))[:5]; r["leave_one_out"]=[(P.gal[i]["name"],float(d[i])) for i in k]
        o,fv=best(Pack(gal,Yc)); r["direct_optimiser"]=o.tolist()
        PB=Pack(gal,Yc); y=np.array([best(PB,x0=o,w=w)[0] for w in W[:200]]); b2=b[:200]
        r["direct_vs_grid_boot_maxdiff_sd"]=[float(np.std(y[:,k]-b2[:,k])) for k in (0,1)]
    return name,r
def ycen(k):
    """a, log a0 and the mass-to-light centre free together, floor f at the value given"""
    f,Ys=k; gal,_=load(); out=[]
    for Y in Ys: out.append(grid(Pack(gal,Y),"F1","f",FF=np.array([f]))[0][...,0])
    return np.stack(out,-1)
TMP=os.environ.get("SHO7_TMP",HERE)
if __name__=="__main__":
    J=[("base","F1","f",.5,"",True),("ml06","F1","f",.6,"",True),("abs5","F1","abs5",.5,"",True),("none","F1","none",.5,"",True),
       ("profile","F1","f",.5,"",False),("flow","F1","f",.5,"flow",True),("rin","F1","f",.5,"rin",True)]
    for f in("F2","F3","F4"): J+=[(f,f,"f",.5,"",True),(f+"_ml06",f,"f",.6,"",True),(f+"_abs5",f,"abs5",.5,"",True),(f+"_none",f,"none",.5,"",True)]
    with Pool(4) as pool:
        R=dict(pool.map(job,J,chunksize=1)); f0=R["base"]["best"][2]
        Y=np.round(np.arange(.3,.901,.05),3); L=np.concatenate(pool.map(ycen,[(f0,Y[i::4]) for i in range(4)]),-1)
    o=np.concatenate([Y[i::4] for i in range(4)]); L=L[...,np.argsort(o)]; ax=[A,LA,Y]
    N=L.shape[0]; x,e=refine(L,ax,np.ones((1,N))); rng=np.random.default_rng(12)
    b,eb=refine(L,ax,np.array([np.bincount(rng.integers(0,N,N),minlength=N) for _ in range(NBOOT)],float))
    np.save(os.path.join(TMP,"ycen_boot.npy"),b)
    prof=L.astype(float).sum(0); pr=[]
    for k,y in enumerate(Y):
        z,_=refine(L[...,k:k+1],[A,LA,Y[k:k+1]],np.ones((1,N))); pr.append([float(y),float(z[0,0]),float(z[0,1]),float(prof[...,k].min()-prof.min())])
    R["ycen"]=dict(best=x[0].tolist(),edge=e[0].tolist(),edge_frac=eb.mean(0).tolist(),sd=[hw(b[:,k]) for k in range(3)],corr=np.corrcoef(b.T).tolist(),by_centre=pr)
    json.dump(R,open(os.path.join(HERE,"fit_raw.json"),"w"),indent=1)
    n=("base","ml06","abs5","none","F2","F3","F4","profile","ycen")
    np.savez_compressed(os.path.join(HERE,"bootstrap_draws.npz"),**{k:np.load(os.path.join(TMP,k+"_boot.npy")) for k in n})
