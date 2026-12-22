"""R1: fits. python3 r1_fit.py SETS [noise=second] [T=own] [ring=1] [plus=1] [q=0.7] [lin=1] > r1_SETS_....out . Own likelihood (ln V, mass-to-light marginalised, a0 free or at a footing)."""
from r1_field import *
from scipy.special import logsumexp
from scipy.interpolate import CubicSpline
A0=np.sort(np.append(np.logspace(np.log10(.4),np.log10(2.025),41),[.93603,1.1312])); FT=[int(np.argmin(abs(A0-x))) for x in (.93603,1.1312)]
AG=np.arange(-6,6.001,.04); I0,I1=int(np.argmin(abs(AG))),int(np.argmin(abs(AG-1))); MD,MB=K.MD,K.MB; H0=67.4/977.792       # 1/Gyr
Z=np.load(os.path.join(H,"r1_mass.npz")); LN=np.log(10.)
def tab(T): return CubicSpline(K.A0T,CubicSpline(K.MLT,T,axis=0)(np.log10(.5)+MD),axis=1)(np.log10(A0))[:,None]     # MD,1,A0,n
def curves(g,o):
    """ln V of each law on (MD,MB,A0,n)"""
    n=g["nm"]; R=g["R"]; hasb=np.any(g["vb"]!=0); mb=(MB if hasb else np.zeros(1))[None,:,None]; ud=.5*10**MD[:,None,None]; ub=.7*10**mb
    gr=10**(-.03*np.clip(R/g["Rd"]-1,-1,2)) if o.get("plus") else 1.
    gN=np.maximum((ud*g["vd"]*gr+ub*g["vb"]+g["vg"]+Z[n+"|d"])/R,1e-4*U)[:,:,None]; m=Z[n+"|m"]; k=2 if o.get("ring") else 0
    gs=np.maximum(G4*(ud*m[k]*gr+ub*Z[n+"|b"]+m[k+1])/R**2,1e-4*U)[:,:,None]; a=A0[:,None]*U
    F=np.load(os.path.join(H,"fields",n+".npz")); T=F["T"] if o.get("T")=="own" else g["T"]; T=np.where(np.isfinite(T),T,0); hT=.5*LN*tab(T)
    rnd=nu(gN/a)*gN; act=rnd*np.exp(2*hT); gc=nu(gs/a)*gs-gs; t=2*np.pi*R/np.sqrt(rnd*R)*.977792; w=1/(1+(t*H0/.02)**2); fl=np.exp(tab(F["E"]))*nu(gs/a)*gs-gs; c=.5*g["Rd"]
    L=dict(round=rnd,action=act,settle=gN+w*(act-gN)+(1-w)*gc,hollow=gN+gc*R**2/(R**2+c*c),ball=gN+fl,ball_RMs=gN+gc)
    s2=Z[n+"|s2"]; return {q:.5*np.log(np.maximum(v*R+s2,.1*v*R)) for q,v in L.items()},hT
def like(g,sel,laws,o):
    M=K.masks(g)[sel]; L,h=curves(g,o); y=np.log(g["V"]); C=K.cov(g,o.get("noise","step"))
    if o.get("lin"): j=int(np.argmin(abs(A0-.93603))); ref=(L["round"]+.5*h)[len(MD)//2,L["round"].shape[1]//2,j]; f=g["e"]/g["V"]; C=C-np.diag(f**2)+np.diag((g["e"]/np.exp(ref))**2)
    if o.get("plus"):
        kk,B,c,ok=o["beam"][g["nm"]]; M=M&ok; y=y-(.5*np.log(73/67.4) if g["fD"]=="1" else 0)      # Hubble-flow distances moved to H0 = 67.4
    if not M.any(): return None
    Li=np.linalg.inv(np.linalg.cholesky(C[np.ix_(M,M)])); pr=(MD[:,None]/.1)**2+((MB/.1)**2 if np.any(g["vb"]!=0) else np.zeros(1)); out={}
    for q in laws:
        lv=L[q]; hh=np.broadcast_to(h,lv.shape)
        if o.get("q"): Q1=np.eye(len(g["R"]))-(1-float(o["q"]))*(np.eye(len(g["R"]))-K.smooth_op(g["R"]/g["Rd"],.5)); lv=lv@Q1.T; hh=hh@Q1.T      # ripples of the predicted curve times q
        if o.get("plus"):
            f=lambda x:np.log(np.maximum(np.exp(x[...,kk])@B.T+c,1.)); lv2=lv.copy(); h2=hh.copy(); lv2[...,kk]=f(lv); h2[...,kk]=f(lv+hh)-lv2[...,kk]; lv,hh=lv2,h2
        rr,xx=y-lv,hh
        if o.get("lin"): Mv=np.exp(lv-ref); rr,xx=g["V"]*np.exp(y-np.log(g["V"]))/np.exp(ref)-Mv,Mv*hh      # residual in speed, not in ln V, over a fixed reference curve
        r=rr[...,M]@Li.T; x=xx[...,M]@Li.T; a,b,c_=(r*r).sum(-1),(r*x).sum(-1),(x*x).sum(-1)
        out[q]=-2*logsumexp(-.5*(a[...,None]-2*AG*b[...,None]+AG**2*c_[...,None]+pr[:,:,None,None]),axis=(0,1))          # A0,AG
    return out,int(M.sum())
def peak(p):
    k=p.argmin(); return AG[k]+(.02*(p[k-1]-p[k+1])/(p[k-1]-2*p[k]+p[k+1]) if 0<k<len(AG)-1 else 0)
def size(S,ia=None,nb=1000):
    """pooled size with resampled error, and the mean size when every galaxy has its own (spread fitted), with resampled error"""
    X=S if ia is None else S[:,[ia]]; n=len(X); W=np.vstack([np.ones(n),np.random.default_rng(1).multinomial(n,np.ones(n)/n,size=nb)]); b=[]
    for w in W: q=np.tensordot(w,X,1); b.append(peak(q.min(0)))
    lo,hi=np.percentile(b[1:],[16,84]); ka=np.tensordot(W[0],X,1).min(1).argmin(); P=X[:,ka]; P=np.exp(-.5*(P-P.min(1,keepdims=True))); g2=np.arange(-3,3.01,.04); LL=[]
    for t in (.02,.2,.4,.6,.8,1,1.3,1.6,2,2.5,3): N=np.exp(-.5*((AG[:,None]-g2)/max(t,.03))**2)/max(t,.03); LL.append(np.log(P@N+1e-300))
    LL=np.array(LL); e=[g2[np.tensordot(LL,w,(1,0)).max(0).argmax()] for w in W[:401]]; l2,h2=np.percentile(e[1:],[16,84]); return b[0],(hi-lo)/2,e[0],(h2-l2)/2
def gain(A,B,ia=None):
    """gain of B over A, per galaxy at each law's best a0 (or at a footing)"""
    pa,pb=A[:,:,I0],B[:,:,I0]; i,j=(pa.sum(0).argmin(),pb.sum(0).argmin()) if ia is None else (ia,ia); d=pa[:,i]-pb[:,j]; s=np.argsort(-d); n=len(d)
    k=np.delete(np.arange(n),s[:3]); w3=(pa[k].sum(0).min()-pb[k].sum(0).min()) if ia is None else d[k].sum()
    return d.sum(),d.sum()/(np.sqrt(n)*d.std(ddof=1)),w3,(d>0).mean(),s[:3]
SEL=dict(clean="clean",inside65="in_lo",above65="in_hi",beyond="out",all="all")
if __name__=="__main__":
    o=dict(x.split("=") for x in sys.argv[2:]); Gs=load(tuple(sys.argv[1])); 
    if o.get("plus"):
        PP={g["nm"]:np.full(len(g["R"]),"X") for g in Gs}; DD={g["nm"]:g for g in Gs}; o["beam"]={}
        for l in open(os.path.join(K.L,"..","SHO38_real_beams","BEAM_TABLE.tsv")):      # point classes, as read in d2_ablate.py
            w=l.rstrip("\n").split("\t")
            if w[0] not in DD: continue
            g=DD[w[0]]; r=g["R"]*206.265/g["D"]; k=(r>float(w[1]))&(r<=float(w[2]))
            if w[3]!="all": m=float(w[3].split("x")[1]); near=abs(r-m*np.round(r/m))<.13; k&=~near if w[3][0]=="n" else near
            PP[w[0]][k]=w[8]
        for g in Gs:
            k=(g["R"]>0)&(g["V"]>0)&g["fin"]&(abs(g["T"][2,2])<=.3)&(g["vg"]+.5*g["vd"]+.7*g["vb"]>0); q=np.load(os.path.join(K.L,"cache","beam_"+g["nm"]+".npz")); assert len(q["B"])==k.sum(),g["nm"]
            o["beam"][g["nm"]]=(k,q["B"],q["c"],k&np.isin(PP[g["nm"]],list("SCU")))
    laws=["round","action","settle","hollow","ball","ball_RMs"]; print("sets",sys.argv[1],"options",sys.argv[2:],"galaxies",len(Gs))
    for lab,sel in SEL.items():
        X=[(g["nm"],like(g,sel,laws,o)) for g in Gs if K.masks(g)[sel].any()]; X=[x for x in X if x[1]]; N=[x[0] for x in X]; S={q:np.array([x[1][0][q] for x in X]) for q in laws}
        print(f"\n== {lab}: {len(N)} galaxies, {sum(x[1][1] for x in X)} points")
        for t,ia in (("a0 free",None),("canonical",FT[0]),("alternative",FT[1])):
            r=size(S["round"],ia); print(f"  size on round relation, {t:11s} A={r[0]:+.2f}+-{r[1]:.2f}  own sizes {r[2]:+.2f}+-{r[3]:.2f}")
        for q in laws[2:]:
            for t,ia in (("a0 free",None),("canonical",FT[0]),("alternative",FT[1])):
                u,v=gain(S["round"],S[q],ia),gain(S["action"],S[q],ia); z=size(S[q],ia)
                print(f"  {q:8s} {t:11s} over round {u[0]:+6.1f} ={u[1]:+.1f} err, w/o 3 best {u[2]:+6.1f}, share {u[3]:.2f} | over action {v[0]:+6.1f} ={v[1]:+.1f} err, w/o 3 {v[2]:+6.1f} | leftover {z[0]:+.2f}+-{z[1]:.2f} own {z[2]:+.2f}+-{z[3]:.2f}"+(f" | a0 {A0[S[q][:,:,I0].sum(0).argmin()]:.2f} best "+" ".join(N[i] for i in u[4]) if ia is None else ""),flush=True)
