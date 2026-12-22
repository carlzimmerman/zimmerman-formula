"""D2: independent repeat of the disc-strength fit. Own code. Set A only. Information only."""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="2"
import warnings; import numpy as np; warnings.filterwarnings('ignore',category=RuntimeWarning)
from scipy.special import logsumexp
H=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(H)
DATA=os.path.abspath(os.path.join(L,"..","..","..","real_research","data"))
TAB=os.path.join(L,"..","SHO23_disc_field_kappa","tables")
U=3085.7; LN10=np.log(10.)          # 1e-10 m/s^2 in km^2/s^2/kpc
MLT=np.log10([.2,.32,.5,.8,1.28]); A0T=np.log10([.4,.6,.9,1.35,2.025])
A0=np.logspace(np.log10(.4),np.log10(2.025),41); AG=np.arange(-6,6.001,.02)
MD=np.linspace(-.3,.3,19); MB=np.linspace(-.3,.3,9)   # dex about 0.5 and 0.7
def load():
    setA={l.split("\t")[0] for l in open(os.path.join(L,"SPLIT.tsv")) if l.rstrip("\n").split("\t")[1]=="A"}
    out=[]; n=0
    for l in open(os.path.join(DATA,"SPARC_Lelli2016c.mrt")):
        f=l.split()
        if len(f)<18 or f[0] not in setA: continue
        nm=f[0]; D,eD,_,i,ei,LL,_,_,_,Rd,SBd,MHI=map(float,f[2:14]); Q=int(f[17])
        if Q>2 or i<=30: continue
        d=np.loadtxt(os.path.join(DATA,"sparc_data",nm+"_rotmod.dat"),ndmin=2)
        T=np.load(os.path.join(TAB,nm+".npz"))["T"]
        assert T.shape[2]==len(d)
        fin=np.isfinite(T).all((0,1)); T=np.where(np.isfinite(T),T,0)   # net pull outward: no prediction, point dropped
        out.append(dict(nm=nm,D=D,eD=eD,i=i,ei=ei,Rd=Rd,SBd=SBd,MHI=MHI,Q=Q,R=d[:,0],V=d[:,1],e=d[:,2],
            vg=d[:,3]*abs(d[:,3]),vd=d[:,4]*abs(d[:,4]),vb=d[:,5]*abs(d[:,5]),sb=d[:,6],sbb=d[:,7],T=T,fin=fin))
    return out
def nu(y): return .5+np.sqrt(.25+1/y)
def interp(T):
    """T on (MD,A0) grids: Catmull-free cubic via natural spline in both table axes"""
    from scipy.interpolate import CubicSpline
    x=np.log10(.5)+MD
    a=CubicSpline(MLT,T,axis=0)(x)
    return CubicSpline(A0T,a,axis=1)(np.log10(A0))
def cov(g,noise):
    n=len(g["R"]); j=np.arange(n); f=g["e"]/g["V"]
    off=.25*(g["eD"]/g["D"])**2+(np.radians(g["ei"])/np.tan(np.radians(g["i"])))**2
    if noise=="step": C=.15**2*.98**abs(j[:,None]-j)
    else:           # second choice: correlated over 2 disc lengths + 3 per cent free scatter
        x=g["R"]/g["Rd"]; C=.10**2*np.exp(-abs(x[:,None]-x)/2)+np.diag(np.full(n,.03**2))
    return C+np.diag(f**2)+off
def like(g,mask,noise="step",dvg=0,s2=0,T=None,mul=None,grad=0,extra=None,f=1.,wid=.5,beam=None,xax=None):
    """-2lnL marginalised over mass-to-light, on (A0,AG). dvg: change of gas V^2; s2: added to V^2"""
    if mask.sum()<1: return None
    vg=g["vg"]+dvg; R=g["R"]; T=g["T"] if T is None else T
    h=(.5*LN10*interp(T))[:,None]                             # MD,1,A0,n
    hasb=np.any(g["vb"]!=0); mb=MB if hasb else np.zeros(1)
    gr=10**(-grad*np.clip(R/g["Rd"]-1,-1,2)) if grad else 1   # pivot one length, flat beyond three
    v2=.5*10**MD[:,None,None]*g["vd"]*gr+.7*10**mb[None,:,None]*g["vb"]+vg
    gn=np.maximum(v2/R,1e-3*U*1e-1)[:,:,None]                 # MD,MB,1,n
    gt=gn*nu(gn/(A0[:,None]*U)); lv=.5*np.log(gt*R)
    if np.any(s2):                                            # random motion acts on the full V^2 (A-dependence via A=0 curve)
        lv=lv+.5*np.log(np.maximum(1+s2/(gt*R),.1))
    r=np.log(g["V"])-lv; h=np.broadcast_to(h,r.shape)
    if extra is not None: r=r-extra
    if f!=1:                                                  # ripples of the predicted curve damped by f
        Sm=smooth_op(np.log(R) if xax is None else R/g["Rd"],wid); M=f*np.eye(len(R))+(1-f)*Sm; y=np.log(g["V"]); r=y-(y-r)@M.T; h=h@M.T
    if beam is not None:                                      # read = B v + c on the used radii; the disc term by its change from A=0 to 1
        k,B,c=beam; y=np.log(g["V"]); lo=y-r; v0,v1=np.exp(lo[...,k]),np.exp((lo+h)[...,k]); w0,w1=(np.log(np.maximum(v@B.T+c,1.)) for v in (v0,v1))
        r=r.copy(); h=h.copy(); r[...,k]=y[k]-w0; h[...,k]=w1-w0
    C=cov(g,noise)[np.ix_(mask,mask)]; Li=np.linalg.inv(np.linalg.cholesky(C)); ld=np.linalg.slogdet(C)[1]
    r=r[...,mask]@Li.T; h=h[...,mask]@Li.T
    a,b,c=(r*r).sum(-1),(r*h).sum(-1),(h*h).sum(-1)
    pr=(MD[:,None]/.1)**2+(mb/.1)**2*(1 if hasb else 0)
    X=a[...,None]-2*AG*b[...,None]+AG**2*c[...,None]+pr[:,:,None,None]
    return -2*logsumexp(-.5*X,axis=(0,1))+ld
def smooth_op(x,w):
    M=np.zeros((len(x),len(x)))
    for i in range(len(x)):
        k=np.exp(-.5*((x-x[i])/w)**2); d=x-x[i]; s0,s1,s2=k.sum(),(k*d).sum(),(k*d*d).sum()
        M[i]=k*(s2-s1*d)/(s0*s2-s1*s1) if s0*s2-s1*s1>1e-9 else np.eye(len(x))[i]
    return M
def masks(g):
    x=g["R"]/g["Rd"]; o=(x>=2); lo=g["i"]<=65; ok=(g["V"]>0)&g["fin"]
    return dict(all=ok,out=o&ok,clean=(o|lo)&ok,in_lo=~o&lo&ok,in_hi=~o&(not lo)&ok)
def fit(S):
    p=S.min(0); k=p.argmin(); i=(k if 0<k<len(AG)-1 else None)
    A=AG[k]
    if i: A+=.02*.5*(p[k-1]-p[k+1])/(p[k-1]-2*p[k]+p[k+1])
    lo=np.interp(1,AG,p)-np.interp(0,AG,p)
    ds=AG[p<p.min()+1]; return A,A0[S[:,k].argmin()],lo,(ds[-1]-ds[0])/2
def summarise(Ls,names,nb=1000,seed=1,verbose=True):
    M=np.array(Ls); assert np.isfinite(M).all(); S=M.sum(0); A,a0,lr,cu=fit(S); rng=np.random.default_rng(seed); n=len(M)
    W=rng.multinomial(n,np.ones(n)/n,size=nb).astype(float)
    bs=np.array([fit(np.tensordot(w,M,1))[0] for w in W])
    inf=sorted([(A-fit(S-M[i])[0],names[i]) for i in range(n)],key=lambda t:-abs(t[0]))[:3]
    drop=[names.index(t[1]) for t in inf]; A3,_,lr3,_=fit(S-M[drop].sum(0))
    p16,p84=np.percentile(bs,[16,84])
    return dict(A=A,sd=(p84-p16)/2,cur=cu,a0=a0,lr=lr,n=n,inf=inf,A3=A3,lr3=lr3,p1=np.mean(bs>=1),p0=np.mean(bs<=0))
def run(G,sel,**kw):
    Ls=[];N=[]; npt=0
    for g in G:
        m=masks(g)[sel]
        if not m.any(): continue
        k={a:(b[g["nm"]] if isinstance(b,dict) else b) for a,b in kw.items()}
        Ls.append(like(g,m,**k)); N.append(g["nm"]); npt+=m.sum()
    s=summarise(Ls,N); s["pts"]=npt; return s
def show(tag,sel,s):
    print(f"{tag:14s}{sel:6s} n={s['n']:2d}/{s['pts']:4d} A={s['A']:+.2f} +-{s['sd']:.2f} (curv {s['cur']:.2f}) a0={s['a0']:.2f} "
      f"dL(1-0)={s['lr']:+.1f}  P(A>=1)={s['p1']:.3f} P(A<=0)={s['p0']:.3f} | "+" ".join(f"{b}{a:+.2f}" for a,b in s['inf'])+f" | w/o3 A={s['A3']:+.2f} dL={s['lr3']:+.1f}",flush=True)
SEL=("all","out","clean","in_lo","in_hi")
