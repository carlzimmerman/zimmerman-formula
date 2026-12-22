"""WFI3 second program: common parts. Written from the rule files alone, without sight of the first program."""
import os
for k in ("OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np, warnings; warnings.filterwarnings("ignore")
from scipy.spatial import cKDTree
from scipy.special import erf, ndtri
from scipy.stats import chi2 as _chi2, rankdata

SAMPLES=(("near",.02,.09,9.5),("far",.09,.15,10.0),("deep",.15,.20,10.3))
BLUE=((10.6,10.9),(10.9,11.2),(11.2,11.7))
RED=np.append(np.arange(10.3,11.51,.15),11.7)           # 10.3 ... 11.5, 11.7 : 9 red classes
VB=np.append(np.arange(0,1001,20.),np.arange(1100,1501,100.))   # 20 km/s, then 100
NV=len(VB)-1
AREA=lambda a,b:(b*b-a*a)

# ---------- speed fit: Gaussian on a flat floor, both free, binned likelihood ----------
_ls=np.arange(np.log(40),np.log(1500),.03); _ff=np.arange(0,.985,.02)
def _logp():
    g=np.array([(erf(VB[1:]/np.sqrt(2)/s)-erf(VB[:-1]/np.sqrt(2)/s))/erf(1500/np.sqrt(2)/s) for s in np.exp(_ls)])
    u=np.diff(VB)/1500
    p=(1-_ff)[None,:,None]*g[:,None,:]+_ff[None,:,None]*u
    return np.log(np.maximum(p,1e-300)).reshape(-1,NV).T
_LP=_logp()
def fit(H):
    """H (n, NV) -> ln sigma, floor share."""
    H=np.atleast_2d(H); out=np.full((len(H),2),np.nan); a,b=len(_ls),len(_ff)
    for i0 in range(0,len(H),400):
        h=H[i0:i0+400]; L=(h@_LP).reshape(len(h),a,b)
        k=L.reshape(len(h),-1).argmax(1); i,j=np.unravel_index(k,(a,b)); n=np.arange(len(h))
        ok=h.sum(1)>0; i=np.clip(i,1,a-2)
        s=_ls[i].copy(); f=_ff[j].copy()
        jj=np.clip(j,1,b-2); q=lambda di,dj:L[n,i+di,jj+dj]
        gx=(q(1,0)-q(-1,0))/2; gy=(q(0,1)-q(0,-1))/2
        xx=q(1,0)+q(-1,0)-2*q(0,0); yy=q(0,1)+q(0,-1)-2*q(0,0); xy=(q(1,1)+q(-1,-1)-q(1,-1)-q(-1,1))/4
        det=xx*yy-xy*xy; 
        with np.errstate(all='ignore'):
            dx=-(yy*gx-xy*gy)/det; dy=-(xx*gy-xy*gx)/det
            inn=(j>0)&(j<b-1)&(det>0)&(abs(dx)<1.5)&(abs(dy)<1.5)
            p=lambda di:L[n,i+di,j]; d1=-(p(1)-p(-1))/2/(p(1)+p(-1)-2*p(0))
        d1=np.where(np.isfinite(d1)&(abs(d1)<1.5),d1,0)
        s+=.03*np.where(inn,dx,d1); f+=.02*np.where(inn,dy,0)
        s[~ok]=np.nan; out[i0:i0+400,0]=s; out[i0:i0+400,1]=f
    return out

# ---------- table of hosts and pairs ----------
class Tab: pass
def make_tab(hm,blue,pi,R,dv,w,gid=None,rin=150.,rsp=300.):
    """hm host masses, blue flags; pairs: host index, distance kpc, speed difference, weight."""
    t=Tab(); t.n=len(hm); t.hm=hm; t.gid=gid; t.rin=rin
    dv=abs(dv); ok=dv<1500; pi,R,dv,w=pi[ok],R[ok],dv[ok],w[ok]
    f=lambda a,b:np.bincount(pi[(R>=a)&(R<b)],weights=w[(R>=a)&(R<b)],minlength=t.n)
    t.nin=f(30,rin); t.n500=f(30,500); t.ring=f(700,1000)
    k=(R>=30)&(R<rsp); t.sp=pi[k]; t.sb=np.digitize(dv[k],VB)-1; t.sw=w[k]
    set_blue(t,blue); return t
def set_blue(t,blue):
    t.blue=blue; A=np.full(t.n,-1); B=np.full(t.n,-1)
    for i,(a,b) in enumerate(BLUE):
        k=(t.hm>a)&(t.hm<=b); A[k&blue]=i; B[k&~blue]=i
    r=np.digitize(t.hm,RED,right=True)-1; k=~blue&(r>=0)&(r<len(RED)-1); A[k]=3+r[k]
    t.A,t.B=A,B; return t
NC=3+len(RED)-1
def numbers(t,mults=None,full=False):
    """18-number part of one sample for each vector of host multiplicities: y(3), p(3), lnratio(3)."""
    if mults is None: mults=[np.ones(t.n)]
    H=[];co=[];pin=[];pp=[];npair=[]
    sA=t.A[t.sp]; kA=sA>=0; lab=(sA*NV+t.sb)[kA]; spk=t.sp[kA]; swk=t.sw[kA]
    a5,a1,ar=AREA(30,500),AREA(30,t.rin),AREA(700,1000)
    def comp(L,n,m):
        ok=L>=0; g=lambda x:np.bincount(L[ok],weights=x[ok],minlength=n)
        N=g(m)
        with np.errstate(all='ignore'):
            fl=g(m*t.ring)/N/ar; return g(m*t.n500)/N-fl*a5, g(m*t.nin)/N-fl*a1, N, fl*a5
    det=[]
    for m in mults:
        H.append(np.bincount(lab,weights=(swk*m[spk]),minlength=NC*NV)[:NC*NV].reshape(NC,NV))
        cA=comp(t.A,NC,m); cB=comp(t.B,3,m); co.append(cA[0]); 
        with np.errstate(all='ignore'):
            pp.append(np.log(cA[1][:3]/cA[0][:3])-np.log(cB[1]/cB[0])); pin.append(np.log(cA[0][:3]/cB[0]))
        det.append((cA,cB))
    H=np.array(H); S=fit(H.reshape(-1,NV)).reshape(len(H),NC,2); out=np.full((len(H),9),np.nan)
    for q in range(len(H)):
        c=co[q]; s=S[q,:,0]; W=H[q].sum(1); k=np.arange(NC)>=3; k&=(c>.02)&np.isfinite(s)&(W>5)
        if k.sum()>=4:
            P=np.polyfit(np.log(c[k]),s[k],2,w=np.sqrt(W[k]))
            with np.errstate(all='ignore'): out[q,:3]=s[:3]-np.polyval(P,np.log(c[:3]))
        out[q,3:6]=pp[q]; out[q,6:]=pin[q]
    if full: return out,S,co,H,det
    return out
def three(tabs,multf=None,nd=1):
    """stack samples: returns arrays y(9), p(9), r(9) -> (nd,27) ordered y,p,r."""
    o=[numbers(t,None if multf is None else multf(t)) for t in tabs]
    return np.concatenate([np.concatenate([a[:,3*j:3*j+3] for a in o],1) for j in range(3)],1)

# ---------- simulated catalogues ----------
def massmap(simm,V,skyn):
    """number matching: skyn = (grid of DESI mass, number per Mpc3 above). returns DESI-scale mass."""
    o=np.argsort(-simm); n=(np.arange(len(simm))+1)/V; g,c=skyn
    out=np.empty(len(simm)); k=c>0
    out[o]=np.interp(np.log(n),np.log(c[k])[::-1],g[k][::-1]); return out
def sim_pairs(pos,vel,L,a,H,m,mc,los,keep,rng,mode='sky',iso=.15,hostok=None,depth_iso=False,hostmin=10.3):
    """pos comoving Mpc, vel km/s, H km/s per proper Mpc. returns host index, masses, pairs."""
    ax=[i for i in range(3) if i!=los]; use=np.where(m>min(mc,hostmin-.15))[0]; m_=m[use]
    P=np.mod(pos[use][:,ax],L); P[P>=L]=0; T=cKDTree(P,boxsize=L); kp=keep[use]
    h=np.where(kp&(m_>hostmin)&(m_<=11.7)&(True if hostok is None else hostok[use]))[0]
    q=T.query_ball_point(P[h],1.0/a,return_sorted=False); ln=np.array([len(x) for x in q]); hi=np.repeat(np.arange(len(h)),ln); cj=np.concatenate(q).astype(int)
    k=cj!=h[hi]; hi,cj=hi[k],cj[k]
    d=P[cj]-P[h[hi]]; d-=L*np.round(d/L); R=a*1000*np.hypot(d[:,0],d[:,1])
    dz=pos[use][cj,los]-pos[use][h[hi],los]; dz-=L*np.round(dz/L); dz*=a
    dv=vel[use][cj,los]-vel[use][h[hi],los]+H*dz
    k=abs(dv)<1500
    if depth_iso: k&=abs(dz)<2
    hi,cj,R,dz,dv=hi[k],cj[k],R[k],dz[k],dv[k]
    bad=(kp[cj]&(m_[cj]>m_[h[hi]]-iso))|(~kp[cj]&(m_[cj]>m_[h[hi]])&(R<300))
    good=np.ones(len(h),bool); good[hi[bad]]=False
    k=good[hi]&kp[cj]&(m_[cj]>mc); new=np.cumsum(good)-1
    return use[h[good]],new[hi[k]],use[cj[k]],R[k],dv[k],dz[k]
def ranknorm(x,m,rng,w=.1):
    """gaussianised rank of x at fixed star mass (bins of w dex)."""
    b=np.floor(m/w).astype(int); out=np.zeros(len(x))
    for u in np.unique(b):
        k=np.where(b==u)[0]; out[k]=ndtri((rankdata(x[k]+1e-9*rng.random(len(k)))-.5)/len(k))
    return out
def top_share(score,m,share,w=.1):
    """the share(m) with highest score within star-mass bins of w dex is blue."""
    b=np.floor(m/w+1e-9).astype(int); out=np.zeros(len(m),bool)
    for u in np.unique(b):
        k=np.where(b==u)[0]; f=share(m[k]).mean(); n=int(round(f*len(k))); out[k[np.argsort(-score[k])[:n]]]=True
    return out
def chi(v,C): 
    x=float(v@np.linalg.solve(C,v)); return x,float(_chi2.sf(x,len(v)))
def xfit(s,d,C):
    i=np.linalg.solve(C,d); e=1/np.sqrt(d@i); return float(s@i*e*e),float(e)
def cov(D):
    D=D[np.isfinite(D).all(1)]; return np.cov(D.T),len(D)
