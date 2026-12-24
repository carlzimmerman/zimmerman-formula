import sys; sys.dont_write_bytecode=True
import os
for k in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np
RT="REPO/closure_2026_12_23/"
sys.path.insert(0,RT+"WBJ3_hidden_share_from_speeds")
import wbj_mix as X
D0="WORK/mix/"; CATS="WORK/wbj1A/cats.npz"
H,W,wbp=X.H,X.W,X.wbp; LFl=X.LF; nb=len(LFl)-1
_c={}
def draws(s):
    if s not in _c:
        D=np.load(D0+f"draws_{s}.npz"); _c[s]={k:D[k] for k in D.files}
    return _c[s]
def cat(s):
    Z=np.load(CATS); t=s[0]+("_raw|" if s.endswith("raw") else "_cor|"); return {k:Z[t+k] for k in W.COLS}
def real(s):
    D=np.load(D0+f"real_{s}.npz"); return {k:D[k] for k in D.files}
def shape(D,foot):
    a0=H.FOOT[foot]; y=wbp.y_extN(a0); return y/(y+D["g3"]/a0)*(W.FLOOR[foot]-1)
class M2(X.Mix):
    """Mix rebuilt with options: rest factor, own kick array, per-pair speed factor for hidden pairs, own orb array for the boost (callable x->orb), mask"""
    def __init__(self,s,foot,rest=1.0,kick=None,hidfac=None,orbf=None,fac=None,mask=None,grid=None,noise=None):
        D=draws(s); self.mode="law"; self.kinds=["published"]; self.grid=np.arange(-1,2.01,.25) if grid is None else grid
        z=np.digitize(D["gN"],X.ZG)-1; self.nz=nzn=len(X.ZG)-1; good=(z>=0)&(z<nzn)
        if mask is not None: good&=mask
        q=(1+X.ALPH)[:,None]/2*np.maximum(D["e"],.02)[None]**(X.ALPH[:,None]-1); self.C=np.zeros((len(self.grid),6,2,nzn,nb+1)); sh=shape(D,foot); K=D["kick"] if kick is None else kick
        R=D["rest"]*rest
        if noise is not None: R=R+noise
        for i,x in enumerate(self.grid):
            core=(D["orb"]*(1+x*sh)[:,None] if orbf is None else orbf(x))
            if fac is not None: core=core*fac[:,None]
            for j in(0,1):
                v=core+R if j==0 else (core*(1 if hidfac is None else hidfac[:,None])+R+K); v=np.hypot(v[:,0],v[:,1]); ok=good&(v<D["lim"])&(v<6)&(v>.01)
                t=z[ok]*nb+np.clip(((np.log(v[ok])-LFl[0])/(LFl[1]-LFl[0])).astype(int),0,nb-1)
                for m in range(6): self.C[i,m,j,:,1:]=np.bincount(t,q[m][ok],nzn*nb).reshape(nzn,nb).cumsum(1)
        nd=X.n_draws(D); self.keep=np.bincount(z[good],minlength=nzn)/nd>=X.MINBIN
        self.C/=np.maximum(self.C[...,-1:],1e-300); v=np.minimum(D["lim"],6)*np.sqrt(D["u"]); ok=good&(v>.01)
        r=D["sk"]**1.6; t=z[ok]*nb+np.clip(((np.log(v[ok])-LFl[0])/(LFl[1]-LFl[0])).astype(int),0,nb-1); self.U=np.zeros((nzn,nb+1)); self.U[:,1:]=np.bincount(t,None,nzn*nb).reshape(nzn,nb).cumsum(1); self.U/=np.maximum(self.U[:,-1:],1e-300)
        self.rho=np.array([r[good&(z==i)].mean() if (good&(z==i)).any() else 0 for i in range(nzn)])/r[good].mean(); self.zones="g"
    def lumpP(self,x,al,sc,f,c=0.0): return self.prob(x,al,sc,[f],c)
def summ(mx,n,**kw):
    b=X.fit(mx,n,**kw); e=X.error(mx,n,b,.3,**kw); d=X.deviance(n,mx.prob(b["x"],b["al"],b["scale"],b["shares"],b["c"]))
    n0=X.fit(mx,n,x=0.0,**kw)["nll"]; n1=X.fit(mx,n,x=1.0,**kw)["nll"]
    return dict(A=round(b["x"],3),e=round(e,3),f=round(b["shares"][0],3),al=round(b["al"],2),s=round(b["scale"],3),c=round(b["c"],4),dev=round(d,1),dN=round(n0-b["nll"],1),dB=round(n1-b["nll"],1))
def rdata(mx,s,mask=None):
    D=real(s); m=slice(None) if mask is None else mask; return mx.data(D["vt"][m],D["gN"][m],D["sk"][m])
