"""I1: own fit. Speeds of both sides, compared bin by bin; everything that belongs to one galaxy is put into its covariance (no per-galaxy minimiser);
sample-wide numbers by BFGS; size errors by resampling galaxies. Noise: published error + white floor + a smooth part common to both sides + a smooth part of each side; multivariate Student t."""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
H=os.path.dirname(os.path.abspath(__file__)); os.chdir(H)
import numpy as np,pickle
from scipy.optimize import minimize
from scipy.special import gammaln
G=4.30091e-6; A0U=1e-10*3.0856775814913673e19/1e6      # 1e-10 m/s^2 in (km/s)^2/kpc
H0=67.4/1000; X=np.linspace(.1,6,60); LS=np.log([.32,.5,.8]); LA=np.log([.6,.9,1.35,2.025]); L10=np.log(10)
# sample-wide numbers: ln a0/1e-10, colour slope, log10 gas, roundness, extra weight, gradient (dex per length), ln star scale, size
P0=np.array([np.log(1.1),1.,0.,.5,0.,0.,np.log(.5),0.]); SP=np.array([np.inf,.25,.10,.35,.20,.03,0,np.inf])
_D=None
def data():
    global _D
    if _D is None: _D=pickle.load(open('i1_data.pkl','rb'))
    return _D
class Sam:
    def __init__(s,group='practice',law='A',fw=1.8,oneside=False,field='',incin=70.,rmin=0.,see=.04,sel=None,nuis=(.10,.2,4.),hyper=None,nu=6.):
        M,F,gk,C=data(); s.law=law; s.hyper=hyper; s.nu=nu
        ok=M['lock']==(group=='locked') if group!='all' else np.ones(len(M['n']),bool)
        if sel is not None: ok=ok&sel(M)
        idx=np.where(ok)[0]; rows=[C[(fw,oneside)][i] for i in idx]
        s.f=lambda k,d='':F[d][k][idx]
        s.gs=s.f('gs',field); s.gt=s.f('gt',field); s.gg=s.f('gg',field); s.ms=s.f('ms',field); s.mt=s.f('mt',field); s.mg=s.f('mg',field); s.T=s.f('T',field)
        s.dB=[s.f(k,'_ball')-s.f(k) for k in('gs','ms','T')]; s.dH=[(s.f(k,'_sphere')-s.f(k,'_ball'))/.4 for k in('gs','ms','T')]
        s.gk=gk[idx]*s.gs; s.rd=M['rd'][idx]; s.R=X*s.rd[:,None]; s.Rd=M['Rd'][idx]; s.inc=M['inc'][idx]; s.names=[M['n'][i] for i in idx]; s.idx=idx
        D=4.0; dist=None
        s.S=[(r) for r in rows]
        ng=len(idx); nb=max(len(r) for r in rows)
        W=np.zeros((ng,nb,61)); W0=W.copy(); y=np.zeros((ng,nb)); e=np.ones((ng,nb)); sd=np.zeros((ng,nb)); x=np.ones((ng,nb)); m=np.zeros((ng,nb),bool)
        for i,r in enumerate(rows):
            for j,q in enumerate(r): sd[i,j],_,x[i,j],y[i,j],e[i,j],W[i,j],W0[i,j]=q; m[i,j]=1
        s.W=W; p=P0.copy(); V=s.nodes(p); a=np.einsum('gbn,gn->gb',W,V); b=np.einsum('gbn,gn->gb',W0,V)
        u=x/s.Rd[:,None]; m&=np.abs(a/np.where(b>0,b,1)-1)<=see; m&=~((u<2)&(s.inc[:,None]>incin)); m&=(u>=rmin)&(u<=5.9)
        keep=(m.sum(1)>=MINB)
        for k in ('gs','gt','gg','ms','mt','mg','T','gk','rd','R','Rd','inc','W','idx'): setattr(s,k,getattr(s,k)[keep])
        s.dB=[q[keep] for q in s.dB]; s.dH=[q[keep] for q in s.dH]
        y,e,sd,x,m,a=[q[keep] for q in (y,e,sd,x,m,a)]; s.W=s.W*m[:,:,None]
        s.y,s.e,s.sd,s.x,s.m=y,e,sd,x,m; s.n=m.sum(1); s.u=x/s.Rd[:,None]; s.ng=keep.sum()
        f=np.array([np.median(y[i][m[i]]/a[i][m[i]]) for i in range(s.ng)]); s.f0=f; s.set_ref(a*f[:,None])
        d=s.idx; s.sD=np.minimum(np.hypot(M['sD'][d],300/(70*np.maximum(M['rd'][d]/M['Rd'][d]*206.265,1))),.25)
        s.sH=M['sH'][d]; s.sel=dict(bar=np.array(M['bar'])[d],survey=np.array(M['survey'])[d],meas=M['meas'][d]); s.nuis=nuis; s.w=np.ones(s.ng)
    def set_ref(s,vr): s.vr=np.where(s.m,np.maximum(vr,10.),1.); s.vtop=(s.vr*s.m).max(1)
    def pulls(s,p,dls=0,dct=0,dlg=0):
        la,ct,lg,ro,hv,gr,ls,size=p; S=np.exp(ls+dls); F=10**(lg+dlg); c=ct-1+dct
        gs=s.gs+c*s.gt+ro*s.dB[0]+hv*s.dH[0]+gr*s.gk; ms=s.ms+c*s.mt+ro*s.dB[1]+hv*s.dH[1]
        gN=np.maximum(S*gs+F*s.gg,1e-3*S*np.abs(s.gs)+1e-9); a0=np.exp(la)*A0U; gr_=gN*(.5+np.sqrt(.25+a0/gN))
        T=s.T+ro*s.dB[2][...]+hv*s.dH[2]; x=np.clip((np.log(S)-LS[0])/(LS[1]-LS[0]) if np.log(S)<LS[1] else 1+(np.log(S)-LS[1])/(LS[2]-LS[1]),-.5,2.5); i=int(np.clip(x,0,1)); fx=x-i
        q=np.clip((la-LA[0])/(LA[1]-LA[0]),-1,4); j=int(np.clip(q,0,2)); fq=q-j
        T=(1-fx)*((1-fq)*T[:,i,j]+fq*T[:,i,j+1])+fx*((1-fq)*T[:,i+1,j]+fq*T[:,i+1,j+1])
        return gN,gr_,T,S*ms+F*s.mg,a0
    def nodes(s,p,**k):
        gN,g,T,Mx,a0=s.pulls(p,**k); lr=T
        if s.law=='B':
            t=2*np.pi*np.sqrt(s.R/g); w=1/(1+(t*H0/.02)**2); sp=np.maximum(G*Mx/s.R**2,1e-9); c=sp*(np.sqrt(.25+a0/sp)-.5)
            gl=gN+w*(g*np.exp(T)-gN)+(1-w)*c; lr=np.log(gl/g)
        v=np.sqrt(g*np.exp(p[7]*lr)*s.R); return np.concatenate([np.zeros((len(v),1)),v],1)
    def model(s,p,**k): return np.einsum('gbn,gn->gb',s.W,s.nodes(p,**k))
    def cov_noise(s,h):
        """h: ln white floor (share of top speed), ln common smooth, ln side smooth, ln length (in ln radius), ln factor on published errors"""
        fl,ac,as_,le,fe=np.exp(h); l=np.log(np.maximum(s.u,1e-3)); d=np.abs(l[:,:,None]-l[:,None,:])/le; k=np.exp(-d)
        same=(s.sd[:,:,None]==s.sd[:,None,:]); mm=s.m[:,:,None]&s.m[:,None,:]
        # published errors and floor
        C=(ac**2*k+as_**2*k*same)*mm; i=np.arange(C.shape[1]); dg=((fe*s.e)**2+(fl*s.vtop[:,None])**2)/s.vr**2
        C[:,i,i]+=np.where(s.m,dg,1.); return C
    def jac(s,p):
        b=s.model(p); J=[]
        J.append((s.model(p,dls=.1)-s.model(p,dls=-.1))/.2*s.nuis[0]*L10)
        J.append((s.model(p,dlg=.1)-s.model(p,dlg=-.1))/.2*s.sH[:,None])
        J.append((s.model(p,dct=.1)-s.model(p,dct=-.1))/.2*s.nuis[1])
        J.append(b*np.hypot(np.radians(s.nuis[2])/np.tan(np.radians(s.inc)),.5*s.sD)[:,None])
        J.append(s.sd*10.*s.m)                                                                      # systemic speed 10 km/s
        n=s.nodes(p); dv=np.gradient(n,axis=1)/(.1*s.Rd[:,None]); J.append(s.sd*.7*np.einsum('gbn,gn->gb',s.W,dv))    # centre 0.7 arcsec
        return b,np.stack(J,2)/s.vr[:,:,None]
    def lnl(s,p,h,parts=False):
        b,J=s.jac(p); C=s.cov_noise(h)+J@J.transpose(0,2,1); r=(s.y-b)/s.vr*s.m; L=np.linalg.cholesky(C); z=np.linalg.solve(L,r[:,:,None])[:,:,0]
        x2=(z**2).sum(1); ld=2*np.log(np.diagonal(L,axis1=1,axis2=2)).sum(1); nu=s.nu; n=s.n
        q=-.5*ld-(nu+n)/2*np.log1p(x2/nu)+gammaln((nu+n)/2)-gammaln(nu/2)-n/2*np.log(nu*np.pi); s.x2=x2
        return q if parts else (q*s.w).sum()
    def prior(s,p,sp): m=np.isfinite(sp)&(sp>0); return -.5*(((p-P0)[m]/sp[m])**2).sum()
    def fit(s,h,p=None,sp=SP,free=None,fixed={},hfree=False,verbose=False,hess=True):
        """returns p, minus2lnL, sd"""
        p=P0.copy() if p is None else p.copy()
        for k,v in fixed.items(): p[k]=v
        sp=np.array(sp,float); fr=[i for i in range(8) if sp[i]>0 and i not in fixed]; sc=np.array([.15,.2,.1,.35,.2,.03,.1,.4])[fr]; nh=len(h) if hfree else 0; h=np.array(h,float)
        def un(q): pp=p.copy(); pp[fr]=p[fr]+q[:len(fr)]*sc; return pp,(h+q[len(fr):]*.3 if nh else h)
        def fn(q):
            pp,hh=un(q); v=-(s.lnl(pp,hh)+s.prior(pp,sp))+(.5*((hh-HP)**2/1.5**2).sum() if nh else 0); return v if np.isfinite(v) else 1e10
        o=minimize(fn,np.zeros(len(fr)+nh),method='BFGS',options=dict(gtol=.02,eps=1e-3,maxiter=60)); pp,hh=un(o.x)
        s.evals=o.nfev
        er=np.sqrt(np.diag(o.hess_inv))[:len(fr)]*sc if hess else None
        e8=np.zeros(8); e8[fr]=er; return pp,2*o.fun,e8,hh
MINB=4      # two radii seen on both sides
HP=np.log([.02,.05,.03,.5,1.])
