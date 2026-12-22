import numpy as np, warnings; warnings.filterwarnings("ignore",message=".*encountered in matmul")
from scipy.special import erf
from sky_build import DC,SAMP
NB=150; DVB=10.; ED=np.arange(NB+1)*DVB
MB=(10.6,10.9,11.2,11.7); NAMES=[f'{s} {a}-{b}' for s in SAMP for a,b in zip(MB[:-1],MB[1:])]
def gbin(sig):
    c=erf(ED[None,:]/(np.sqrt(2)*sig[:,None])); return np.diff(c,axis=1)/c[:,-1:]
def fit(Hh):
    """Hh (nfit, NB) histogram of |dv|. Gaussian (centre 0) + flat floor inside 1500. returns sigma, share"""
    Hh=np.atleast_2d(np.asarray(Hh,float)); n=Hh.shape[0]; N=Hh.sum(1)
    best=np.full(n,-np.inf); ls=np.zeros(n); la=np.zeros(n)
    for s0 in np.geomspace(60,700,14):
        g=gbin(np.array([s0]))[0]
        for A in (.2,.4,.6,.8,.95):
            L=Hh@np.log(A*g+(1-A)/NB); k=L>best; best[k]=L[k]; ls[k]=np.log(s0); la[k]=np.log(A/(1-A))
    for it in range(60):
        s=np.exp(ls); A=1/(1+np.exp(-la)); g=gbin(s); dg=(gbin(s*np.exp(1e-4))-gbin(s*np.exp(-1e-4)))/2e-4
        p=A[:,None]*g+(1-A[:,None])/NB; d1=A[:,None]*dg; d2=(A*(1-A))[:,None]*(g-1/NB); r=Hh/p
        s1=(r*d1).sum(1); s2=(r*d2).sum(1); q=N[:,None]/p
        F11=(q*d1*d1).sum(1); F12=(q*d1*d2).sum(1); F22=(q*d2*d2).sum(1)*1.0+1e-9; D=F11*F22-F12**2+1e-30
        u1=(F22*s1-F12*s2)/D; u2=(-F12*s1+F11*s2)/D
        ls=np.clip(ls+np.clip(u1,-.3,.3),np.log(30),np.log(1500)); la=np.clip(la+np.clip(u2,-1,1),-6,9)
        if np.max(np.abs(u1))<1e-6: break
    return np.exp(ls),1/(1+np.exp(-la))
def cls(sample,lm,edges=MB):
    k=np.digitize(lm,edges)-1; k=np.where((k<0)|(k>=len(edges)-1),-1,k); return np.where(k>=0,k+(len(edges)-1)*list(SAMP).index(sample),-1)
ANN=np.array([30,60,100,150,250,500.]); 
def company(R,w,c,hid,mult,Nh,nc,lo=30,hi=500):
    """net company per class and draw"""
    ar=(hi**2-lo**2)/(1000**2-700**2)
    a=(R>=lo)&(R<hi); f=(R>=700)&(R<1000)
    ww=np.where(a,1.,0)-ar*np.where(f,1.,0); k=(a|f)&(c>=0); ww=ww[k]*w[k]; c=c[k]; hid=hid[k]
    return np.array([np.bincount(c,ww*m[hid],nc) for m in mult])/Nh
def hists(dv,w,c,hid,mult,nc):
    b=np.minimum((np.abs(dv)/DVB).astype(int),NB-1); k=c>=0; ix=c[k]*NB+b[k]; w=w[k]; hid=hid[k]
    return np.array([np.bincount(ix,w*m[hid],nc*NB).reshape(nc,NB) for m in mult])
def fitall(H):
    B,nc,_=H.shape; s,A=fit(H.reshape(-1,NB)); return s.reshape(B,nc),A.reshape(B,nc)
_sk=dict(np.load('sky_pairs.npz')); _all=dict(np.load('sky_all.npz'))
_e=np.arange(12,19.8,.5); _n=np.histogram(_all['mag'],_e)[0]; _m=np.histogram(_all['mag'][_all['meas']],_e)[0]
SHARE=_m/np.maximum(_n,1)
def sky_counts(sample):
    """star masses of measured galaxies with weight 1/share(magnitude), sorted down: cumulative number"""
    z1,z2,_=SAMP[sample]; k=(_all['z']>=z1)&(_all['z']<z2)&_all['meas']&(_all['lm']>9)
    lm=_all['lm'][k]; w=1/SHARE[np.clip(np.digitize(_all['mag'][k],_e)-1,0,len(SHARE)-1)]
    o=np.argsort(-lm); return lm[o],np.cumsum(w[o])
_sc={s:sky_counts(s) for s in SAMP}
def volume(sample,area,hfac=1.):
    z1,z2,_=SAMP[sample]; return area/41252.96*4*np.pi/3*(DC(z2)**3-DC(z1)**3)*hfac
def sky(sample,margin=.15,weights='w1',edges=MB,rng_seed=11,B=200,cover=None,zr=None):
    g=lambda k:_sk[sample+'_'+k]
    iso=(g('dmax')<=-margin)&~g('bad')
    if cover is not None: iso&=np.load('edge.npz')[sample]>=cover
    if zr is not None: iso&=(g('z')>=zr[sample][0])&(g('z')<zr[sample][1])
    c=np.where(iso,cls(sample,g('lm'),edges),-1)
    w=np.ones(len(g('I'))) if weights is None else g(weights)
    n=len(iso); rng=np.random.default_rng(rng_seed+list(SAMP).index(sample)); pool=np.where(iso)[0]
    mult=np.zeros((B+1,n),'i2'); mult[0]=1
    for b in range(1,B+1): mult[b]=np.bincount(rng.choice(pool,len(pool)),minlength=n)
    return dict(c=c,q=g('q'),lm=g('lm'),I=g('I'),R=g('R'),dv=g('dv'),w=w,mult=mult,plm=g('plm'),pq=g('pq'),z=g('z'),iso=iso)
class Sim:
    def __init__(s,area=2720,seeds=(1,2,3,4),margin=.15,edges=MB,hubble=False,bright=0.,densfac=1.,scat=0.,file='sim_pairs.npz',hostmin=10.3):
        """hubble: treat the box as an observer with H0=70 would (distances x .678/.7, volumes the same)"""
        d=np.load(file); s.sm=d['sm']; s.hostmin=hostmin
        if scat>0: s.sm=s.sm+np.random.default_rng(int(1000*scat)).normal(0,scat,len(s.sm))
        s.mh=d['mh']; s.ssfr=d['ssfr']; s.strip=d['strip']; s.cen=d['cen']; n=len(s.sm); s.n=n
        fR=.678/.7 if hubble else 1.; V=(250/.678*fR)**3
        o=np.argsort(-s.sm); rank=np.empty(n); rank[o]=np.arange(n)+.5
        s.lmD={}; s.data={}; s.lim={}
        for sa in SAMP:
            lm,cum=_sc[sa]; s.lmD[sa]=np.interp(rank/V*volume(sa,area)*(densfac[sa] if isinstance(densfac,dict) else densfac),cum,lm)
            s.lim[sa]=[float(np.min(s.sm[s.lmD[sa]>=x])) for x in (SAMP[sa][2],10.3,10.6)]
        s.edges=edges; s.margin=margin
        P={k:d[k] for k in d.files if k[0] in 'IJRV3' and len(k)==2 and k!='id'}
        for sa in SAMP:
            L=s.lmD[sa]; out=[]; hosts=[]
            for sd in seeds:
                for los in range(3):
                    rng=np.random.default_rng([sd,los]); me=rng.random(n)<.804; Lb=L if bright==0 else L+bright*rng.normal(size=n)
                    I=P[f'I{los}'];J=P[f'J{los}'];R=P[f'R{los}']*fR
                    k=me[I]; dm=np.full(n,-9.); q=k&me[J]&(R<1000); np.maximum.at(dm,I[q],(L[J]-L[I])[q])
                    bad=np.zeros(n,bool); q=k&~me[J]&(R<300)&(Lb[J]>Lb[I]); bad[I[q]]=True
                    iso=me&(dm<=-margin)&~bad; c=np.where(iso,cls(sa,L,edges),-1)
                    hh=np.where(c>=0)[0]; hosts.append((hh,c[hh]))
                    q=(c[I]>=0)&me[J]&(L[J]>=SAMP[sa][2])&(R>=30)&(R<1000)
                    out.append((I[q],J[q],R[q],P[f'V{los}'][q],P[f'3{los}'][q],c[I[q]],np.full(q.sum(),len(hosts)-1)))
            s.data[sa]=dict(zip(('I','J','R','dv','r3','c','run'),[np.concatenate(x) for x in zip(*out)]))
            s.data[sa]['hid']=np.concatenate([h[0] for h in hosts]); s.data[sa]['hc']=np.concatenate([h[1] for h in hosts])
            s.data[sa]['hrun']=np.concatenate([np.full(len(h[0]),i) for i,h in enumerate(hosts)])
        s.nrun=len(seeds)*3
    def mult(s,B=40,seed=5):
        rng=np.random.default_rng(seed); pool=np.where(s.sm>s.hostmin)[0]; m=np.zeros((B+1,s.n),'i2'); m[0]=1
        for b in range(1,B+1): m[b]=np.bincount(rng.choice(pool,len(pool)),minlength=s.n)
        return m
def combine(ysky,ysim):
    """ln speed sky (B+1,nc) and simulation: mean of the classes with the full covariance"""
    y=ysky[0]-ysim[0]; C=np.cov(ysky[1:].T)+np.cov(ysim[1:].T); W=np.linalg.inv(C); o=np.ones(len(y))
    e=1/np.sqrt(o@W@o); m=e*e*(o@W@y); chi=(y-m)@W@(y-m)
    D=np.diag(1/np.diag(C)); wd=np.diag(D)/np.diag(D).sum(); 
    return dict(y=y,C=C,m=m,e=e,f=np.exp(2*m),ef=2*e*np.exp(2*m),chi=chi,plain=np.exp(2*y.mean()),eplain=2*np.sqrt(C.mean())*np.exp(2*y.mean()),diag=np.exp(2*(wd@y)))
def word(f,e):
    t=(f-1)/e
    if .9<=f<=1.1 and abs(t)<3: return 'THE PULL IS ORDINARY'
    if t>=3 and f>1.1: return 'GALAXIES PULL HARDER THAN WHAT FELL IN'
    if t<=-3 and f<.9: return 'GALAXIES PULL LESS'
    return 'CANNOT TELL'
