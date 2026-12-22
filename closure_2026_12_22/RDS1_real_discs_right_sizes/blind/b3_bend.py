"""Ring lifts of each disc for a unit extra pull along the axis, rigid and live halo, and the shape number w1.
Units per disc: G M_b = R_d = 1."""
import numpy as np, os, sys, warnings
from scipy.special import k1
from scipy.interpolate import CubicSpline
warnings.filterwarnings('ignore',message='.*matmul.*')
HERE=os.path.dirname(os.path.abspath(__file__)); X=os.path.join(HERE,'../../../_external_data/rds1_blind/')
G=6.6743e-11; MSUN=1.98892e30; KPC=3.0856775814913673e19; H0=70e3/(1e3*KPC); A0={'canonical':9.3603e-11,'alt':1.1312e-10}
RATIO=1.6563; h=0.2; RMAX=12.
class Geo:
    def __init__(s,tab='t_m2n1.npz',nr=160,rin=.003,rout=1500.,ratio=RATIO):
        t=np.load(X+tab); s.Rn=t['Rn']; n=len(s.Rn); s.m=t['m']; s.n=n
        def fix(K): K=(K+K.T)/2; return K-np.diag(K.sum(1))
        s.KN=fix(t['KN']); KE=np.array([fix(k) for k in t['KE']]); s.le=np.log(t['etas']); s.spl=CubicSpline(s.le,KE)
        s.r=np.concatenate([np.geomspace(rin,.3,nr//4,endpoint=False),np.geomspace(.3,30,nr//2,endpoint=False),np.geomspace(30,rout,nr//4)])
        # ring quadrature
        g,w=np.polynomial.legendre.leggauss(6); e=np.unique(np.concatenate([s.Rn,np.arange(0,2,.05),np.arange(2,RMAX+.01,.1)]))
        R=(e[:-1,None]+np.diff(e)[:,None]*(g+1)/2).ravel(); wR=(np.diff(e)[:,None]*w/2).ravel()*R*np.exp(-R)
        gz,wz=np.polynomial.legendre.leggauss(24); tz=(gz+1)/2; z=h*np.arctanh(tz); wz=wz/2
        RR,ZZ=np.meshgrid(R,z,indexing='ij'); dm=np.outer(wR,wz).ravel(); rr=np.hypot(RR,ZZ).ravel(); c2=(ZZ.ravel()/rr)**2
        B=np.array([np.interp(RR.ravel(),s.Rn,np.eye(n)[i]) for i in range(n)])
        rk=np.concatenate([[0],s.r]); j=np.clip(np.searchsorted(rk,rr)-1,0,len(rk)-2); H=rk[j+1]-rk[j]; f=(rr-rk[j])/H
        # d/dz of N_k(r) z/r for the two nodes round each point
        lo=(-c2/H+(1-f)*(1-c2)/rr)*dm; hi=(c2/H+f*(1-c2)/rr)*dm; K=len(rk)
        s.T=np.zeros((n,n,K))
        for a in range(n):
            for b in range(max(0,a-1),min(n,a+2)):
                q=B[a]*B[b]; s.T[a,b]=np.bincount(j,q*lo,K)+np.bincount(j+1,q*hi,K)
        s.T=s.T[:,:,1:]; s.C=s.T.sum(1)
        s.Mb=np.array([dm[rr<x].sum() for x in s.r])
        # l=1 radial operator, linear elements; unknown at s.r (0 at r=0)
        g4,w4=np.polynomial.legendre.leggauss(4); g4=(g4+1)/2; w4=w4/2; h_=np.diff(rk); s.xq=rk[:-1,None]+h_[:,None]*g4; s.wq=h_[:,None]*w4
        s.N0,s.N1=1-g4,g4; L=np.zeros((K,K)); i=np.arange(K-1)
        r2=s.xq**2*s.wq
        for (a,Na,da) in ((0,s.N0,-1),(1,s.N1,1)):
            for (b,Nb,db) in ((0,s.N0,-1),(1,s.N1,1)):
                np.add.at(L,(i+a,i+b),(r2*da*db/h_[:,None]**2+2*Na*Nb*s.wq).sum(1))
        L[-1,-1]+=2*rk[-1]; s.L0=L[1:,1:]; s.K=K-1; s.P=-3*np.linalg.solve(s.L0,s.C.T)
        s.Mbq=np.interp(np.log(s.xq),np.log(s.r),s.Mb); 
        inn=s.xq<s.r[0]; s.Mbq[inn]=s.Mb[0]*(s.xq[inn]/s.r[0])**3
        s.set_ratio(ratio)
    def set_ratio(s,ratio):
        s.ratio=ratio; L=3*ratio; s.w=np.zeros(s.n)
        N=400; x=(np.arange(N)+.5)*L/N; l=np.sinh(np.linspace(0,np.arcsinh(RMAX/.02),1200))*.02; dl=np.gradient(l); dl[0]/=2;dl[-1]/=2
        R=np.hypot(x[:,None],l); S=np.exp(-R)*(R<RMAX)*dl; Z=np.array([(S*np.interp(R,s.Rn,np.eye(s.n)[i])).sum(1)/S.sum(1) for i in range(s.n)]).T
        lt=S.sum(1); s.light_check=np.abs(lt/(x*k1(x))-1).max()
        D=np.stack([np.ones(N),np.sqrt(x)],1); inv=np.linalg.solve(D.T@(lt[:,None]*D),D.T*lt); s.w=.5*L**-.5/3.75*(inv[1]@Z)
def halo(lgV,lgrs,Rd,Mb):
    """returns M200/Mb, R200/Rd, rs/Rd"""
    V=10**lgV*1e3; M=V**3/(10*G*H0); R=G*M/V**2; return M/(Mb*MSUN),R/(Rd*KPC),10**lgrs/Rd
CORE=0.   # softening of the cusp, in R_d; non-zero only in checks
def rho_fn(x,M2,R2,rs,p=12):
    """un-normalised density, its derivative"""
    u=np.sqrt(x*x+CORE**2); a=u/rs; t=1/(1+(u/R2)**p); f=u**-.5*(1+a)**-2.5*t
    return f,f*(-.5/u-2.5/rs/(1+a)-p*(u/R2)**p/u*t)*x/u
def halo_tables(g,M2,R2,rs):
    x=g.xq.ravel()[None]; f,df=rho_fn(x,M2[:,None],R2[:,None],rs[:,None])
    # enclosed mass on a private log grid
    lr=np.linspace(np.log(1e-5),np.log(3000),3000); y=np.exp(lr); F,_=rho_fn(y[None],M2[:,None],R2[:,None],rs[:,None]); I=4*np.pi*F*y**3
    cm=np.concatenate([np.zeros((len(M2),1)),np.cumsum((I[:,1:]+I[:,:-1])/2*(lr[1]-lr[0]),1)],1)+(4*np.pi*F[:,:1]*y[0]**3/2.5)
    nn=np.array([M2[i]/np.interp(np.log(R2[i]),lr,cm[i]) for i in range(len(M2))]); cm*=nn[:,None]
    it=lambda q:np.array([np.exp(np.interp(np.log(q),lr,np.log(c))) for c in cm])
    return dict(rho=f*nn[:,None],drho=df*nn[:,None],Mq=it(g.xq.ravel()),Mn=it(g.r),Mc=cm[:,-1],y=y,cm=cm)
def solve(g,eta,M2,R2,rs,gauge='disc',source=True,full=False,batch=250):
    out={k:[] for k in('rigid','live','ah','xr','xl','v','bal','Mc','keep')}
    for s0 in range(0,len(eta),batch):
        sl=slice(s0,s0+batch); e=eta[sl]; H=halo_tables(g,M2[sl],R2[sl],rs[sl]); nb=len(e); n,K=g.n,g.K
        KD=g.KN+g.spl(np.log(e)); gh=H['Mn']/g.r**2; S=np.einsum('abk,dk->dab',g.T,gh); mc=H['Mc']; asys=1/(1+mc)
        f=g.m[None]/g.m.sum()*(1-asys)[:,None]*g.m.sum()
        xr=np.linalg.solve(KD+S,f[...,None])[...,0]
        q=(H['drho']/((H['Mq']+g.Mbq.ravel())/g.xq.ravel()**2)).reshape(nb,-1,4)*g.xq**2*g.wq*4*np.pi
        Q=np.zeros((nb,K+1,K+1)); i=np.arange(K)
        for a,Na in((0,g.N0),(1,g.N1)):
            for b,Nb in((0,g.N0),(1,g.N1)): Q[:,i+a,i+b]+=(q*Na*Nb).sum(2)
        Q=Q[:,1:,1:]
        A=np.zeros((nb,n+K+1,n+K+1)); b_=np.zeros((nb,n+K+1))
        A[:,:n,:n]=KD+S; A[:,:n,n:n+K]=g.C; b_[:,:n]=f
        A[:,n:n+K,n:n+K]=g.L0+Q; A[:,n:n+K,-1]=Q@g.r
        if source: A[:,n:n+K,:n]=Q@g.P
        if gauge=='disc': A[:,-1,n:n+K]=g.C.sum(0)
        elif gauge=='centre': A[:,-1,n+3]=1
        elif gauge=='far': A[:,-1,n+K-1]=1
        elif gauge=='strict': A[:,-1,-1]=1; b_[:,-1]=asys
        sc=1/np.sqrt(np.abs(np.einsum('dii->di',A))+1e-12); sc[:,-1]=1
        x=np.linalg.solve(A*sc[:,:,None]*sc[:,None,:],(b_*sc)[...,None])[...,0]*sc
        xl=x[:,:n]; v=x[:,n:n+K]
        pull=np.einsum('dab,db->d',S,xl)+v@g.C.sum(0)
        out['rigid'].append(xr@g.w); out['live'].append(xl@g.w); out['ah'].append(x[:,-1]/asys); out['bal'].append(pull/f.sum(1)-1); out['Mc'].append(mc)
        y=H['y']; out['keep'].append((H['cm']/(y**2+1.7**2)).max(1))
        if full: out['xr'].append(xr); out['xl'].append(xl); out['v'].append(v)
    return {k:np.concatenate(v) for k,v in out.items() if v}
def data():
    D=os.path.join(HERE,'../../../_external_data/syn14_warps/'); s=np.load(D+'sources.npz'); m=np.load(D+'measurement/measurement/new_w1.npz',allow_pickle=True); hh=np.load(D+'catalogue/catalogue/warp_halos.npy'); r=s['rows']
    return dict(Mb=s['Mb'][s['own']],D=s['dD'],th=m['th50'][r].astype(float),w=m['w1_mf_r'][r],e=m['w1_mf_err_r'][r],lgV=hh[r,9],lgrs=hh[r,11],ob=np.load(D+'bend.npz')['ob'],dA=np.load(D+'fc_main.npz')['dA'][...,0])
def prep(d,ratio=RATIO):
    Rd=d['th']/206264.806*d['D']*1e3/ratio; M2,R2,rs=halo(d['lgV'],d['lgrs'],Rd,d['Mb']); au=G*d['Mb']*MSUN/(Rd*KPC)**2
    return Rd,M2,R2,rs,au
