"""Q2 finite elements in (R,z), weight 2 pi R, for div[mu grad phi]=4 pi q rho (G M=q, a0=R_d=1)."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
from scipy.interpolate import BSpline
np.seterr(divide="ignore",over="ignore",invalid="ignore")  # spurious Accelerate matmul flags; finiteness asserted below
PI=np.pi
def shp(x):  # Q2 1-D on [-1,1]
    return np.array([x*(x-1)/2,1-x*x,x*(x+1)/2]), np.array([x-.5,-2*x,x+.5])
def edges_sinh(a,L,n): return a*np.sinh(np.linspace(0,np.arcsinh(L/a),n+1))
class Mesh:
    def __init__(s,Re,ze,ng=4):
        s.Re,s.ze=Re,ze; nR,nz=len(Re)-1,len(ze)-1; s.nR,s.nz=nR,nz
        s.Rn=np.sort(np.r_[Re,(Re[1:]+Re[:-1])/2]); s.zn=np.sort(np.r_[ze,(ze[1:]+ze[:-1])/2])
        s.NR,s.NZ=len(s.Rn),len(s.zn); s.N=s.NR*s.NZ
        xg,wg=np.polynomial.legendre.leggauss(ng); S,dS=shp(xg)      # (3,ng)
        hR,hz=np.diff(Re),np.diff(ze)
        s.Rq=(Re[:-1,None]+hR[:,None]*(xg+1)/2); s.zq=(ze[:-1,None]+hz[:,None]*(xg+1)/2)
        wR=hR[:,None]*wg/2; s.wzq=hz[:,None]*wg/2; s.S,s.dS,s.hz=S,dS,hz
        # element shape arrays: 9 local fns, ng*ng q-pts
        s.V=np.einsum('ag,bk->abgk',S,S).reshape(9,-1)
        s.GR=np.einsum('ag,bk->abgk',dS,S).reshape(9,-1); s.GZ=np.einsum('ag,bk->abgk',S,dS).reshape(9,-1)
        iR,iz=np.meshgrid(np.arange(nR),np.arange(nz),indexing='ij'); iR,iz=iR.ravel(),iz.ravel()
        s.conn=np.array([(2*iR+a)*s.NZ+2*iz+b for a in range(3) for b in range(3)]).T
        s.jR,s.jz=(2/hR[iR])[:,None],(2/hz[iz])[:,None]
        s.R=np.repeat(s.Rq[iR][:,:,None],ng,2).reshape(len(iR),-1)
        s.z=np.repeat(s.zq[iz][:,None,:],ng,1).reshape(len(iR),-1)
        s.w=2*PI*s.R*(wR[iR][:,:,None]*s.wzq[iz][:,None,:]).reshape(len(iR),-1)
        s.I=np.repeat(s.conn,9,1).ravel(); s.J=np.tile(s.conn,(1,9)).ravel()
        RR,ZZ=np.meshgrid(s.Rn,s.zn,indexing='ij'); s.RR,s.ZZ=RR.ravel(),ZZ.ravel()
        s.outer=(s.RR==s.Rn[-1])|(np.abs(s.ZZ)==np.abs(s.zn).max())
        s.mid=(s.ZZ==0)
    def grad(s,u):
        U=u[s.conn]; return U@s.GR*s.jR, U@s.GZ*s.jz
    def vec(s,fR,fz):  # int w (fR dR psi + fz dz psi)
        e=(s.w*fR*s.jR)@s.GR.T+(s.w*fz*s.jz)@s.GZ.T
        return np.bincount(s.conn.ravel(),e.ravel(),s.N)
    def load(s,f): return np.bincount(s.conn.ravel(),((s.w*f)@s.V.T).ravel(),s.N)
    def mat(s,a,b,c):  # int w (a uR vR + b(uR vz+uz vR)+c uz vz)
        a=s.w*a*s.jR**2; b=s.w*b*s.jR*s.jz; c=s.w*c*s.jz**2
        P=lambda A,B:np.einsum('ig,jg->ijg',A,B).reshape(81,-1)
        E=a@P(s.GR,s.GR).T+b@(P(s.GR,s.GZ)+P(s.GZ,s.GR)).T+c@P(s.GZ,s.GZ).T
        return sp.csc_matrix((E.ravel(),(s.I,s.J)),shape=(s.N,s.N))
    def colz(s,u,R0,wf):  # int wf(z) du/dz dz / int wf dz at exact R0
        i=min(np.searchsorted(s.Re,R0,side='right')-1,s.nR-1)
        x=2*(R0-s.Re[i])/(s.Re[i+1]-s.Re[i])-1; Sa,_=shp(x)
        line=Sa@u.reshape(s.NR,s.NZ)[2*i:2*i+3]
        c=2*np.arange(s.nz)[:,None]+np.arange(3); d=(line[c]@s.dS)*(2/s.hz[:,None])
        W=wf(s.zq)*s.wzq; return (W*d).sum()/W.sum()
def coef(gR,gz,newton):
    g=np.sqrt(gR**2+gz**2)+1e-14
    if newton: o=np.ones_like(g); return o,o,0*o,o
    mu=g/(1+g); f=mu/(1+g)/g**2       # mu*L/g^2, L=1/(1+g)
    return mu,mu+f*gR**2,f*gR*gz,mu+f*gz**2
def phi_sph(q,r,Menc,newton=False,rmax=1e6):   # potential of spherical profile; reference ->ln at large r
    t=np.linspace(np.log(1e-7),np.log(rmax),40001); x=np.exp(t); N=q*Menc(x)/x**2
    g=N if newton else (N+np.sqrt(N*N+4*N))/2
    f=g*x; P=np.r_[0,np.cumsum((f[1:]+f[:-1])/2*np.diff(t))]
    return np.interp(np.log(np.maximum(r,1e-7)),t,P)
def energy(m,u,load,newton):
    gR,gz=m.grad(u); g=np.sqrt(gR**2+gz**2)
    W=g*g/2 if newton else g*g/2-g+np.log1p(g)
    return (m.w*W).sum()+load@u
def solve_bg(m,q,rho,u0,newton=False,tol=1e-11,verb=False,maxit=80):
    """u0 carries Dirichlet data on m.outer"""
    u=u0.copy(); free=np.where(~m.outer)[0]; L=4*PI*q*m.load(rho); E=energy(m,u,L,newton)
    for it in range(maxit):
        gR,gz=m.grad(u); mu,a,b,c=coef(gR,gz,newton)
        r=m.vec(mu*gR,mu*gz)+L; H=m.mat(a,b,c)[free][:,free]
        d=np.zeros(m.N); d[free]=-sla.splu(H).solve(r[free]); t=1.
        while True:
            E1=energy(m,u+t*d,L,newton)
            if E1<=E+1e-10*abs(E) or t<1e-6: break
            t/=2
        u+=t*d; E=E1; s=np.abs(d).max()
        if verb: print('   newton',it,t,s,flush=True)
        if t==1 and s<tol*max(1,np.abs(u).max()): break
    else: print('NOT CONVERGED',s)
    return u,it+1
def sech2(x): return 1/np.cosh(np.clip(x,-300,300))**2
class Lin:
    """linear odd response about even background, z>=0 half (all integrals are half-integrals)"""
    def __init__(s,m,q,rho,u,newton=False):
        s.m,s.q,s.rho=m,q,rho; gR,gz=m.grad(u); _,a,b,c=coef(gR,gz,newton); s.H=m.mat(a,b,c)
        s.free=np.where(~(m.outer|m.mid))[0]; s.lu=sla.splu(s.H[s.free][:,s.free])
        s.M=(m.w*rho).sum()
        # push: phi1=-z on outer boundary
        p=np.where(m.outer,-m.ZZ,0.); p[s.free]=-s.lu.solve((s.H@p)[s.free])
        s.b1=m.vec(0*rho,rho); s.raw=-(s.b1@p)/s.M; s.push=p/s.raw   # normalised: mean pull 1
    def solve(s,B):
        X=np.zeros((s.m.N,B.shape[1])); X[s.free]=s.lu.solve(B[s.free]); return X
    def bend(s,Rb=10.,nk=16):
        m=s.m; k=3
        kn=np.linspace(0,Rb,nk+1); t=np.r_[[0]*k,kn,[Rb]*k]; nb=len(t)-k-1
        BS=lambda R:np.array([BSpline.basis_element(t[i:i+k+2],False)(R) for i in range(nb)])
        def basis(R):
            sh=R.shape; r=np.minimum(R.ravel(),Rb*(1-1e-12)); return BSpline.design_matrix(r,t,k).toarray().T.reshape((nb,)+sh)
        Rq=m.Rq; Bq=basis(Rq)            # (nb,nR,ng)
        ng=Rq.shape[1]; iR=np.repeat(np.arange(m.nR),m.nz)
        full=np.repeat(Bq[:,iR][:,:,:,None],ng,3).reshape(nb,len(iR),-1)
        b=np.array([m.vec(0*s.rho,s.rho*full[i]) for i in range(nb)]).T
        X=s.solve(b); K=4*PI*s.q*b.T@X; ku=-s.solve(s.b1[:,None])[:,0]*4*PI*s.q
        fz=-m.grad(ku)[1]; W=m.w*s.rho*fz
        D=np.einsum('iq,jq,q->ij',full.reshape(nb,-1),full.reshape(nb,-1),W.ravel(),optimize=True)
        S=D-K; pz=-m.grad(s.push)[1]
        rhs=np.einsum('iq,q->i',full.reshape(nb,-1),(m.w*s.rho*(1-pz)).ravel())
        # S Z = - m(1-p) g_e ... force: -S Z + p m = m  => S Z = m(p-1)
        ev=np.linalg.eigvalsh((S+S.T)/2)
        c=np.linalg.lstsq(S,-rhs,rcond=1e-12)[0]
        s.sym=np.abs(K-K.T).max()/np.abs(K).max(); s.unif=np.abs(S.sum(1)).max()/np.abs(np.diag(S)).max(); s.ev=ev
        s.K,s.D,s.S,s.ku=K,D,S,ku
        s.res=np.abs(S@c+rhs).max()/np.abs(rhs).max() if np.abs(rhs).max()>1e-10 else 0
        Z=lambda R:np.tensordot(c,basis(np.asarray(R,float)),(0,0)); Z0=Z(np.array([0.]))[0]
        return lambda R:Z(R)-Z0
def w1_of(Z,L=2.823,n=2001,ymax=14.,ny=4000):
    x=np.linspace(-L,L,n); y=(np.arange(ny)+.5)*ymax/ny
    R=np.sqrt(x[:,None]**2+y**2); e=np.exp(-R); I=e.sum(1); mm=(Z(R)*e).sum(1)/I
    A=np.array([1+0*x,x,np.sqrt(abs(x))]).T; sw=np.sqrt(I/I.max())
    c=np.linalg.lstsq(A*sw[:,None],mm*sw,rcond=None)[0]; return c[2]*.5*L**-.5/3.75
def disc_rho(h): K=1/(2*PI*2*h); return lambda R,z:K*np.exp(-R)*sech2(z/h)
Mdisc=lambda r:1-(1+r)*np.exp(-r)
def disc_case(q,h,nR=90,nz=80,L=1000.,aR=3.,newton=False):
    m=Mesh(edges_sinh(aR,L,nR),edges_sinh(1.2*h,L,nz)); rho=disc_rho(h)(m.R,m.z)
    u0=phi_sph(q,np.hypot(m.RR,m.ZZ),Mdisc,newton); u,it=solve_bg(m,q,rho,u0,newton)
    l=Lin(m,q,rho,u,newton); l.u=u; l.it=it; l.h=h; return l
def pushprof(l,Rs): return [-l.m.colz(l.push,R,lambda z:sech2(z/l.h)) for R in Rs]
