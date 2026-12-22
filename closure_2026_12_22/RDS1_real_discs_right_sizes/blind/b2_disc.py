"""Stiffness of a flattened exponential disc against ring lifts: Newton + linear response of the extra field.
Units G = M_b = R_d = 1.  Q2 finite elements on the (R, z>0) half plane.
usage: b2_disc.py out.npz mesh(1|2|..) nodes(1|2) [far]"""
import sys,numpy as np,scipy.sparse as sp,time
from scipy.sparse.linalg import splu
h=0.2; RMAX=12.
def ring_nodes(k):
    e=np.concatenate([np.arange(0,2,.25),np.arange(2,6,.5),np.arange(6,RMAX+.1,1.)])
    for _ in range(k-1): e=np.sort(np.concatenate([e,.5*(e[1:]+e[:-1])]))
    return e
def grade(e,d,far,g):
    e=list(e)
    while e[-1]<far: d*=g; e.append(e[-1]+d)
    return np.array(e)
def refine(e,k):
    return np.unique(np.concatenate([e[:-1]+(e[1:]-e[:-1])*j/k for j in range(k)]+[e[-1:]]))
def edges(mesh,far):
    r=grade(np.concatenate([[0,.125],np.arange(.25,6,.25),np.arange(6,RMAX+.1,.5)]),.5,far,1.35)
    z=grade(np.array([0,.05,.1,.15,.2,.3,.4,.5,.65,.8,1.,1.25]),.25,far,1.35)
    return refine(r,mesh),refine(z,mesh)
def q2(e,ng=4):
    """1-D quadratic elements: quadrature points, weights, sparse value and derivative operators."""
    t,w=np.polynomial.legendre.leggauss(ng); t=(t+1)/2; w=w/2; n=len(e)-1; H=np.diff(e)
    N=np.array([(1-t)*(1-2*t),4*t*(1-t),t*(2*t-1)]); D=np.array([4*t-3,4-8*t,4*t-1])
    x=(e[:-1,None]+H[:,None]*t).ravel(); ww=(H[:,None]*w).ravel()
    I=np.repeat(np.arange(n*ng),3); J=(2*np.arange(n)[:,None,None]+np.arange(3)[None,None,:]+np.zeros((1,ng,1),int)).ravel()
    V=np.broadcast_to(N.T[None],(n,ng,3)).ravel(); G=(D.T[None]/H[:,None,None]).ravel()
    S=(n*ng,2*n+1); xn=np.empty(2*n+1); xn[::2]=e; xn[1::2]=.5*(e[1:]+e[:-1])
    return x,ww,sp.csr_matrix((V,(I,J)),S),sp.csr_matrix((G,(I,J)),S),xn
def W(y): return np.sqrt(.25+1/y)-.5
def Wp(y): return -1/(2*y*y*np.sqrt(.25+1/y))
def hats(Rn,R):
    B=np.array([np.interp(R,Rn,np.eye(len(Rn))[i],right=0.) for i in range(len(Rn))]); return B
class Disc:
    def __init__(s,mesh,nk,far=300.):
        er,ez=edges(mesh,far); R,wR,NR,DR,Rn=q2(er); z,wz,NZ,DZ,zn=q2(ez)
        s.GR=sp.kron(DR,NZ,'csr'); s.GZ=sp.kron(NR,DZ,'csr'); s.N=sp.kron(NR,NZ,'csr')
        s.w=(2*np.pi*R*wR)[:,None]*wz[None]; s.w=s.w.ravel()
        A=(s.GR.T@sp.diags(s.w)@s.GR+s.GZ.T@sp.diags(s.w)@s.GZ).tocsc()
        nR,nz=len(Rn),len(zn); r=np.hypot(Rn[:,None],zn[None]).ravel()
        id_=np.arange(nR*nz).reshape(nR,nz); outer=np.zeros((nR,nz),bool); outer[-1]=1; outer[:,-1]=1
        odd=outer.copy(); odd[:,0]=1
        s.fe=np.where(~outer.ravel())[0]; s.fo=np.where(~odd.ravel())[0]; ob=np.where(outer.ravel())[0]
        s.Ao=splu(A[s.fo][:,s.fo]); Ae=splu(A[s.fe][:,s.fe]); s.An=splu(A[1:,1:].tocsc())
        S=np.exp(-R)*(R<RMAX)/(2*np.pi); t=np.tanh(z/h); c2=1-t*t
        rho=np.outer(S,c2/(2*h)); rz=np.outer(S,-2*t*c2/h/(2*h)); rzz=np.outer(S,(-2*c2*c2+4*t*t*c2)/h**2/(2*h))
        s.mass=2*(s.w*rho.ravel()).sum()
        s.Rn=ring_nodes(nk); B=hats(s.Rn,R); s.nb=len(B)
        b=-4*np.pi*(s.N.T@(s.w*rho.ravel()))
        p=np.zeros(nR*nz); p[ob]=-s.mass/r[ob]; p[s.fe]=Ae.solve(b[s.fe]-(A[s.fe][:,ob]@p[ob])); s.p0=p
        s.M=np.stack([s.N.T@(s.w*(-(Bi[:,None]*rz)).ravel()) for Bi in B],1)
        # tensor used for second-order part: integral B_i B_j rho_zz phi (2 x half space)
        s.B=B; s.rzz=rzz.ravel(); s.shape=(len(R),len(z))
        s.dp=np.zeros((nR*nz,s.nb)); s.dp[s.fo]=s.Ao.solve(-4*np.pi*s.M[s.fo])
        s.gm=2*(2*np.pi*R*wR*S)  # not normalised in z: half-space z integral of c2/2h is 1/2
        s.mring=B@(2*np.pi*R*wR*S)
        s.KN1=2*s.M.T@s.dp; s.KN2=s.second(p)
    def second(s,p):
        f=2*(s.w*s.rzz*(s.N@p)).reshape(s.shape).sum(1); return (s.B*f)@s.B.T
    def extra(s,eta):
        gR,gz=s.GR@s.p0,s.GZ@s.p0; g=np.hypot(gR,gz)+1e-300; y=eta*g; w,wp=W(y),Wp(y)
        b=s.GR.T@(s.w*w*gR)+s.GZ.T@(s.w*w*gz); pe=np.zeros(len(b)); pe[1:]=s.An.solve(b[1:])
        hR,hz=s.GR@s.dp,s.GZ@s.dp; dot=(gR[:,None]*hR+gz[:,None]*hz)*(wp*y/g**2)[:,None]
        v=s.GR.T@(s.w[:,None]*(w[:,None]*hR+dot*gR[:,None]))+s.GZ.T@(s.w[:,None]*(w[:,None]*hz+dot*gz[:,None]))
        de=np.zeros_like(v); de[s.fo]=s.Ao.solve(v[s.fo])
        return 2*s.M.T@de, s.second(pe), pe
def table(out,mesh,nk,far,etas):
    t=time.time(); d=Disc(mesh,nk,far); one=np.ones(d.nb)
    print('unknowns',d.N.shape[1],'mass',d.mass,'rings',d.nb,'%.1fs'%(time.time()-t),flush=True)
    KN=d.KN1+d.KN2
    print('Newton: shift cost / parts, by ring (max):',np.abs(KN@one).max()/np.abs(d.KN2@one).max(),'sum',one@KN@one/(one@d.KN2@one),'asym',np.abs(KN-KN.T).max()/np.abs(KN).max())
    KE=[]
    for e in etas:
        a,b,_=d.extra(e); K=a+b; KE.append(K)
        print('eta %8.4f shift cost, worst ring %.1e all %.1e asym %.1e min eig %.3g %.0fs'%(e,np.abs(K@one).max()/np.abs(b@one).max(),one@K@one/(one@b@one),np.abs(K-K.T).max()/np.abs(K).max(),np.linalg.eigvalsh((K+K.T)/2)[0],time.time()-t),flush=True)
    np.savez(out,etas=etas,KN=KN,KE=np.array(KE),Rn=d.Rn,m=d.mring)
if __name__=='__main__':
    out,mesh,nk=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); far=float(sys.argv[4]) if len(sys.argv)>4 else 300.
    etas=np.array([.1,1.,10.]) if len(sys.argv)>5 else 10**np.arange(-3,2.76,.25)
    table(out,mesh,nk,far,etas)
