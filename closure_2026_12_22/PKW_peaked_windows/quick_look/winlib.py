import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
import sys,math,numpy as np
REPO=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","..",".."))
sys.path[:0]=[REPO+"/closure_2026_11_06/QX8_sparc_exact_field",REPO+"/closure_2026_12_07/SPD1_sparc_primary_distances"]
import qx8 as Q8
A=Q8.A; FOOT={"canonical":9.3603e-11,"alt":1.1312e-10}; NODES=Q8.NODES
def H(u):
    u=np.maximum(u,1e-30); q=np.sqrt(u+16); s=np.sqrt(u); return .5+q/(2*s)-4/(s*q)-16/(s*q**3)
class Src:
    """annuli (r,m) of a thin disc and shells (r,m) of a sphere -> tables of mass inside a ball"""
    def __init__(s,rmin,rmax,n=150):
        s.lx=np.linspace(math.log(rmin),math.log(rmax),n); s.x=np.exp(s.lx); s.n=n; s.d=s.lx[1]-s.lx[0]
    def disc(s,r,m):
        X=s.x[:,None,None]; a=s.x[None,:,None]; r=r[None,None,:]
        c=np.clip((r*r+X*X-a*a)/(2*r*X),-1,1); return (np.arccos(c)/math.pi*m).sum(-1)      # (rho, a)
    def ball(s,r,m):
        X=s.x[:,None,None]; a=s.x[None,:,None]; r=r[None,None,:]
        return (np.clip((a*a-(r-X)**2)/(4*r*X),0,1)*m).sum(-1)
    def look(s,T,x,a):
        i=np.clip((np.log(np.maximum(x,s.x[0]))-s.lx[0])/s.d,0,s.n-1.0001); j=np.clip((np.log(np.maximum(a,s.x[0]))-s.lx[0])/s.d,0,s.n-1.0001)
        i0=i.astype(int); j0=j.astype(int); fi=i-i0; fj=j-j0; f=np.where(a<s.x[0],(a/s.x[0])**2,1.)
        return f*((1-fi)*((1-fj)*T[i0,j0]+fj*T[i0,j0+1])+fi*((1-fj)*T[i0+1,j0]+fj*T[i0+1,j0+1]))
class Quad:
    def __init__(s,nR=90,nt=14,nf=40,lo=.03,hi=400.):
        t,wt=np.polynomial.legendre.leggauss(nt); s.cz=(t+1)/2; wz=wt/2
        f,wf=np.polynomial.legendre.leggauss(nf); s.f=(f+1)/2*math.pi; wf=wf/2*math.pi
        lR,wR=np.linspace(math.log(lo),math.log(hi),nR,retstep=True); s.R=np.exp(lR); s.wR=np.full(nR,wR); s.wR[[0,-1]]/=2
        sz=np.sqrt(1-s.cz**2); s.nx=sz[:,None]*np.cos(s.f)[None,:]; s.ny=sz[:,None]*np.sin(s.f)[None,:]; s.sz=sz; s.w=4*wz[:,None]*wf[None,:]
    def geom(s,r0):
        R=r0*s.R[:,None,None]; x=r0+R*s.nx; rho=np.sqrt(x*x+(R*s.ny)**2); a=R*s.sz[None,:,None]*np.ones_like(rho); c=np.sqrt(rho**2+(R*s.cz[None,:,None])**2)
        return R*np.ones_like(rho),rho,a,c
    def pull(s,r0,R,WM):          # inward pull; WM on the grid; dR = R dlnR
        return -np.einsum('i,ijk,jk,jk->',s.wR*s.R*r0,R*R*WM,s.nx,s.w)
def wm(M,R,a0): return A.G*M/(math.pi*R**5)*(H(A.G*M/(a0*R*R))-1.)
def wn(M,R): return A.G*M/(math.pi*R**5)
