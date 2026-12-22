"""SHO39 E3: quasi-linear laws that read a smoothed field. phi = Newton's potential; psi = K phi; extra potential = lap^-1 K^T div[(nu(|grad psi|/a0)-1) grad psi] (+ the terms from varying a field-dependent length).
All are discrete gradients of one functional H[phi] = (a0^2/8 pi G) int Q(|grad K phi|^2/a0^2), so they follow from SFA1's action. l in kpc."""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); LANE=os.path.join(HERE,".."); sys.path[:0]=[LANE,os.path.join(LANE,"..","SHO23_disc_field_kappa")]
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl, sho23_solver as S
nu1=lambda y:-.5+np.sqrt(.25+1/np.maximum(y,1e-300))
def vol(g):
    if not hasattr(g,"V"): g.V=g.mass(lambda R,z:np.ones(np.broadcast(R,z).shape)).ravel(); g.L=g.op(np.ones((g.nr,g.nt)),np.ones((g.nr,g.nt-1))); g.K={}
    return g.V
def helm(g,l,n=1):
    """volume-weighted function f -> (1 - l^2 lap / n)^-n f, self-adjoint; f and result are cell values"""
    V=vol(g); k=(round(float(l),9),n)
    if k not in g.K: g.K[k]=sl.splu(sp.csc_matrix(sp.diags(V)-l*l/n*g.L))
    lu=g.K[k]
    def f(x):
        for _ in range(n): x=lu.solve(V*x)
        return x
    return f
def law(g,psi,a0,cut=None):
    """cell density of the extra source, div[(nu-1) grad psi]"""
    a,c=g.grads(psi.reshape(g.nr,g.nt)); return (g.op(nu1(a/a0),nu1(c/a0))@psi)/vol(g)
def inv(g,s): g.newton(np.zeros((g.nr,g.nt))) if g.lu is None else None; return g.lu.solve(vol(g)*s)
def fixed(l,n=1,read=True,resp=True,a=0.):
    """a: value of the symbol at short waves (0 = plain smoothing, >1 = bounded sharpening): K = a + (1-a) H"""
    def eq(g,M,a0):
        P=g.newton(M).ravel(); H=helm(g,l,n) if l>0 else (lambda x:x); K=lambda x:a*x+(1-a)*H(x); s=law(g,K(P) if read else P,a0); return (P+inv(g,K(s) if resp else s)).reshape(g.nr,g.nt)
    return eq
# ---- lengths supplied by the field: psi - l^2 lap psi = phi, imposed by a multiplier; harmonic phi is left alone
def diffs(g):
    """sparse cell operators: gradient (r, theta) and the four tide components of an axisymmetric, plane-symmetric field"""
    if hasattr(g,"D"): return g.D
    nr,nt=g.nr,g.nt; r=g.rc; x=g.xc; t=g.tc; I=sp.identity
    def d1(q,lo,hi):                       # three-point derivative on a non-uniform mesh; lo/hi: even mirror at the ends, or one-sided
        n=len(q); D=sp.lil_matrix((n,n)); D2=sp.lil_matrix((n,n))
        for i in range(n):
            if 0<i<n-1: a,b=q[i]-q[i-1],q[i+1]-q[i]; j=(i-1,i,i+1)
            elif i==0:
                if lo is None: D[0,0]=-1/(q[1]-q[0]); D[0,1]=1/(q[1]-q[0]); continue
                a,b=2*(q[0]-lo),q[1]-q[0]; j=(0,0,1)
            else:
                if hi is None: D[i,i]=1/(q[i]-q[i-1]); D[i,i-1]=-1/(q[i]-q[i-1]); continue
                a,b=q[i]-q[i-1],2*(hi-q[i]); j=(i-1,i,i)
            for k,w,v in zip(j,(-b/a/(a+b),(b-a)/a/b,a/b/(a+b)),(2/a/(a+b),-2/a/b,2/b/(a+b))): D[i,k]+=w; D2[i,k]+=v
        return sp.csr_matrix(D),sp.csr_matrix(D2)
    X,X2=d1(x,None,None); T,T2=d1(t,0.,np.pi/2); X=sp.kron(X,I(nt)); X2=sp.kron(X2,I(nt)); T=sp.kron(I(nr),T); T2=sp.kron(I(nr),T2); ir=sp.diags(np.repeat(1/r,nt)); cot=sp.diags(np.tile(1/np.tan(t),nr)); i2=ir@ir
    g.D=dict(gr=ir@X,gt=ir@T,rr=i2@(X2-X),tt=i2@(T2+X),pp=i2@(X+cot@T),rt=i2@(X@T-T)); g.D={k:sp.csr_matrix(v) for k,v in g.D.items()}; return g.D
def size(g,P):
    D=diffs(g); G=[D["gr"]@P,D["gt"]@P]; t=[D[k]@P for k in ("rr","tt","pp","rt")]; w=(1,1,1,2); gg=np.sqrt(G[0]**2+G[1]**2)+1e-30; tt=np.sqrt(sum(a*q*q for a,q in zip(w,t)))+1e-30; return D,G,gg,t,w,tt
def length(kind,c,g,P,a0):
    """l^2 on cells and its transposed derivative v -> (d l^2/d phi)^T v. Point mass: kinds pot, grad, mix give l = c r, rM gives l = c sqrt(GM/a0); low: l = c kpc switched on below a0"""
    D,G,gg,t,w,tt=size(g,P); a=np.abs(P); sg=np.sign(P); s6=np.sqrt(6)
    dg=lambda v:sum(D[k].T@(v*q/gg) for k,q in zip(("gr","gt"),G)); dt=lambda v:sum(D[k].T@(v*z*q/tt) for k,z,q in zip(("rr","tt","pp","rt"),w,t))
    if kind=="pot": L=c*c*s6*a/tt; return L,lambda v:v*L/a*sg-dt(v*L/tt)
    if kind=="grad": L=c*c*6*gg**2/tt**2; return L,lambda v:2*dg(v*L/gg)-2*dt(v*L/tt)
    if kind=="mix": L=c*c*(a/gg)**2; return L,lambda v:2*v*L/a*sg-2*dg(v*L/gg)
    if kind=="rM": L=c*c*a**2/gg/a0; return L,lambda v:2*v*L/a*sg-dg(v*L/gg)
    if kind=="low": y=gg/a0; L=c*c/(1+y*y); return L,lambda v:dg(v*(-2*c*c*y/a0/(1+y*y)**2))
def local(kind,c,vary=True):
    def eq(g,M,a0):
        V=vol(g); P=g.newton(M).ravel(); L,J=length(kind,c,g,P,a0); A=sp.csc_matrix(sp.diags(V)-sp.diags(L)@g.L); lu=sl.splu(A); psi=lu.solve(V*P); s=V*law(g,psi,a0); lam=lu.solve(s,trans="T"); src=V*lam
        if vary: src=src+J(lam*(g.L@psi))
        g.newton(M); return (P+g.lu.solve(src)).reshape(g.nr,g.nt)
    return eq
