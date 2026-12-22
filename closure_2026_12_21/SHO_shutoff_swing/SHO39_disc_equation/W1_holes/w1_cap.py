"""W1: the adopted static action with one inequality: the extra density it may create has a ceiling, laplace(Phi) - 4 pi G rho <= 4 pi G rho_w.
Energy = AQUAL's (convex) on a convex set, so the static solution is unique. Field equation: div(mu grad Phi) = 4 pi G rho + laplace(p), p >= 0, p = 0 where the ceiling is not reached.
Outside the capped region of a round body the round law is exact. Solver: fixed point in mu, active set for the ceiling. python3 w1_cap.py = checks and ideal discs"""
import time,numpy as np, w1_lib as W, s39_ideal as I, scipy.sparse as sp, scipy.sparse.linalg as sl
S=W.S; G=W.G; A0=I.A0; RC0=126.                      # Msun/kpc^3, only a unit for printing
def capped(g,M,a0,rw,P=None,lam=None,maxit=60,tol=2e-4,info=False):
    """rw in Msun/kpc^3"""
    if not hasattr(g,"L1"):
        g.L1=g.op(np.ones((g.nr,g.nt)),np.ones((g.nr,g.nt-1))).tocsr(); g.v1=W.vol(g).ravel()
    L,v=g.L1,g.v1; b=4*np.pi*G*M.ravel(); top=b+4*np.pi*G*rw*v; mu=S.mu_s; N=g.N
    P=(g.qumond(M,a0) if P is None else P).ravel(); lam=np.zeros(N) if lam is None else lam; act=(L@P>top)|(lam>0)
    for it in range(maxit):
        a,c=g.grads(P.reshape(M.shape)); A=g.op(np.maximum(mu(a/a0),1e-9),np.maximum(mu(c/a0),1e-9)); k=np.flatnonzero(act); lam=np.zeros(N)
        if len(k):
            La=sp.diags(1/v[k])@L[k]; x=sl.spsolve(sp.bmat([[A,-La.T],[La,None]],format="csc"),np.concatenate([b,top[k]/v[k]])); q=x[:N]; lam[k]=x[N:]
        else: q=sl.spsolve(A,b)
        ex=(L@q-top)/v; new=((lam>0)&act)|((ex>1e-6*4*np.pi*G*rw)&~act)
        dq=np.diff(q.reshape(M.shape),axis=0); d=abs(dq-np.diff(P.reshape(M.shape),axis=0)).max()/abs(dq).max(); ch=int((new!=act).sum()); P=P+(2/3 if it>1 else 1)*(q-P); act=new
        if d<tol and ch<=max(2,.002*N): break
    return (P.reshape(M.shape),lam,it,d,ch,int(act.sum())) if info else P.reshape(M.shape)
def shape(y0,rw,nr=160,nt=48,hz=.1,Rd=3.):
    M=y0*A0*Rd**2/G; g,m=I.disc("exp",Rd,hz*Rd,M,nr=nr,nt=nt); R=I.RR*Rd; gN=g.gplane(g.newton(m),R); t=time.time()
    P,l,it,d,ch,na=capped(g,m,A0,rw,info=True); f=g.gplane(P,R); D=.5*np.log(np.maximum(f,1e-9)/(S.nu_s(gN/A0)*gN))
    print(f"exp {y0:<5g} rho_w {rw/RC0:.2g} {nr}x{nt} "+" ".join(f"{q:+.3f}" for q in D)+f" | it {it} d {d:.0e} changes {ch} capped {na} {time.time()-t:.1f}s",flush=True)
if __name__=="__main__":
    M=1e10; b=.5; g=S.Grid(.05,1500,160,48); m=g.mass(lambda R,z:3*M/4/np.pi/b**3*(1+(R*R+z*z)/b**2)**-2.5); r=np.array([.5,1,2,3,5,10,30,100]); gN=g.gplane(g.newton(m),r); rw=3e5*RC0
    P,l,it,d,ch,na=capped(g,m,A0,rw,info=True); x=g.gplane(P,r)-gN; e=(S.nu_s(gN/A0)-1)*gN
    print("round ball, extra pull over the law's:",np.round(x/e,3)); print("   expected min(1, 4 pi G rho_w r/3 / law):",np.round(np.minimum(1,4*np.pi/3*G*rw*r/e),3),"it",it,ch)
    print(" "*30+" ".join(f"{q:6.2f}" for q in I.RR)+"   (rho_w in units of 126 Msun/kpc^3)")
    for y0 in (.03,.3,3.):
        for w in (1e6,3e5,1e5): shape(y0,w*RC0)
    shape(.3,3e5*RC0,100,32); shape(.3,3e5*RC0,240,72)
