"""Round-body quadratic forms, leading order in the depth of the potential (corrections of relative size 1e-6).
Everything is written with u = lap(alpha) or lap(pi) on cells and the exact Green function, so signs are signs of matrices.
  push form   Q[alpha] = c_a Int |grad alpha|^2 - J[alpha],
              J = max over eta of -( 2 Int [D' eta_r^2 + (D/E) l(l+1)/r^2 eta^2] + 4 a0 Int D alpha_r eta )
  least c_a(l)  = max J / Int |grad alpha|^2
  tilt form   lam Int (lap pi)^2 - Int [ 2 a0^2 D E pi_r^2 - 2 a0 (r^2 D)'/r^2 y |grad pi|^2 ]   (a0 in 1/kpc, y/c^2)
  least lam(l) = max of the second over Int (lap pi)^2
  growth        Gam^2 = lam/(1+1.5 lam) / nu ,  nu = eigenvalues of (J - c_a Int|grad|^2) against Int (lap alpha)^2 ; slowest = largest nu"""
import numpy as np, scipy.linalg as sl
from halo import *
xg,wg=np.polynomial.legendre.leggauss(4)
class Modes:
    def __init__(s,h,l,n=300,out=0,rfac=60.0,rmin=1e-3):
        s.h=h; s.l=l
        r=h.grid(n,rmin=rmin); s.nin=len(r)-1
        if out: r=np.concatenate([r,np.geomspace(h.r0,rfac*h.r0,out+1)[1:]])
        s.r=r; lo,hi=r[:-1],r[1:]; nc=len(lo); s.nc=nc
        q=(0.5*(hi+lo)[:,None]+0.5*(hi-lo)[:,None]*xg[None,:]); w=0.5*(hi-lo)[:,None]*wg[None,:]
        s.q=q.ravel(); s.w=w.ravel(); s.cell=np.repeat(np.arange(nc),len(xg)); 
        E=h.E(s.q); D=h.D(s.q); Dp=h.Dp(s.q)
        s.E,s.D,s.Dp=E,D,Dp
        s.vol=(hi**3-lo**3)/3                         # Int r^2 over a cell
        # Green: f_r and f at quadrature points from cell-constant u
        l_=l; R=s.q
        def I1(a,b): return (b**(l_+3)-a**(l_+3))/(l_+3)       # Int s^{l+2}
        def I2(a,b):                                           # Int s^{1-l}
            return np.log(b/np.maximum(a,1e-300)) if l_==2 else (b**(2-l_)-a**(2-l_))/(2-l_)
        inn=np.zeros((len(R),nc)); ou=np.zeros((len(R),nc))
        full=I1(lo,hi); 
        with np.errstate(divide='ignore',invalid='ignore'):
            for j in range(nc):
                m=R>=hi[j]; inn[m,j]=full[j]
                k=(R>lo[j])&(R<hi[j]); inn[k,j]=I1(lo[j],R[k]); ou[k,j]=I2(R[k],hi[j])
                p=R<=lo[j]; 
                if p.any(): ou[p,j]=I2(lo[j],hi[j])
        s.f=-(R[:,None]**(-l-1)*inn+R[:,None]**l*ou)/(2*l+1)
        s.fr=-(-(l+1)*R[:,None]**(-l-2)*inn+(l*R[:,None]**(l-1)*ou if l>0 else 0))/(2*l+1)
        if l>=1 and not out:   # one more unknown: the best source outside r0, u = A s^{-1-l}: Int s^{1-l}u = A r0^{1-2l}/(2l-1); cost A^2 * same
            I=h.r0**(1-2*l)/(2*l-1)
            s.f=np.column_stack([s.f,-R**l*I/(2*l+1)]); s.fr=np.column_stack([s.fr,-l*R**(l-1)*I/(2*l+1)])
            s.vol=np.append(s.vol,I)
        s.M2=s.vol
    def J(s):
        h=s.h;l=s.l;n=s.nin; r=s.r[:n+1]; ins=s.cell<n
        q,w,ce=s.q[ins],s.w[ins],s.cell[ins]; dr=np.diff(r)[ce]; t=(q-r[ce])/dr
        E,D,Dp=s.E[ins],s.D[ins],s.Dp[ins]
        ph=[1-t,t]; dp=[-1/dr,1/dr]
        K=np.zeros((n+1,n+1)); 
        Kt=np.where(E>0,D/np.maximum(E,1e-300),0)*l*(l+1)
        for a in (0,1):
            for b in (0,1):
                np.add.at(K,(ce+a,ce+b),2*w*(Dp*q*q*dp[a]*dp[b]+Kt*ph[a]*ph[b]))
        B=np.zeros((n+1,s.fr.shape[1]))
        for a in (0,1): np.add.at(B,ce+a,(4*h.acc*w*q*q*D*ph[a])[:,None]*s.fr[ins])
        sl_=slice(0,n) if l==0 else slice(1,n)
        K=K[sl_,sl_]; B=B[sl_]
        L=np.linalg.cholesky(K); X=sl.solve_triangular(L,B,lower=True); s.X=X/2     # min of eta K eta + eta B -> -(1/4) B K^-1 B
        return s.X.T@s.X
    def M1(s,form=True):
        """Int |grad f|^2 over all space = -Int f u (cells), exact outside tail included"""
        W=s.w*s.q**2
        nc=s.nc; A=np.zeros((s.f.shape[1],)*2)
        P=np.zeros((s.f.shape[1],s.f.shape[1])); np.add.at(P,s.cell,-(W[:,None]*s.f))
        if s.f.shape[1]>nc: raise ValueError('use out>0')
        return 0.5*(P+P.T)
def least_ca_nodes(h,l,n=400,rmin=1e-3):
    """least c_a with alpha itself on nodes (tridiagonal forms), outside r0 the harmonic tail"""
    r=h.grid(n,rmin=rmin); N=len(r)-1; lo,hi=r[:-1],r[1:]
    q=0.5*(hi+lo)[:,None]+0.5*(hi-lo)[:,None]*xg; w=0.5*(hi-lo)[:,None]*wg; t=(q-lo[:,None])/(hi-lo)[:,None]; d=1/(hi-lo)
    E,D,Dp=h.E(q),h.D(q),h.Dp(q); LL=l*(l+1)
    K=np.zeros((N+1,N+1)); M=K.copy(); C=K.copy(); ph=[1-t,t]; dp=[-d,d]; i=np.arange(N)
    Kt=np.where(E>0,D/np.maximum(E,1e-300),0)*LL
    for a in (0,1):
        for b in (0,1):
            np.add.at(K,(i+a,i+b),2*(w*(Dp*q*q*(dp[a]*dp[b])[:,None]+Kt*ph[a]*ph[b])).sum(1))
            np.add.at(M,(i+a,i+b),(w*(q*q*(dp[a]*dp[b])[:,None]+LL*ph[a]*ph[b])).sum(1))
            np.add.at(C,(i+a,i+b),4*h.acc*(w*q*q*D*ph[a]*dp[b][:,None]).sum(1))
    if l: M[N,N]+=(l+1)*r[-1]
    se=slice(0 if l==0 else 1,N); sa=slice(0,N) if l==0 else slice(1,N+1)   # l=0: a constant alpha is no ripple
    K=K[se,se]; C=C[se,sa]; M=M[sa,sa]
    X=sl.solve_triangular(np.linalg.cholesky(K),C,lower=True)/2
    Lm=np.linalg.cholesky(M); Y=sl.solve_triangular(Lm,X.T,lower=True)
    sv=np.linalg.svd(Y,compute_uv=False); return sv**2, r
