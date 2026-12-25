"""STA1B question 3. Whole galaxy at rest; tilt form (my own).  Slices t = tau - pi(x,tau) in the fixed static metric:
lapse ripple n = -dpi/dtau, and only the push and lam theta^2 know of pi (gravity + matter are blind to the choice of slices).
16 pi G/c.. units: a0/c^2 per kpc = acc; forms below are times 4 pi G.
 V = (lam/(1+1.5 lam))/4 Int (lap pi)^2  +  [new] (acc^2/2) Int E D |grad_perp pi|^2
     [old] the lam->0 part of V (y-dependent) is left out: at lam=1e-3 it is 1e-9 of the first term.
 T new = max over p, div p=0:            Int [ acc E p_r n - (1/2)(p_r^2/D' + ... ) ]   (>=0, vanishes for l=0)
 T old = - min over p, div p = -P0 n' :  Int (1/2) p H p                                 (<=0)
 with H = diag(dE/dD, E/D) (energy W'' and W'/P), everything over 4 pi G.
omega^2 = V/T.  slowest = largest T/V."""
import sys, numpy as np, scipy.linalg as sl
from s2_halo import *
TO=c/KPC*YR           # 1/kpc -> 1/yr
xg,wg=np.polynomial.legendre.leggauss(4)
def forms(h,l,n,out=60,rfac=40.,rmin=1e-2,lam=1e-3,act='new'):
    r=h.grid(n,rmin=rmin); nin=len(r)-1; r=np.concatenate([r,np.geomspace(h.r0,rfac*h.r0,out+1)[1:]])
    N=len(r)-1; lo,hi=r[:-1],r[1:]; d=hi-lo; i=np.arange(N); LL=l*(l+1)
    q=0.5*(hi+lo)[:,None]+0.5*d[:,None]*xg; w=0.5*d[:,None]*wg; t=(q-lo[:,None])/d[:,None]; ph=[1-t,t]; dp=[-1/d,1/d]
    E,D,Dp=h.E(q),h.D(q),h.Dp(q)
    K=np.zeros((N+1,N+1)); M=np.zeros(N+1); S=np.zeros((N+1,N+1))
    for a in (0,1):
        np.add.at(M,i+a,(w*q*q*ph[a]).sum(1))
        for b in (0,1):
            np.add.at(K,(i+a,i+b),(w*(q*q*(dp[a]*dp[b])[:,None]+LL*ph[a]*ph[b])).sum(1))
            np.add.at(S,(i+a,i+b),(w*E*D*LL*ph[a]*ph[b]).sum(1))
    K[N,N]+=(l+1)*r[-1]
    f=lam/(1+1.5*lam)/4
    # V = C^T C, T = +- X^T X : signs hold by construction; omega^2 = 1/singular(X R^-1)^2 with C = QR
    B1=np.sqrt(2*f)*K/np.sqrt(M)[:,None]
    B2=np.zeros((N*len(xg),N+1)); ed=np.where(E>0,E*D,0)
    for g in range(len(xg)):
        for a in (0,1): B2[i+g*N,i+a]=h.acc*np.sqrt(w[:,g]*ed[:,g]*LL)*ph[a][:,g]
    m=nin; ii=np.arange(m); ins=slice(0,m); C=B1 if act=='old' else np.vstack([B1,B2])
    if act=='new':
        # flux stream function u: p_r = LL u/r^2, p_t = u'/r ; energy 1/2 Int r^2[E' p_r^2 + (E/D) LL p_t^2]; source acc E p_r n r^2
        if l==0: return r,np.zeros((1,N+1)),C,B2
        A=np.zeros((m+1,m+1)); B=np.zeros((m+1,N+1)); q_,w_,E_,D1,D_=q[ins],w[ins],np.maximum(E[ins],1e-12),Dp[ins],D[ins]
        for a in (0,1):
            for b in (0,1):
                np.add.at(A,(ii+a,ii+b),(w_*(LL**2/q_**2/D1*ph[a][ins]*ph[b][ins]+E_/D_*LL*(dp[a]*dp[b])[ins,None])).sum(1))
                np.add.at(B,(ii+a,ii+b),(w_*LL*E_*h.acc*ph[a][ins]*ph[b][ins]).sum(1))
        A=A[1:,1:]; B=B[1:]
    else:
        A=np.zeros((m+1,m+1)); B=np.zeros((m+1,N+1)); Kt=np.where(E>0,D/np.maximum(E,1e-300),0)
        for a in (0,1):
            for b in (0,1):
                np.add.at(A,(ii+a,ii+b),(w*(Dp*q*q*(dp[a]*dp[b])[:,None]+Kt*LL*ph[a]*ph[b]))[ins].sum(1))
                np.add.at(B,(ii+a,ii+b),(h.acc*w*q*q*D*ph[a]*dp[b][:,None])[ins].sum(1))
        se=slice(0 if l==0 else 1,m); A=A[se,se]; B=B[se]
    s=1/np.sqrt(np.diag(A)); L=np.linalg.cholesky(s[:,None]*A*s)
    X=sl.solve_triangular(L,s[:,None]*B,lower=True); return r,X,C,B2
def spectrum(h,l,n,**k):
    r,X,C,B2=forms(h,l,n,**k); st=1 if l else 0
    if k.get('lam',1)==0:                       # only the push restores: use the nodes inside r0
        nn=h.grid(n,rmin=1e-2).size-1; X=X[:,st:nn]; C=B2[:,st:nn]
    else: X=X[:,st:];C=C[:,st:]
    z=1/np.sqrt((C**2).sum(0)); R=np.linalg.qr(C*z,mode='r'); Y=sl.solve_triangular(R,(X*z).T,trans='T',lower=False)
    return np.linalg.svd(Y,compute_uv=False)**2,r
if __name__=='__main__':
    np.seterr(all='ignore'); foot=sys.argv[1]; h=Halo(FOOT[foot]); print(foot,f"r_e={h.re:.2f} r0={h.r0:.2f} kpc")
    print("OLD action, lam=1e-3 (T = -X^T X < 0): slowest rates, e-fold")
    for l in (0,1,2):
        for n in (100,200,300):
            e,_=spectrum(h,l,n,act='old'); g=1/np.sqrt(e[:3])*TO; print(f"  l={l} n={n}: rates/yr {g[0]:.4f} {g[1]:.4g} {g[2]:.4g}; e-fold {1/g[0]:.4f} yr")
    print("NEW action (T = +X^T X, V = C^T C): slowest ringing")
    for lam in (1e-3,1e-9,1e-12,1e-14,0.0):
        r,X,C,_=forms(h,0,100,lam=lam); print(f"  lam={lam:g} l=0: T identically 0; V rank {np.linalg.matrix_rank(C/np.maximum(np.sqrt((C**2).sum(0)),1e-300)) if lam else 0} of {C.shape[1]}: "+("no motion" if lam else "slices free, touch nothing"))
        for l in (1,2):
            for n in (100,200,300):
                e,_=spectrum(h,l,n,lam=lam); w=TO/np.sqrt(e[:3]); print(f"  lam={lam:g} l={l} n={n}: omega/yr {w[0]:.5g} {w[1]:.4g} {w[2]:.4g}; slowest period {2*np.pi/w[0]:.5g} yr")
