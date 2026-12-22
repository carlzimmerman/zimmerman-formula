"""W1 library: field equations of the holes. Every equation is a function eq(grid, M, a0) -> potential on the grid (or dict(pull=...) at the radii eq.R). Units as SHO23's solver: kpc, km/s, Msun."""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); L=os.path.join(H,".."); sys.path[:0]=[L,os.path.join(L,"..","SHO23_disc_field_kappa")]
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl, sho23_solver as S
G=S.G; Gn=lambda y:y/2+np.sqrt(y*y/4+y); Gi=lambda x:x*x/(1+x); nu=S.nu_s          # law y -> x and back
def comps(g,P):
    """in-plane-type components (g_r, g_theta) on radial faces and on angular faces, as SHO23's grads but signed"""
    d=np.empty((g.nr,g.nt)); d[:-1]=np.diff(P,axis=0)/g.dx; d[-1]=-2*P[-1]/g.dx; fr=d/g.rf[1:,None]; ft=np.diff(P,axis=1)/g.dtc/g.rc[:,None]
    T=np.zeros((g.nr,g.nt+1)); T[:,1:-1]=ft; tc=(T[:,1:]+T[:,:-1])/2; tr=np.empty_like(tc); tr[:-1]=(tc[:-1]+tc[1:])/2; tr[-1]=tc[-1]
    F=np.zeros((g.nr+1,g.nt)); F[1:]=fr; rc=(F[1:]+F[:-1])/2; rt=(rc[:,1:]+rc[:,:-1])/2; return fr,tr,rt,ft
def flux(g,P,wr,wt,src=0):
    """solve laplace(Phi) = div(w grad P) + src (src = cell integrals)"""
    return g.lu.solve(g.op(wr,wt)@P.ravel()+np.ravel(src)).reshape(P.shape)
def vol(g): return g.w.sum((2,3))
# 1 sequences of the law: Phi_1 from f1 acting on Newton, Phi_2 from f2 acting on grad Phi_1, f2(f1(y)) = law
def _half():
    y=np.geomspace(1e-9,1e7,6001); z=y.copy(); n=3000
    for _ in range(n): z=Gn(z)
    A=z+np.log(z)+.5; w=z+.5
    for _ in range(50): w=A-np.log(w)
    for _ in range(n): w=Gi(w)
    return np.log(y),np.log(w)
_h=None
def half(y):
    global _h
    if _h is None: _h=_half()
    l=np.log(np.maximum(y,1e-300)); return np.exp(np.interp(l,*_h)+np.where(l<_h[0][0],(l-_h[0][0])/np.sqrt(2),0)+np.where(l>_h[0][-1],l-_h[0][-1],0))
def seq(*fs):
    def eq(g,M,a0):
        P=g.newton(M)
        for f in fs: a,c=g.grads(P); a,c=np.maximum(a/a0,1e-12),np.maximum(c/a0,1e-12); P=flux(g,P,f(a)/a,f(c)/c)
        return P
    return eq
# 2 the law reads only the pull across a preferred axis (the spin axis of the matter flow)
def axis(k=1.):
    def eq(g,M,a0):
        P=g.newton(M); fr,tr,rt,ft=comps(g,P); t,tf=g.tc,g.tf[1:-1]; z1=fr*np.cos(t)-tr*np.sin(t); z2=rt*np.cos(tf)-ft*np.sin(tf); y1=np.sqrt(np.maximum(fr**2+tr**2-k*z1**2,1e-24*a0**2))/a0; y2=np.sqrt(np.maximum(rt**2+ft**2-k*z2**2,1e-24*a0**2))/a0
        return flux(g,P,nu(np.maximum(y1,1e-9)),nu(np.maximum(y2,1e-9)))
    return eq
# 3 memory: the extra field still belongs to an earlier, smaller disc (length s times today's, mass f times today's)
def past(s,f,base="aqual"):
    def eq(g,M,a0):
        k=np.log(1/s)/g.dx; i=int(np.floor(k)); u=k-i; m=np.zeros_like(M); m[:g.nr-i]+=(1-u)*M[i:]; m[:g.nr-i-1]+=u*M[i+1:]; m[0]+=M[:i].sum(0)+u*M[i]; m*=f; P=g.newton(M)
        X=(g.aqual(m,a0)[0] if base=="aqual" else g.qumond(m,a0))-g.newton(m); return P+X
    return eq
# 4 extra field with a screening length lam (kpc) and strength al on top of the action's field; osc: oscillating instead of decaying
def yuk(al,lam,base="aqual"):
    def eq(g,M,a0):
        A=(g.op(np.ones((g.nr,g.nt)),np.ones((g.nr,g.nt-1)))+sp.diags(-vol(g).ravel()/lam**2)).tocsc() if False else None
        O=g.op(np.ones((g.nr,g.nt)),np.ones((g.nr,g.nt-1))); s=np.sign(O.diagonal()[0]); X=sl.spsolve((O+s*sp.diags(vol(g).ravel()/lam**2)).tocsc(),4*np.pi*G*M.ravel()).reshape(M.shape)
        return (g.aqual(M,a0)[0] if base=="aqual" else g.qumond(M,a0))+al*X
    return eq
# 5 a0 that follows the depth of Newton's potential: a0(phi) = a0 (|phi|/P0)^p, quasi-linear, with the source term the action demands
def depth(p,P0=150.**2):
    def eq(g,M,a0):
        P=g.newton(M); a,c=g.grads(P); f=np.maximum(abs(P),1e-9*P0); fr=f.copy(); fr[:-1]=(f[1:]+f[:-1])/2; ft=(f[:,1:]+f[:,:-1])/2; A=lambda q:a0*(q/P0)**p; y=np.maximum(.5*(a[:]+np.vstack([a[:1],a[:-1]])),1e-12)/A(f)
        yg=np.geomspace(1e-9,1e9,8001); Q=np.concatenate([[0],np.cumsum((Gn(yg)[1:]+Gn(yg)[:-1])*np.diff(yg))]); q=np.interp(np.log(y),np.log(yg),Q); dq=2*A(f)**2*(q-y*Gn(y))*(p/f)*np.sign(P)     # d(a0^2 Q)/d(phi) at fixed gradient
        return flux(g,P,nu(a/A(fr)),nu(c/A(ft)),-.5*dq*vol(g))
    return eq
# 6 scale-free companions: kernels |x-x'|^-s summed on the grid (rings), FFT along ln r
_K={}
def kern(g,s,nphi=192):
    key=(g.nr,g.nt,round(g.dx,9),s)
    if key not in _K:
        d=np.arange(-g.nr+1,g.nr)*g.dx; ph=(np.arange(nphi)+.5)/nphi*np.pi; c,si=np.cos(g.tc),np.sin(g.tc); K=np.zeros((len(d),g.nt,g.nt)); dt=np.gradient(g.tc)
        for sg in (1,-1):
            for j in range(g.nt):
                cg=sg*c[j]*c[:,None]+si[j]*si[:,None]*np.cos(ph)[None]; e=.09*(g.dx**2+dt**2)[:,None]          # inside a cell: root-mean-square like softening
                K[:,j,:]+=((2*np.cosh(d)[:,None,None]-2*cg[None]+e[None])**(-s/2)).mean(2)
        n=3*g.nr; _K[key]=(np.fft.rfft(np.concatenate([K[g.nr-1:],np.zeros((n-2*g.nr+1,g.nt,g.nt)),K[:g.nr-1]]),axis=0),n)
    return _K[key]
def riesz(g,q,s):
    """integral of q(x') / |x-x'|^s; q = cell integrals, upper half (mirror included)"""
    F,n=kern(g,s); a=q*g.rc[:,None]**(-s/2); return np.fft.irfft(np.einsum("kjm,km->kj",F,np.fft.rfft(a,n,axis=0)),n,axis=0)[:g.nr]*g.rc[:,None]**(-s/2)
# 7 fifth-dimension companion: U = G int rho/|x-x'|^2 (potential of a massless field in four space dimensions). Energy = Newton - (a0^2/8 pi G) int h(A/a0), A^2 = th |g_N|^2 + (1-th) U^2 ("sq") or A = |g_N|^th U^(1-th) ("geo")
_hp={}
def hprime(th):
    """h'(A) such that a point mass gives exactly the round law; Mellin multiplier of the companion part m(p) = pi (2p-1) tan(pi(1-p)) / (8(1-p)), m(1/2) = 1/2"""
    if th not in _hp:
        n=8192; u=np.linspace(-60,60,n,endpoint=False); c=.25; A=np.exp(u); f=(np.sqrt(A*A/4+A)-A/2) ; f=np.where(A>1e4,1-1/A,f); w=2*np.pi*np.fft.fftfreq(n,u[1]-u[0]); p=c+1j*w; m=np.pi*(2*p-1)*np.sin(np.pi*(1-p))/np.cos(np.pi*(1-p))/(8*(1-p)) if n<1 else None
        x=np.pi*(1-p); tn=np.where(abs(x.imag)>30,1j*np.sign(x.imag),np.tan(x.real+1j*np.clip(x.imag,-30,30))); m=np.pi*(2*p-1)*tn/(8*(1-p)); h=np.real(np.fft.ifft(np.fft.fft(f*np.exp(-c*u))/(th/2+(1-th)*m)))*np.exp(c*u); _hp[th]=(u,h)
    u,h=_hp[th]; return lambda A:np.interp(np.log(np.clip(A,1e-20,1e20)),u,h)
def comp5(th,mode="sq"):
    def eq(g,M,a0):
        P=g.newton(M); fr,tr,rt,ft=comps(g,P); a,c=g.grads(P); U=G*riesz(g,M,2.); hp=hprime(th); lU=np.log(U); Ur=U.copy(); Ur[:-1]=np.exp((lU[1:]+lU[:-1])/2); Ut=np.exp((lU[:,1:]+lU[:,:-1])/2); ac=np.empty_like(a); ac[1:]=(a[1:]+a[:-1])/2; ac[0]=a[0]
        A_=(lambda q,v:np.sqrt(np.maximum(th*q*q+(1-th)*v*v,1e-30))) if mode=="sq" else (lambda q,v:np.maximum(q,1e-12)**th*v**(1-th)); dg=(lambda q,v:th/A_(q,v)) if mode=="sq" else (lambda q,v:th*A_(q,v)/np.maximum(q,1e-12)**2); dU=(lambda q,v:(1-th)*v/A_(q,v)) if mode=="sq" else (lambda q,v:(1-th)*A_(q,v)/v)
        X=flux(g,P,a0*hp(A_(a,Ur)/a0)*dg(a,Ur)/2,a0*hp(A_(c,Ut)/a0)*dg(c,Ut)/2); Y=-riesz(g,a0*hp(A_(ac,U)/a0)*dU(ac,U)*vol(g),2.)/(8*np.pi); return P+X+Y
    return eq
