"""B2, B3, B4: all conditions together, linear about the answer.  H = second derivatives of G in (lapse, flux, Y, nu, stretch s, c).
In the time-keeping of the conditions the unknowns are the rates of lapse, flux and Y, and the helper div L, which stretches space: s' = div L; H is the matrix that must be
turned round.  Each wave of N, Y, s is measured in its own k (even part: k = 1), the flux as it stands."""
from t11_box import *
import sys,time
def solve(b,damp=.6,out=120,start=None):
    n=b.n; z=np.zeros((2,2,n,n)); b.together(1+0*b.x if start is None else start,z+(0 if b.bg is None else np.array(b.bg)[:,None,None,None]),out=out,damp=1. if b.true or b.bg is not None else damp,tol=1e-10)
    v=torch.tensor(b.pack(),requires_grad=True); g,=torch.autograd.grad(b.G(v),v); return v.detach(),g.abs().max().item()
def scaled(b,H):
    n2=b.n**2; w,Q=np.linalg.eigh(b.K); T=(Q/np.sqrt(np.where(w>1e-9,w,b.m)))@Q.T; S=np.zeros_like(H); sl=b.sl; A=b.A**-.5; dg=np.arange(len(H))
    for k_ in ("N","Y","s"): S[sl[k_],sl[k_]]=T
    for k_ in ("P0","P1"): i=dg[sl[k_]]; S[i,i]=A
    i=dg[sl["th"]]; S[i,i]=A/(b.a*D0*b.avg(b.psi).ravel()[b.ist]**4)
    for k_ in ("nu","sig","c"): i=dg[sl[k_]]; S[i,i]=1/(2*np.pi)
    return S@H@S,S
def report(tag,b,show=True):
    t=time.time(); v,sl_=solve(b); H=b.hess(v); Hs,S=scaled(b,H); ev,U=np.linalg.eigh(Hs); sv=np.sort(np.abs(ev)); s=b.sl; fz=b.zone.ravel()==0; Tf=int(fz.sum()); nz=int((np.abs(ev)<1e-9).sum())
    # free directions expected: rate of time, and fluxes without divergence inside the free zone (a triangle at the cap D = D0 with no push may still turn its flux)
    cap=(b.zone.ravel()==1)&(np.sqrt((b.g**2).sum(0)).ravel()<1e-9); cols=[]
    for i in np.where(fz)[0]: cols+=[(i,1.,0.),(i,0.,1.)]
    Pf=b.P.reshape(2,-1); cols+=[(i,-Pf[1,i],Pf[0,i]) for i in np.where(cap)[0]]
    if cols:
        Bm=np.zeros((b.n**2,len(cols)))
        for q,(i,p0,p1) in enumerate(cols): P=np.zeros((2,2*b.n**2)); P[0,i]=p0; P[1,i]=p1; Bm[:,q]=b.div_t(P.reshape(2,2,b.n,b.n)).ravel()/np.hypot(p0,p1)
        fd=len(cols)-np.linalg.matrix_rank(Bm,tol=1e-9)
    else: fd=0
    z=np.zeros(len(v)); z[s["N"]]=b.N.ravel(); z[s["Y"]]=b.y.ravel()*b.a; z[s["c"]]=b.c; z[s["sig"]]=b.sig*b.a if b.bg is not None else 0
    o=dict(b=b,v=v,H=H,Hs=Hs,S=S,z=z)
    print(f"{tag}: slope {sl_:.0e}, lapse {b.N.min():.3f}..{b.N.max():.3f}; zones free/stuck/moving {[int((b.zone==i).sum()) for i in (0,1,2)]}; stuck without push {int(cap.sum())}")
    print(f"   {len(v)} conditions; zero directions {nz} = 1 (rate of time; |H z|/|z| = {np.abs(H@z).max()/np.abs(z).max():.0e}) + {fd} (flux without divergence inside D < D0)" + ("" if nz==1+fd else "   <-- DO NOT ADD UP")+f"; and {Tf} more for the flux's third part there")
    print(f"   rest: smallest {sv[nz]:.3g}, next {sv[nz+1]:.3g}, largest {sv[-1]:.3g}; signs: {(ev>1e-9).sum()} plus, {(ev<-1e-9).sum()} minus",end="")
    k_=np.argmin(np.where(np.abs(ev)<1e-9,9,np.abs(ev))); u=U[:,k_]; print("; smallest one sits in",{a:round(float((u[c_]**2).sum()),2) for a,c_ in s.items() if (u[c_]**2).sum()>.05})
    # the operator that fixes the lapse: rows s, columns N, once flux and Y have answered
    dg=np.arange(len(v)); q=np.concatenate([dg[s[x]] for x in ("P0","P1","th","Y","nu","sig")]); Gi=np.linalg.pinv(Hs[np.ix_(q,q)],rcond=1e-11,hermitian=True); iN,is_=dg[s["N"]],dg[s["s"]]
    resp=-Hs[np.ix_(is_,q)]@Gi@Hs[np.ix_(q,iN)]; dire=Hs[np.ix_(is_,iN)]; X=-(dire+resp); T=S[s["N"],s["N"]]
    ps=b.avg(b.psi); W=b.Wt(b.P)*ps**6; gm=np.sqrt((b.g**2).sum(0))*b.a; Pm=np.sqrt((b.P**2).sum(0))*b.a; loc=2*(gm*Pm/b.avg(b.N)-W)         # sqrt(h)*2(W'P-W)
    M=np.zeros((b.n**2,)*2)
    for t_ in (0,1):
        for i in range(3):
            for j in range(3): np.add.at(M,(b.tri[t_,i].ravel(),b.tri[t_,j].ravel()),(loc[t_]*b.A/9).ravel())
    Ml=T@M@T; Rp=-resp; ei=lambda m:np.linalg.eigvalsh((m+m.T)/2)
    yN=3*b.nu*b.y*b.a*b.psi**6/b.N
    ce=Hs[is_,s["c"].start]; ce=ce/np.linalg.norm(ce); Xp=X-np.outer(ce,ce@X); sx=np.linalg.svd(Xp,compute_uv=False)      # the helper has no even part
    print(f"   lapse operator (gravity on empty space = 1 for each wave), even stretch taken out: singular values {sx[-1]:.0e} (the rate of time), then {sx[-2]:.4g} to {sx[0]:.4g}; whole symmetric part from {ei(X)[0]:.4g} to {ei(X)[-1]:.4g}")
    print(f"     push's own weight 2(W'P-W): from {loc.min():.3g} to {loc.max():.3g} at places, as operator {ei(Ml)[0]:.2g} to {ei(Ml)[-1]:.3g};  through y, 3 nu y: {yN.min():.3g} to {yN.max():.3g} at places;  answer of flux and y to a change of lapse: {ei(Rp)[0]:.3g} to {ei(Rp)[-1]:.3g}")
    fN=Hs[np.ix_(iN,iN)]-Hs[np.ix_(iN,q)]@Gi@Hs[np.ix_(q,iN)]; fs=Hs[np.ix_(is_,is_)]-Hs[np.ix_(is_,q)]@Gi@Hs[np.ix_(q,is_)]
    print(f"     bend of G in the lapse alone (0 in form A): {np.linalg.eigvalsh(fN)[0]:.3g} to {np.linalg.eigvalsh(fN)[-1]:.2g};  in the stretch alone: {np.linalg.eigvalsh(fs)[0]:.3g} to {np.linalg.eigvalsh(fs)[-1]:.3g}   [{time.time()-t:.0f}s]",flush=True)
    return o
if __name__=="__main__":
    w=sys.argv[1]; n=12
    if w=="1":
        report("closed box, flat by hand",Box(n,1,2,1)); report("closed box, expanding k=1",Box(n,1,2,1,k=1.)); report("even flux",Box(n,1,2,1,bg=(.5,.3)))
    if w=="2":
        report("true state, k=3.6",Box(n,1,2,1,k=3.6,true=True)); report("true state, finer (n=16)",Box(16,1,2,1,k=3.6,true=True))
    if w=="3":
        report("sizes of patch i, even flux",Box(n,6.1e-9,5.1e-8,3.3e-3,bg=(.5,.3))); report("sizes of patch i, closed box",Box(n,6.1e-9,5.1e-8,3.3e-3)); report("ten times denser lumps, closed box",Box(n,6.1e-8,5.1e-8,3.3e-3)); report("the same, push x50",Box(n,6.1e-8,5.1e-8,3.3e-3,f=50.))
