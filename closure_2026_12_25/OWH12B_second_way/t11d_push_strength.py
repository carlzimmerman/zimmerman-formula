"""How strong may the push be?  The answer is followed as the push grows; the lapse's lowest place and y (in c^2) are watched, and the signs of H (a change of sign = a singular set in between).
Also: the 'expanding' line of t10e done again.  There the helper's stretch was taken to keep the total momentum pi; it keeps k (seen here from the field equation: pi/sqrt(h) stays even)."""
from t11_box import *
from t11b_all_conditions import solve,scaled
import sys
def settle(b,N,P,out=60,m=6):
    """rounds of flux -> (psi) -> lapse, each new lapse mixed from the last few (Anderson's way), so that slow or swinging rounds settle too"""
    b.Q=None; U=np.zeros_like(P); X,R=[],[]; b.hist=[]
    for i in range(out):
        P,U,y,g=b.flux(N,P,U,4000,1e-7 if not b.hist else max(1e-12,min(1e-7,1e-4*b.hist[-1]))); old=b.psi; b.energy(P); Nn=b.lapse(P,g,y,N); b.neg=int((Nn<=0).sum()); r=(Nn-N).ravel(); b.hist.append(max(np.abs(r).max(),np.abs(b.psi-old).max()))
        b.N,b.P,b.y,b.g=Nn if b.hist[-1]<1e-9 else N,P,y,g
        if b.hist[-1]<1e-9 or not np.isfinite(b.hist[-1]): break
        X.append(N.ravel().copy()); R.append(r); X,R=X[-m:],R[-m:]
        if len(R)>1: dR=np.array([R[j+1]-R[j] for j in range(len(R)-1)]).T; dX=np.array([X[j+1]-X[j] for j in range(len(X)-1)]).T; ga=np.linalg.lstsq(dR,r,rcond=1e-10)[0]; new=N.ravel()+r-(dX+dR)@ga
        else: new=N.ravel()+.5*r
        new=new.reshape(N.shape); new=np.where(new>.3*N,new,.3*N); N=new*(b.psi**6).mean()/(new*b.psi**6).mean()
    return b.hist[-1]
def settle(b,N,P,out=60,m=6):
    """rounds of flux -> (psi) -> lapse, each new lapse mixed from the last few (Anderson's way), so that slow or swinging rounds settle too"""
    b.Q=None; U=np.zeros_like(P); X,R=[],[]; b.hist=[]
    for i in range(out):
        P,U,y,g=b.flux(N,P,U,4000,1e-7 if not b.hist else max(1e-12,min(1e-7,1e-4*b.hist[-1]))); old=b.psi; b.energy(P); Nn=b.lapse(P,g,y,N); b.neg=int((Nn<=0).sum()); r=(Nn-N).ravel(); b.hist.append(max(np.abs(r).max(),np.abs(b.psi-old).max()))
        b.N,b.P,b.y,b.g=Nn if b.hist[-1]<1e-9 else N,P,y,g
        if b.hist[-1]<1e-9 or not np.isfinite(b.hist[-1]): break
        X.append(N.ravel().copy()); R.append(r); X,R=X[-m:],R[-m:]
        if len(R)>1: dR=np.array([R[j+1]-R[j] for j in range(len(R)-1)]).T; dX=np.array([X[j+1]-X[j] for j in range(len(X)-1)]).T; ga=np.linalg.lstsq(dR,r,rcond=1e-10)[0]; new=N.ravel()+r-(dX+dR)@ga
        else: new=N.ravel()+.5*r
        new=new.reshape(N.shape); new=np.where(new>.3*N,new,.3*N); N=new*(b.psi**6).mean()/(new*b.psi**6).mean()
    return b.hist[-1]
def scan(tag,fs,mk):
    """from each answer a small step up.  'not settled' is reported as such: it is no proof that there is no answer"""
    N=None
    for f in fs:
        b=mk(f); n=b.n; z=np.zeros((2,2,n,n))+(0 if b.bg is None else np.array(b.bg)[:,None,None,None])
        if N is not None: b.psi=ps.copy()
        settle(b,1+0*b.x if N is None else N,z if N is None else P0)
        D=np.sqrt((b.P**2).sum(0))/b.avg(b.psi)**4
        if not b.hist[-1]<1e-8: print(f"   {tag} x{f:g}: NOT settled in {len(b.hist)} rounds; last change {b.hist[-1]:.0e}, places where the lapse asks to turn over {b.neg} of {n*n}, lowest lapse kept {b.N.min():.1e}, largest D {D.max():.2f}",flush=True); break
        v=torch.tensor(b.pack()); y=b.y*b.a/b.N; Hs,_=scaled(b,b.hess(v)); ev=np.linalg.eigvalsh(Hs); sg=((ev>1e-9).sum(),(ev<-1e-9).sum(),(np.abs(ev)<1e-9).sum())
        print(f"   {tag} x{f:g}: {len(b.hist)} rounds; lapse {b.N.min():.4f}..{b.N.max():.3f}; y {y.min():.2f}..{y.max():.2f} c^2; psi {b.psi.min():.2f}..{b.psi.max():.2f}; largest D {D.max():.2f}; smallest of the rest {np.sort(np.abs(ev))[sg[2]]:.2g}; minus signs {sg[1]}",flush=True); N=b.N.copy(); ps=b.psi.copy(); P0=b.P.copy()
if __name__=="__main__":
    n=12; w=sys.argv[1]
    if w=="1": scan("closed box, flat by hand,",(1,2,3,4,5,6,6.5,7,7.5,8,9),lambda f:Box(n,1,2,1,f=float(f)))
    if w=="2": scan("true state, k=3.6,",(1,3,6,10,15,20,24,28,32,40,50),lambda f:Box(n,1,2,1,f=float(f),k=3.6,true=True))
    if w=="4": scan("even flux, flat by hand,",(1,1.2,1.4,1.6,1.8,2,2.5,3),lambda f:Box(n,1,2,1,f=float(f),bg=(.5,.3)))
    if w=="5":
        for m in (16,20): scan(f"even flux, flat by hand, grid {m} x {m},",(1,1.2),lambda f:Box(m,1,2,1,f=float(f),bg=(.5,.3)))
        scan("closed box, flat by hand, grid 16 x 16,",(5,6,7),lambda f:Box(16,1,2,1,f=float(f)))
    if w=="6":
        s=open("t10e_bracket.py").read().replace("-np.einsum(\"ijab,ijab->ab\",B[i],pi)))","-np.einsum(\"ijab,ijab->ab\",B[i],pi)+.5*tp*np.einsum(\"iiab->ab\",B[i])))"); assert ".5*tp*" in s; ns={"__name__":"again"}; exec(s,ns)
        for f in (5.,8.,12.,16.,24.,32.): ns["box"](1,2,1,(0,0,0),f"form A, same lumps, no even flux, push x{f:g}",push=f)
    if w=="3":
        s=open("t10e_bracket.py").read().replace("-np.einsum(\"ijab,ijab->ab\",B[i],pi)))","-np.einsum(\"ijab,ijab->ab\",B[i],pi)+.5*tp*np.einsum(\"iiab->ab\",B[i])))"); assert ".5*tp*" in s; ns={"__name__":"again"}; exec(s,ns)
        ns["box"](1,2,1,(.5,0,.3),"form A, t6 box, k = 0 (as in REPORT_2)"); ns["box"](1,2,1,(.5,0,.3),"form A, t6 box expanding, k = 1, done again",K0=1.); ns["box"](1,2,1,(.5,0,.3),"form A, t6 box, push x50",push=50.); ns["box"](1,2,1,(0,0,0),"form A, same lumps, no even flux, push x50",push=50.)
