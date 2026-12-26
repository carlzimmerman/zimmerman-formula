"""B1: lapse, flux, potential together, from quite different starts.  The ends are compared field by field."""
from t11_box import *
import sys,time
n=12
def starts(b,seed):
    r=np.random.default_rng(seed); z=np.zeros((2,2,n,n))
    if seed==0: return 1+0*b.x,z,z
    if seed==1: return np.exp(1.5*np.cos(b.x)*np.sin(b.z)),z+3,z                                  # uneven lapse (1 to 20), even flux 3 D-units
    if seed==2: return np.exp(r.normal(size=(n,n))),3*r.normal(size=z.shape),3*r.normal(size=z.shape)   # rough everything
    return np.exp(-2*np.cos(b.x-b.z)+.5*r.normal(size=(n,n))),10*r.normal(size=z.shape),z+r.normal(size=z.shape)
def run(tag,damp=1.,out=60,ns=4,itf=20000,**kw):
    ends=[]
    for sd in range(ns):
        b=Box(n,**kw); N,P,U=starts(b,sd); N=N/N.mean(); t=time.time(); h=b.together(N,P,out=out,damp=damp,U=U,tol=1e-10,itf=itf)
        ok=h[-1]<1e-9; ends.append((b,ok)); sl=0
        if ok: v=torch.tensor(b.pack(),requires_grad=True); g,=torch.autograd.grad(b.G(v),v); sl=g.abs().max().item()
        if sd==0 or not ok: print(f"{tag} start {sd}: rounds {len(h)}, last change {h[-1]:.0e}, slope of G {sl:.0e}, lapse {b.N.min():.3f}..{b.N.max():.3f}, psi {b.psi.min():.3f}..{b.psi.max():.3f}, zones free/stuck/moving {[int((b.zone==i).sum()) for i in (0,1,2)]}, largest D {np.sqrt((b.P**2).sum(0)).max():.2f}, places with lapse turned over in the last round {b.neg} [{time.time()-t:.0f}s]",flush=True)
    good=[b for b,o in ends if o]
    if len(good)>1:
        r=good[0]; mx=lambda f:max(np.abs(f(b)-f(r)).max() for b in good[1:]); fr=np.minimum.reduce([(b.zone==0) for b in good]); mv=~np.maximum.reduce([(b.zone==0) for b in good])
        print(f"   {len(good)} of {ns} starts end; apart at most: lapse {mx(lambda b:b.N):.0e}, psi {mx(lambda b:b.psi):.0e}, potential Y {mx(lambda b:b.y):.0e}, push {mx(lambda b:b.g):.0e}, flux where D>=D0 {mx(lambda b:b.P*mv):.0e}, flux where D<D0 {mx(lambda b:b.P*~mv):.2e} (D0 = {D0:.4f}; {int((~mv).sum())} of {2*n*n} triangles)",flush=True)
    return ends
if __name__=="__main__":
    w=sys.argv[1]
    if w=="1":
        run("closed box, flat by hand",R=1,a=2,V=1)
        run("closed box, expanding k=1",R=1,a=2,V=1,k=1.)
    if w=="1b": run("even flux (.5,.3)",damp=1.,out=90,R=1,a=2,V=1,bg=(.5,.3))
    if w=="2": run("closed box, push x5",damp=.6,out=90,R=1,a=2,V=1,f=5.)
    if w=="2b": run("even flux, push x5",damp=.5,out=120,ns=2,itf=2000,R=1,a=2,V=1,f=5.,bg=(.5,.3))
    if w=="3": run("closed box, push x50",damp=.4,out=60,ns=2,itf=600,R=1,a=2,V=1,f=50.)
    if w=="4": run("true state (psi solved), k=3.6",ns=3,R=1,a=2,V=1,k=3.6,true=True)
    if w=="5": run("sizes of patch i but ten times denser lumps, closed box, push x50",ns=3,R=6.1e-8,a=5.1e-8,V=3.3e-3,f=50.)
