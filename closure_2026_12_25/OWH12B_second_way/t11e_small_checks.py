"""Two small numbers for the report: how uneven lapse and y are at real sizes, and whether free flux crowds where the lapse is low (even flux held)."""
from t11_box import *
from t11d_push_strength import settle
for tag,kw in (("sizes of patch i, even flux",dict(R=6.1e-9,a=5.1e-8,V=3.3e-3,bg=(.5,.3))),("ten times denser lumps, closed box, push x50",dict(R=6.1e-8,a=5.1e-8,V=3.3e-3,f=50.))):
    b=Box(12,**kw); b.together(1+0*b.x,np.zeros((2,2,12,12)),out=20,damp=1.,tol=1e-13,itf=3000); print(f"{tag}: lapse - 1 from {b.N.min()-1:.1e} to {b.N.max()-1:.1e}; y from {(b.y*b.a).min():.1e} to {(b.y*b.a).max():.1e} c^2")
for f in (1.,1.2):
    b=Box(12,1,2,1,f=f,bg=(.5,.3)); settle(b,1+0*b.x,np.zeros((2,2,12,12))+np.array(b.bg)[:,None,None,None]); D=np.sqrt((b.P**2).sum(0)); N=b.avg(b.N)
    print(f"even flux, push x{f:g} (last change {b.hist[-1]:.0e}): correlation of D with the lapse {np.corrcoef(D.ravel(),N.ravel())[0,1]:.2f}; mean D in the tenth with the lowest lapse {D[N<=np.quantile(N,.1)].mean():.2f}, with the highest {D[N>=np.quantile(N,.9)].mean():.2f}, all {D.mean():.2f}")
