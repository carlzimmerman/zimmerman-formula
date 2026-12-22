import numpy as np
from cam import *
E=np.geomspace(.1,12,60001); e=.5*(E[1:]+E[:-1]); dE=np.diff(E)
def fl(lo,hi,ab): k=(e>=lo)&(e<=hi); return (e**-1.*(ab(e) if ab else 1)*dE)[k].sum()*1.602177e-9
for lo,hi in((.2,2.3),(.6,2.3),(.5,2.),(.5,1),(1,2),(2.3,5)):
    ee,A,K=make(lo,hi); c=(e**-2.*absb(e)*A*dE).sum(); print('PL2 counts band',lo,hi,'per absorbed flux same band %.4e'%(c/fl(lo,hi,absb)),'per unabsorbed %.4e'%(c/fl(lo,hi,None)))
ee,A,K=make(.6,2.3); ee,A2,K=make(.2,2.3)
l=lum(.3)
for kT in(.3,.5,1,2,4):
    i=np.argmin(abs(kTg-kT)); F=fold([.2],.3)[i,0]; F2=fold([.2],.3,ee,A2)[i,0]
    import cam
    sv=cam.NH; cam.NH=1.5e20; G=fold([.2],.3)[i,0]; cam.NH=sv
    print('kT',kT,'z=.2 counts .6-2.3 per .2-2.3 %.3f'%(F/F2),'nH 1.5e20 over 3e20 %.3f'%(G/F))
# sphere over cylinder for L inside R500: beta=2/3, core .15
b=np.linspace(0,1,4000)[1:]; 
for rc,be in((.15,2/3),(.1,.6),(.2,.7)):
    r=np.geomspace(1e-3,50,20000); n2=(1+(r/rc)**2)**(-3*be); V=4*np.pi*r**2; 
    sph=np.trapezoid(np.where(r<1,n2*V,0),r) if hasattr(np,'trapezoid') else np.trapz(np.where(r<1,n2*V,0),r); cf=np.where(r<1,1,1-np.sqrt(np.clip(1-1/r**2,0,1))); cyl=np.trapz(n2*V*cf,r); print('sphere/cylinder R500',rc,be,round(sph/cyl,3))
