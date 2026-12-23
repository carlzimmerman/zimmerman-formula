"""Part 4: which powers? a0 as the largest pull of a halo, 2 pi G rho_s r_s, early universe held fixed."""
import sys; import numpy as np
from colossus.cosmology import cosmology
from colossus.halo import concentration
from scipy.integrate import quad
G=4.30091e-6; ACC=1e6/3.0856776e19; wm,wb,wl0=.315*.674**2,.0224,.685*.674**2
LCDM_s8=.811
def grow_unnorm(wm,wl,a=1.):   # D/a at early times ->1 ; physical densities
    E=lambda x: np.sqrt(wm/x**3+wl); return 2.5*wm*E(a)*quad(lambda x:1/(x*E(x))**3,1e-8,a)[0]
D0=grow_unnorm(wm,wl0)
def ceil(M,As=1.,Lf=1.,bf=1.,model='diemer19'):
    wl=wl0*Lf; hh=np.sqrt(wm+wl); s8R=8/.674   # Mpc; sigma at 8/h0 Mpc of the fiducial
    D=grow_unnorm(wm,wl)/D0
    name='c%.4f_%.4f_%.4f'%(As,Lf,bf)
    # colossus needs sigma8 at 8 Mpc/h of the new h: rescale through a trial cosmology
    c=cosmology.setCosmology(name+'t',dict(flat=True,H0=100*hh,Om0=wm/hh**2,Ob0=wb*bf/hh**2,sigma8=.8,ns=.965,persistence=''))
    s=c.sigma(s8R*hh,0.); c=cosmology.setCosmology(name,dict(flat=True,H0=100*hh,Om0=wm/hh**2,Ob0=wb*bf/hh**2,sigma8=.8*LCDM_s8*np.sqrt(As)*D/s,ns=.965,persistence=''))
    cc=concentration.concentration(M*hh,'200c',0.,model=model); rc=c.rho_c(0)*hh**2; rv=(3*M/(4*np.pi*200*rc))**(1/3.); rs=rv/cc
    m=np.log(1+cc)-cc/(1+cc); rhos=M/(4*np.pi*rs**3*m); return 2*np.pi*G*rhos*rs*ACC,cc
for mod in('ludlow16','diemer19'):
    print(mod)
    for M in (1e11,1e12,1e13):
        a0,c0=ceil(M,model=mod); up=lambda **k:np.log(ceil(M,model=mod,**{q:1.1 for q in k})[0]/ceil(M,model=mod,**{q:1/1.1 for q in k})[0])/np.log(1.21)
        pA,pL,pb=up(As=1),up(Lf=1),up(bf=1)
        print(' M %.0e c %.2f ceiling %.2e kappa can %.3f alt %.3f | a0 power in A_s %.2f (sigma8 %.2f), vacuum %+.2f, baryon density in ripples %+.2f | kappa power in vacuum %+.2f'%(M,c0,a0,a0/1.87204e-10,a0/2.26242e-10,pA,2*pA,pL,pb,pL-.5))
    print(' slope with mass 1e11-1e13 %+.3f'%(np.log10(ceil(1e13,model=mod)[0]/ceil(1e11,model=mod)[0])/2))
    for q in(.5,2.): print('  A_s x',q,': kappa can at 1e12 %.3f'%(ceil(1e12,As=q,model=mod)[0]/1.87204e-10), '| sigma8 x',q,'%.3f'%(ceil(1e12,As=q*q,model=mod)[0]/1.87204e-10))
