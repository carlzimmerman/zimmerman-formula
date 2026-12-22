#!/usr/bin/env python3
"""b_g2.py -- reviewer B, PART 1 (blind). Wide pair near the Sun, law with an outside field and a filter of length l.
lap eta = div K[ W(|K grad phi|/a0) K grad phi ],  grad phi = pair's own ordinary field + the Galaxy's ORDINARY field ge (uniform).
Angle average of the radial pull: exact by the divergence theorem, <d eta/dr> = <F_r>; second filter acts on the phantom mass profile."""
import numpy as np
from math import erf
GMs=1.32712440018e20; kAU=1.495978707e14
def Ws(y): return -0.5+np.sqrt(0.25+1/np.maximum(y,1e-30))
def fr(x): # share of a Gaussian cloud inside r, x=r/(sqrt2 sigma)
    x=np.asarray(x,float); return np.array([erf(v) for v in x.ravel()]).reshape(x.shape)-2/np.sqrt(np.pi)*x*np.exp(-x*x)
mu,wm=np.polynomial.legendre.leggauss(64)
def boost(r_out,M,ge,a0,l):
    r=np.logspace(np.log10(0.02),np.log10(4000),900)      # kAU
    gi=GMs*M/(r*kAU)**2*(fr(r/(np.sqrt(2)*l)) if l>0 else 1.0)
    R,Mu=np.meshgrid(r,mu,indexing='ij'); g_i=gi[:,None]
    gr=g_i+ge*Mu; gt=-ge*np.sqrt(1-Mu**2)          # inward pull taken positive; outside field along axis
    g=np.sqrt(gr**2+gt**2); Fr=np.sum(wm*Ws(g/a0)*gr,axis=1)/2
    Mph=Fr*(r*kAU)**2/GMs                             # phantom mass inside r (solar)
    if l>0:
        dM=np.diff(Mph); rm=np.sqrt(r[1:]*r[:-1]); Mout=np.zeros(len(r_out))
        # shell of radius s smeared with a 3D Gaussian of width l: mass inside R
        x,w=np.polynomial.legendre.leggauss(60)
        for i,Rr in enumerate(r_out):
            # integrate density of smeared shell: p(q)= q/(s l sqrt(2pi)) [exp(-(q-s)^2/2l^2)-exp(-(q+s)^2/2l^2)] dq
            q=0.5*Rr*(x+1); ww=0.5*Rr*w
            Q,S=np.meshgrid(q,rm,indexing='ij')
            p=Q/(S*l*np.sqrt(2*np.pi))*(np.exp(-(Q-S)**2/(2*l*l))-np.exp(-(Q+S)**2/(2*l*l)))
            Mout[i]=np.sum(ww[:,None]*p*dM[None,:])+0.0
        return 1+Mout/M
    return 1+np.interp(r_out,r,Mph)/M
if __name__=='__main__':
    rr=np.array([3,5,7,10,15,20,30.])
    for foot,a0,l in (('canonical',9.3603e-11,6.978),('alt',1.1312e-10,7.234)):
        gl=1.90e-10; gb=gl**2/(a0+gl)
        print(f'\n{foot}: a total outside pull 1.90e-10, if all of it came from the law, is an ordinary pull {gb:.3e}')
        for lab,ge in (('1.26',1.26e-10),('1.40',1.40e-10),('1.54',1.54e-10),('1.90 put in the argument',1.90e-10),('law-converted 1.90',gb)):
            y=ge/a0; W=Ws(y); L=-1/(2*y*np.sqrt(.25+1/y)*W); lin=1+W*(1+L/3)
            hand=1+W*(1+L/3)*fr(rr/(2*l))
            b=boost(rr,1.5,ge,a0,l); b0=boost(rr,1.5,ge,a0,0.0)
            print(f'  ge {lab:26s} W {W:.3f} L {L:.3f} far boost {lin:.3f} (speed {np.sqrt(lin):.3f})')
            print('     r[kAU]      '+' '.join(f'{x:6.0f}' for x in rr))
            print('     by hand,filt '+' '.join(f'{x:6.3f}' for x in hand))
            print('     solved,filt  '+' '.join(f'{x:6.3f}' for x in b)+'   speed at 10: %.3f'%np.sqrt(b[3]))
            print('     solved,none  '+' '.join(f'{x:6.3f}' for x in b0)+'   speed at 10: %.3f'%np.sqrt(b0[3]))
