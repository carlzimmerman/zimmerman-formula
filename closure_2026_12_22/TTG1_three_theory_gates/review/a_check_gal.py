"""a_check_gal.py : is the galaxy energy, its slope and its curvature consistent (plain differences), and does its clump table equal a_homog.py's, which the explicit 3-D box confirms?"""
import numpy as np
from a_galaxy import *
import a_homog as Hm
tab=Tab(1e6,3.,"canonical"); g=Gal(1e11,1000.,0.6,tab,"canonical",10,5.7,N=160,Rmax=10000.); u=g.uN*0.6; E,gr,Hs,X=g.parts(u); rng=np.random.default_rng(1)
for nm,v in (("smooth",np.exp(-((g.f-1500)/900)**2)*0.3),("random",rng.normal(size=len(u))*0.05*u)):
    t=1e-3; Ep,gp,_,_=g.parts(u+t*v); Em,gm,_,_=g.parts(u-t*v)
    print(f"{nm:6s}: slope by differences {(Ep-Em)/(2*t):.7e}, own {gr@v:.7e}; curvature by differences of the slope {(gp-gm)@v/(2*t):.7e}, own {v@Hs@v:.7e}")
med=Hm.Med(1e6,3.,"canonical")
for x in (0.12,0.2,0.24,0.3,0.4):
    n=0.3/1e6; e,eu,eX,euu,eXX,euX=[float(q[0]) for q in tab.all(np.array([x]),np.array([x]))]; lam=(2*Wpp(x)+n*(euu+2*euX+eXX))/4; a,b=med.lam(x,0.3); q=key(x,LO["canonical"])[0]; print(f"X {x:.2f}: e {e:.5e} here, {float(med.e(x,q)):.5e} there; lambda along the pull at 0.3 Msun/pc^3: {lam:+.3f} here, {float(a):+.3f} there; key frozen {float(b):+.3f}")
