"""W1: checks of the companion solver: round ball (exact field outside must be the round law far away), point-like ball, virial number. python3 w1_test5.py"""
import numpy as np, w1_lib as W, s39_ideal as I
S=W.S; A0=I.A0
for nr,nt in ((160,48),(240,72)):
    g=S.Grid(.03,1200.,nr,nt); M=.3*A0*9/S.G; b=.1; m=g.mass(lambda R,z:3*M/4/np.pi/b**3*(1+(R*R+z*z)/b**2)**-2.5); R=np.array([.5,1,2,3,6,12,30,100.])
    U=W.riesz(g,m,2.); i=[np.argmin(abs(g.rc-r)) for r in R]; print("U r^2/M in plane",np.round((U[:,-1]*g.rc**2/M)[i],4)," on axis",np.round((U[:,0]*g.rc**2/M)[i],4))
    for th in (1.,.5,.25,0.,1.5): 
        P=W.comp5(th)(g,m,A0); gN=S.G*M/R**2; f=g.gplane(P,R); print(nr,th,"ln g/g_round",np.round(np.log(f/(S.nu_s(gN/A0)*gN)),4), "h'min",W.hprime(th)(np.geomspace(1e-6,1e6,200)).min().round(4),flush=True)
