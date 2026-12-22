"""reading (b): first-order formula against full AQUAL solves, exponential disc plus a Plummer cloud 0.2 M_b"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); sys.path.insert(0,os.path.dirname(H)); import numpy as np, s39_ideal as I; from e4_ideal_shells import shells; S=I.S
RR=np.array([.5,1,2,3,5,8]); Rd=3.
for y0 in (.03,.3,3.):
    M=y0*I.A0*Rd**2/S.G; g,m=I.disc("exp",Rd,.3,M); R=RR*Rd; r=np.geomspace(.03,900,400); mc=.2*M*(r/np.sqrt(r*r+16))**3; gc=S.G*np.interp(R,r,mc)/R**2; gN=g.gplane(g.newton(m),R); a=g.gplane(I.solve(g,m,I.A0,0.)[0],R); b=g.gplane(I.solve(g,m+shells(g,r,mc),I.A0,0.)[0],R); f=lambda q:S.nu_s(q/I.A0)*q
    print(y0,"full",np.round(np.log(b/a)/2,4),"first order",np.round(np.log(f(gN+gc)/f(gN))/2,4))
