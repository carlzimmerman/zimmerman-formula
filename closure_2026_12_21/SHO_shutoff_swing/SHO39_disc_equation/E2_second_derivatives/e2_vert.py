"""vertical pull with the healthiest terms on, relative to the quasi-linear one, at R = 1, 2.5, 4 Rd (y0 = .3, h = .1 Rd)"""
import warnings; warnings.filterwarnings("ignore",category=RuntimeWarning)
import numpy as np, e2_lib as L
from e2_scan import disc,Rd
KK=[(p,n) for p in L.PRE for n in L.NUM]; CO=np.load("lp_smooth_G2.npy"); g,o,m=disc(.3); P=g.qumond(m,L.A0); PN=g.newton(m)
def combo(G,t): v=L.inv(G,t); a={p:L.PRE[p](v) for p in L.PRE}; b={n:L.NUM[n](v) for n in L.NUM}; return sum(c*a[p]*b[n] for c,(p,n) in zip(CO,KK))
for nm,F,c in (("low m^2",L.pure("low","m^2"),-1.55),("low m",L.pure("low","m"),-.488),("deep D",L.pure("deep","D"),.0095),("deep D",L.pure("deep","D"),2),("smooth-healthy G2 combination",combo,1)):
    X=g.lu.solve(o.source(PN,F,L.A0)).reshape(PN.shape)*c
    for r in (1,2.5,4): i=np.argmin(abs(g.rc-r*Rd)); z=g.rc[i]*np.cos(g.tf[1:-1])/(.1*Rd); print(f"{nm} {c:+g} R={r} Rd, change of the vertical pull at z/h = .5,1,2,3,5:",np.round((np.diff(X[i])/np.diff(P[i]))[[np.argmin(abs(z-q)) for q in (.5,1,2,3,5)]],3))
