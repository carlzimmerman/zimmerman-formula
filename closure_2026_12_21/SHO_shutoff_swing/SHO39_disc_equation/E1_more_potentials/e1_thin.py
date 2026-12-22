"""near-Kuzmin (Miyamoto-Nagai) discs: the extra term must fade as the layer gets thin. 1000 d ln V per unit K at R/b = 0.5,1,2,3,5. Run: python3 e1_thin.py"""
from e1_aniso import *
np.seterr(all="ignore"); rr=np.array([.5,1,2,3,5.])
for hz,nt in ((.1,64),(.05,96),(.025,128),(.0125,192)):
    M=.1*A0*Rd**2/S.G; g,m=I.disc("kuz",Rd,hz*Rd,M,300 if nt>100 else 200,nt); PN=g.newton(m); q=g.gplane(g.qumond(m,A0),rr*Rd)
    for c in (0.,30.): P,i,e=extra_c(g,PN,A0,c,tol=1e-7); print(f"thickness {hz:<7g} c {c:4.0f}: "+" ".join(f"{500*v:+.3f}" for v in g.gplane(P,rr*Rd)/q),flush=True)
