"""grid check of the extra pull in the plane (sK = 1, ln V units x 1000)"""
from e1_lib import *; import s39_ideal as I
Rd=3.; y=.3; M=y*A0*Rd**2/S.G; R=I.RR*Rd
for nr,nt in ((160,48),(200,64),(300,96),(400,128)):
    g,m=I.disc("exp",Rd,.1*Rd,M,nr,nt); PN=g.newton(m); gN=g.gplane(PN,R); rd=S.nu_s(gN/A0)*gN
    for p,q in ((.75,0.),(.75,.75)): print(f"{nr}x{nt} p{p} q{q} "+" ".join(f"{v:+.2f}" for v in 500*g.gplane(extra(g,PN,A0,beta(p,q)),R)/rd))
