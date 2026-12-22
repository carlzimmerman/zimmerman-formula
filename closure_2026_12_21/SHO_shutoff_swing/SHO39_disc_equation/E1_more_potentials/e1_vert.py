"""vertical pull at z = 0.3 Rd over the quasi-linear one, anisotropic member; and the pull far out. Run: python3 e1_vert.py"""
from e1_aniso import *; from scipy.interpolate import RegularGridInterpolator as RGI
np.seterr(all="ignore"); print("R/Rd 0.5 1 2 3 5 | ln V/V_round change at R/Rd = 10, 20, 40")
for y in (.03,1.):
    M=y*A0*Rd**2/S.G; g,m=I.disc("exp",Rd,.2*Rd,M); PN=g.newton(m); Q=g.qumond(m,A0); R=Rd*np.array([.5,1,2,3,5]); far=Rd*np.array([10.,20.,40.])
    def Kz(P): f=RGI((g.xc,g.tc),P,method="cubic"); at=lambda z:f((np.log(np.hypot(R,z)),np.arctan2(R,z))); return (at(.33*Rd)-at(.27*Rd))/(.06*Rd)
    for c,k in ((8.,-16),(30.,-8),(30.,-16)): P=extra_c(g,PN,A0,c)[0]; print(f"y0 {y} c {c:g} sK {k}: "+" ".join(f"{v:.2f}" for v in 1+k*Kz(P)/Kz(Q))+" | "+" ".join(f"{v:+.4f}" for v in .5*k*g.gplane(P,far)/g.gplane(Q,far)))
