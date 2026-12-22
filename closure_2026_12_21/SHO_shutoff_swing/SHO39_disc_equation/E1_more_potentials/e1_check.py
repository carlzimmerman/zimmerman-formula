"""checks of e1_lib.extra: (1) it is the derivative of E = (1/8 pi G) int |grad chi - beta a|^2 with respect to the mass, (2) virial of the scale-invariant member is zero, (3) round body gives zero,
(4) vertical pull of the disc for the extreme members. Run: python3 e1_check.py"""
from e1_lib import *; import s39_ideal as I
Rd=3.; rng=np.random.default_rng(1)
def E(g,m,bf,a0):
    """energy of the solenoidal part of beta a: the discrete quadratic form chi eliminated"""
    PN=g.newton(m); s=PN/a0; f=faces(g,s); a=[np.maximum(np.hypot(*q),1e-12) for q in f]; b=[bf[0](q) for q in a]; chi=g.lu.solve(g.op(*b)@s.ravel()); B2=s.ravel()@(g.op(b[0]**2,b[1]**2)@s.ravel()); C=chi@(g.op(*b)@s.ravel()); return a0**2*(B2-C)/(8*np.pi*S.G)
for nr,nt in ((200,64),(400,128)):
  for p,q in ((.75,0.),(.75,.75)):
    y=.1; M=y*A0*Rd**2/S.G; g,m=I.disc("exp",Rd,.1*Rd,M,nr,nt); bf=beta(p,q); P=extra(g,g.newton(m),A0,bf)
    for nm,rho in (("smooth ring",lambda R,z:np.exp(-(R/Rd-2)**2/.5-(z/Rd/.3)**2)),("inner blob",lambda R,z:np.exp(-(R/Rd)**2/.5-(z/Rd/.3)**2))):
        d=g.mass(rho); d*=m.sum()/d.sum(); e=1e-3; num=(E(g,m+e*d,bf,A0)-E(g,m-e*d,bf,A0))/2/e; print(f"grid {nr}x{nt} p{p} q{q} {nm:12s} dE/dM numeric {num:.4e}, sum phi dM {(P*d).sum():.4e}, ratio {num/(P*d).sum():.4f}")
    if q==0:
        for h in (.1,):
            M=1e-4*A0*Rd**2/S.G; g,m=I.disc("exp",Rd,h*Rd,M,nr,nt); P=extra(g,g.newton(m),A0,bf); (fr,_),_=faces(g,P); c=np.zeros((g.nr+1,g.nt)); c[1:]=fr; V=(m*(c[1:]+c[:-1])/2*g.rc[:,None]).sum()/m.sum()/np.sqrt(S.G*M*A0); (fr,_),_=faces(g,g.qumond(m,A0)); c[1:]=fr; VQ=(m*(c[1:]+c[:-1])/2*g.rc[:,None]).sum()/m.sum()/np.sqrt(S.G*M*A0); print(f"grid {nr}x{nt} virial over sqrt(GMa0): quasi-linear {VQ:.4f} (2/3), extra per unit K {V:+.2e}, times 43.4 {43.4*V:+.4f}")
g,m=I.disc("exp",Rd,.1*Rd,M); r=g.rc[:,None]; mr=np.exp(-r/Rd)*r**3*(np.sin(g.tf[1:])*0+g.dc)[None]*1e6; P=extra(g,g.newton(mr),A0,beta(.75,0.)); print("round body: largest extra pull over quasi-linear pull",f"{np.abs(faces(g,P)[0][0]).max()/np.abs(faces(g,g.qumond(mr,A0))[0][0]).max():.1e}")
print("vertical pull at z = 0.3 Rd over the quasi-linear one (R/Rd = 0.5, 1, 2, 3, 5)")
from scipy.interpolate import RegularGridInterpolator as RGI
for y in (.03,.3,3.):
    M=y*A0*Rd**2/S.G; g,m=I.disc("exp",Rd,.1*Rd,M); PN=g.newton(m); Q=g.qumond(m,A0)
    def Kz(P):
        f=RGI((g.xc,g.tc),P,method="cubic"); at=lambda R,z:f((np.log(np.hypot(R,z)),np.arctan2(R,z))); R=Rd*np.array([.5,1,2,3,5]); return (at(R,.33*Rd)-at(R,.27*Rd))/(.06*Rd)
    for p,q,k in ((.75,0.,-20),(.75,0.,-43.4),(.75,.75,-20),(.75,.75,-32)): print(f"  y0 {y} p{p} q{q} sK {k}: "+" ".join(f"{v:.2f}" for v in 1+k*Kz(extra(g,PN,A0,beta(p,q)))/Kz(Q)))
