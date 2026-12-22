"""ideal discs: change of ln V for sig K = 1 (linear in V^2). Run: python3 e1_ideal.py"""
from e1_lib import *; import s39_ideal as I
RR=I.RR; Rd=3.
if __name__=="__main__":
    print("columns R/Rd: "+" ".join(f"{q:6.2f}" for q in RR)+"\nD0 = ln V/V_round of the quasi-linear member; d1 = g_extra/(2 g_round) for sig K = 1, both in ln V")
    for kind,hz,nr,nt in (("kuz",.02,200,64),("exp",.1,200,64),("exp",.1,300,96),("exp",.2,200,64)):
        for y0 in (.003,.3,3.):
            M=y0*A0*Rd**2/S.G; g,m=I.disc(kind,Rd,hz*Rd,M,nr,nt); PN=g.newton(m); R=RR*Rd; gN=g.gplane(PN,R); rd=S.nu_s(gN/A0)*gN
            print(f"{kind} hz {hz} grid {nr}x{nt} GM/Rd2a0 {y0}\n   D0          "+" ".join(f"{v:+.3f}" for v in .5*np.log(g.gplane(g.qumond(m,A0),R)/rd)))
            r=np.geomspace(.02,60,3000)*Rd; dm=r*np.exp(-r/Rd) if kind=="exp" else r/(r*r+Rd*Rd)**1.5
            for p,q in ((.75,0.),(.75,.75),(1.,1.),(1.5,1.5)):
                P=extra(g,PN,A0,beta(p,q)); print(f"   d1 p{p} q{q}".ljust(15)+" ".join(f"{v:+.3f}" for v in g.gplane(P,R)/rd/2)+f"  <V2>/sqrt(GMa0) {I.trap(dm*g.gplane(P,r)*r,r)/I.trap(dm,r)/np.sqrt(S.G*M*A0):+.4f}")
    for p,q in ((.75,0.),(.75,.75),(1.,1.),(1.5,1.5)):
        lo=min(k for k in np.arange(-400,0,.5) if Tmin(k,p,q)[0]>0); print(f"p{p} q{q}: response positive down to sig K = {lo}; positive for every sig K > 0")
