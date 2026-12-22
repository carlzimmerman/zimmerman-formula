"""W1: is the flat shape of the geometric companion real? Grid refinement, and the full virial number int rho x.grad(Phi) / M over sqrt(G M a0) = 2/3 in the deep regime for every member. python3 w1_geo.py > w1_geo.out"""
import numpy as np, w1_lib as W, s39_ideal as I
S=W.S; A0=I.A0; RR=I.RR
def run(eq,y0,nr,nt,hz=.1,inner=.01):
    Rd=3.; M=y0*A0*9/S.G; g=S.Grid(inner*Rd,400*Rd,nr,nt); m=g.mass(lambda R,z:M/(4*np.pi*Rd**2*hz*Rd)*np.exp(-R/Rd-z/(hz*Rd))); P=eq(g,m,A0); R=RR*Rd; gN=g.gplane(g.newton(m),R); f=g.gplane(P,R)
    d=np.gradient(P,g.dx,axis=0); vir=(m*d).sum()*2/M/np.sqrt(S.G*M*A0); return .5*np.log(np.maximum(f,1e-9)/(S.nu_s(gN/A0)*gN)),vir       # x.grad(Phi) = d Phi / d ln r
print("each row: ln V - ln V_round at",RR,"| virial number")
for y0 in (3e-5,):
    for n,e in [("action quasi-linear",W.comp5(1.))]+[(f"geo th={t}",W.comp5(t,"geo")) for t in (0.,.25,.5,.6,2/3,.75,.9)]+[(f"sq th={t}",W.comp5(t)) for t in (.5,.9)]:
        for nr,nt in ((160,48),(200,64),(300,96)): d,v=run(e,y0,nr,nt); print(f"{n:22s} {y0:g} {nr}x{nt} "+" ".join(f"{q:+.3f}" for q in d)+f" | {v:.4f}",flush=True)
