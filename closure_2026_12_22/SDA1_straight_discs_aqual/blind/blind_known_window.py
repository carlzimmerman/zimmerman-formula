"""Known answer, part B: very unequal masses, how wide may the stress window be?"""
from blind_known import *
g=Grid(129,.002,40.); rs=np.random.default_rng(9)
for ratio,m1,r in ((1000,1e7,1.),(100,1e10,3.),(100,1e7,1.)):
    e=rs.normal(size=3); e/=np.linalg.norm(e); q1=m1*CONV; X=np.array([e*r]); F=Field(g,X,np.array([q1*ratio]),q1,centre=X[0]*ratio/(1+ratio)); F.qumond(); F.aqual(); ex=two_body(q1,q1*ratio,r); dom=r/np.sqrt(ratio)
    for a,b in ((.2,.6),(.4,1.2),(1,3),(2,6)):
        f=F.force(F.u,a*dom,b*dom); print("ratio %g M1 %.0e r %g window %.1f to %.1f own domains: AQUAL/exact %.4f sideways %.4f"%(ratio,m1,r,a,b,f@e/ex,np.linalg.norm(f-(f@e)*e)/ex),flush=True)
