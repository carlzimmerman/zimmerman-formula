"""E7: pull towards the plane above an exponential disc (thickness 0.1 Rd) for a round extra pull and for the action's field. Rerun: python3 e7_vertical.py > e7_vertical.out"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
import numpy as np, e7_media as E, s39_ideal as I; from scipy.interpolate import RectBivariateSpline as Sp
if __name__=="__main__":
    Rd=3.; print("K_z over Newton's K_z of the baryons; last column: thickness of a thin tracer layer of fixed random speed, round over action")
    for y0 in (.003,.03,.3,3.):
        g,m=I.disc("exp",Rd,.1*Rd,y0*I.A0*Rd**2/E.G,nr=160,nt=64); PN=g.newton(m); PR=E.round_extra(g,m,I.A0); PA,res,_=g.aqual(m,I.A0)
        def kz(P,R,z): f=Sp(g.xc,g.tc,P); k=lambda b:f(np.log(np.hypot(R,b)),np.arctan2(R,b))[0,0]; h=.01*Rd; return (k(z+h)-k(z-h))/(2*h)
        for R in (1.,2.5,5.):
            o=[]
            for z in (.05,.1,.3): n,r,a=(kz(P,R*Rd,z*Rd) for P in (PN,PR,PA)); o.append((r/n,a/n))
            print(f"GM/Rd2a0 {y0:<5g} R {R:3.1f} Rd: "+"  ".join(f"z {z:.2f} Rd round {q[0]:5.2f} action {q[1]:5.2f}" for z,q in zip((.05,.1,.3),o))+f"  | {np.sqrt(o[0][1]/o[0][0]):.2f}  (solver {res:.0e})",flush=True)
