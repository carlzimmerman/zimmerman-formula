"""the hole: a0 of the law lowered by a factor h, a positive round cloud making up the rest. Largest h for which the needed enclosed mass never falls (exponential disc, 0.25 to 12 lengths), and that mass. nice -n 10 python3 -B e4_hole.py > e4_hole.out"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.dirname(H)); import numpy as np, s39_ideal as I; S=I.S
RR=np.array([.25,.5,1,1.5,2,2.5,3,4,5,6,8,12]); Rd=3.; print("R/Rd".ljust(40)+" ".join(f"{q:5.2f}" for q in RR))
for y0 in (.03,.3,3.):
    M=y0*I.A0*Rd**2/S.G; g,m=I.disc("exp",Rd,.3,M); R=RR*Rd; gN=g.gplane(g.newton(m),R); rd=S.nu_s(gN/I.A0)*gN; act=g.gplane(I.solve(g,m,I.A0,0.)[0],R); T=np.log(act/rd)
    for A in (0.,-.9):
        for h in (1.,.95,.9,.85,.8,.75,.7,.6,.5):
            a=g.gplane(I.solve(g,m,I.A0*h,0.)[0],R); n=R*R*(rd*np.exp(A*T)-a)/S.G/M
            if (np.diff(n)>=-1e-3).all(): break
        print(f"GM/Rd2a0={y0:<4g} A={A:<4g} a0 times {h:g}: M/M_b".ljust(40)+" ".join(f"{q:5.2f}" for q in n))
