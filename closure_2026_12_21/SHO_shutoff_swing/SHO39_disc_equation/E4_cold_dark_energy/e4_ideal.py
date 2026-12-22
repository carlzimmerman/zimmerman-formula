"""E4 step 1, ideal discs, no galaxy data. Cold dark energy needed inside R (units of the baryons, round cloud) to move the action's field (A=1) to the round relation (A=0) or to A=-0.9.
(a) law reads baryons, cold part Newtonian: M = R^2 (g_want - g_action)/G.  (b) law reads baryons + cold: M(<r) found by repeated AQUAL solves with shells.   nice -n 10 python3 -B e4_ideal.py > e4_ideal.out"""
import os,sys,time; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,"..")); sys.dont_write_bytecode=True
import numpy as np, s39_ideal as I; S=I.S; A0=I.A0; RR=np.array([.25,.5,1,1.5,2,2.5,3,4,5,6,8,12]); Rd=3.
def shells(g,rn,mn):
    """mass per cell (upper half) of a round cloud with enclosed mass mn at radii rn, constant outside; negative shells allowed"""
    e=np.interp(np.log(g.rf),np.log(rn),mn); e[0]=0.; return np.diff(e)[:,None]*g.dc[None]/2
print("R/Rd".ljust(34)+" ".join(f"{q:6.2f}" for q in RR)); t0=time.time()
for kind,hz in (("exp",.1),("kuz",.05)):
    for y0 in (.03,.3,3.):
        M=y0*A0*Rd**2/S.G; g,m=I.disc(kind,Rd,hz*Rd,M); R=RR*Rd; gN=g.gplane(g.newton(m),R); P,res,it=I.solve(g,m,A0,0.); ga=g.gplane(P,R); r0=S.nu_s(gN/A0)*gN; T=np.log(ga/r0); lab=f"{kind} GM/Rd2a0={y0:<5g}"
        print((lab+" gN/a0").ljust(34)+" ".join(f"{q:6.3f}" for q in gN/A0)); print((lab+" T/2 (ln V)").ljust(34)+" ".join(f"{q:+6.3f}" for q in T/2))
        for A in (0.,-.9):
            w=r0*np.exp(A*T); Ma=R**2*(w-ga)/S.G/M; print((lab+f" (a) A={A:g}").ljust(34)+" ".join(f"{q:+6.3f}" for q in Ma))
            mc=np.zeros(len(R))
            for k in range(14):
                Pk,rs,_=I.solve(g,m+shells(g,R,mc*M),A0,0.,tol=1e-5); gk=g.gplane(Pk,R); y=gN/A0+mc*M*S.G/R**2/A0; q=I.S.nu_s(y); s=1-(1/y)/(2*np.sqrt(.25+1/y)*q); mc=mc+.8*np.log(w/gk)/s*(gN*R**2/S.G/M+mc)
            print((lab+f" (b) A={A:g}").ljust(34)+" ".join(f"{q:+6.3f}" for q in mc)+f"  left {np.abs(np.log(w/gk)).max():.4f}")
print("Kuzmin, low acceleration, exact: M(<R)/M_b = (b/r_M) f(R/b), f(x) = x^2 [x^(1/2) (1+x^2)^(-3/4) - x/(1+x^2)], r_M = sqrt(G M_b/a0); f:"," ".join(f"{x:g}:{x*x*(x**.5*(1+x*x)**-.75-x/(1+x*x)):.4f}" for x in RR)); print("large x: f -> 1/(4x): the needed total is zero"); print(f"{time.time()-t0:.0f} s")
