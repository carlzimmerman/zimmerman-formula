"""step 4: every form on ideal exponential discs (h = 0.1 Rd, Rd = 3 kpc), unit strength, and its largest contact speed.
Contact speed: a short ripple along n in density rho adds the potential -2 pi G rho1 F_nn, F_nn = n_i n_j n_k n_l d2F/dt_ij dt_kl, i.e. c*^2 = 2 pi G rho F_nn; c*^2 > (random speed)^2 grows at a rate k c*."""
import numpy as np, e2_lib as L, sho23_solver as S
RR=np.array([.5,.75,1,1.25,1.5,2,2.5,3,4,5]); Rd=3.; Y0=(.03,.3,3.); rng=np.random.default_rng(3); N=np.concatenate([np.eye(3),[[1,1,0],[1,-1,0],[1,0,1],[0,1,1]],rng.normal(size=(13,3))]); N/=np.linalg.norm(N,axis=1)[:,None]
def disc(y0,h=.1,nr=160,nt=48):
    M=y0*L.A0*Rd**2/S.G; g=S.Grid(.01*Rd,400*Rd,nr,nt); m=g.mass(lambda R,z:M/(4*np.pi*Rd**3*h)*np.exp(-R/Rd-z/h/Rd)); return g,L.Op(g),m
def cstar(o,g,m,PN,F):
    """largest and most negative c*^2 (km/s)^2 over the disc between .3 and 6 Rd where rho exceeds 3 per cent of the midplane value, and 20 directions"""
    G,t=o.comps(PN); rho=m/o.vol.clip(1e-30); r=(g.rc>.3*Rd)&(g.rc<6*Rd); k=(rho>.03*rho[:,-1:])&r[:,None]; gg=[x[k]/L.A0 for x in G]; tt=[x[k] for x in t]; c=np.array([2*np.pi*S.G*rho[k]*L.Fnn(F,gg,tt,n)*L.A0**2 for n in N]); return c.max(),c.min()
if __name__=="__main__":
    import itertools; out={}; names=[(p,n) for p in L.PRE for n in L.NUM]; D={}
    for y0 in Y0:
        g,o,m=disc(y0); PN=g.newton(m); P=g.qumond(m,L.A0); R=RR*Rd; gN=g.gplane(PN,R); gq=g.gplane(P,R); D[y0]=.5*np.log(gq/(S.nu_s(gN/L.A0)*gN)); V=np.sqrt((gq*R).max()); print(f"y0 {y0}: V {V:.0f} km/s; quasi-linear over round, ln V:",np.round(D[y0],4))
        for p,n in names: F=L.pure(p,n); X=g.lu.solve(o.source(PN,F,L.A0)).reshape(PN.shape); hi,lo=cstar(o,g,m,PN,F); out[y0,p,n]=(g.gplane(X,R)/gq/2,hi/V**2,lo/V**2,V)
    np.save("scan.npy",np.array([D,out],dtype=object),allow_pickle=True)
    print("R/Rd",RR); print("shift of ln V per unit strength; then largest attractive c*^2/V^2 for strength +1 and for -1")
    for (y0,p,n),(s,hi,lo,V) in out.items():
        if y0==.3: print(f"{p:5s}{n:12s}"+" ".join(f"{q:+.3f}" for q in s)+f"  | {hi:7.3f} {-lo:7.3f}")
