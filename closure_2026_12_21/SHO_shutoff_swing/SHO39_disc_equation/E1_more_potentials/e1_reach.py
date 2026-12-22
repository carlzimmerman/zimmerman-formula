"""How near can the class come to the round relation (size 0) or past it (size -1) beyond one disc length, with the response to every short density wave kept attractive?
Extra terms are additive over auxiliary potentials chi_i (any number): V^2 is linear in the weights k_i = sig_i K_i, so the best member is a linear programme.
Limit: sum k_i (a beta_i')^2 s(1-s) + nu(1-s) + (nu a)' s >= floor * nu at every field a and angle, s = cos^2. Run: python3 e1_reach.py"""
from e1_lib import *; import s39_ideal as I, pickle; from scipy.optimize import linprog
RR=I.RR; Rd=3.; Y0=(.003,.03,.3,1.,3.)
def bump(c,w): return (lambda a:a**-.25*np.exp(-(np.log(a)-c)**2/2/w/w)),(lambda a:a**-.25*np.exp(-(np.log(a)-c)**2/2/w/w)*(-.25-(np.log(a)-c)/w/w))
BF={"p.75 q0":beta(.75,0.),"p.75 q.75":beta(.75,.75),"p1 q1":beta(1.,1.)}; BF.update({f"bump {c:+.1f}":bump(c,1.5) for c in np.arange(-9,6.1,1.5)})
def solve(hz,kind="exp"):
    f=os.path.join(H,f"reach_{kind}_{hz}.pkl")
    if os.path.exists(f): return pickle.load(open(f,"rb"))
    o={}
    for y in Y0:
        M=y*A0*Rd**2/S.G; g,m=I.disc(kind,Rd,hz*Rd,M); PN=g.newton(m); R=RR*Rd; gN=g.gplane(PN,R); rd=S.nu_s(gN/A0)*gN
        A=.5*np.log(g.gplane(g.aqual(m,A0)[0],R)/rd); o[y]=dict(q0=g.gplane(g.qumond(m,A0),R)/rd,A=A,ex={n:g.gplane(extra(g,PN,A0,b),R)/rd for n,b in BF.items()})
    pickle.dump(o,open(f,"wb")); return o
a=np.logspace(-6,4,161)[:,None]; s=np.linspace(0,1,41)[None]; nu=S.nu_s(a); dn=.5+(a+2)/(2*np.sqrt(a*a+4*a)); T0=((nu*(1-s)+dn*s)/nu).ravel()
def reach(o,names,size,lo,hi,floor,ys=Y0,cap=None):
    """least worst error of ln V against size * T/2 for lo <= R/Rd <= hi"""
    k=(RR>=lo)&(RR<=hi); C=np.array([(BF[n][1](a)**2/nu*s*(1-s)).ravel() for n in names]).T; q=np.concatenate([o[y]["q0"][k] for y in ys]); X=np.concatenate([np.array([o[y]["ex"][n][k] for n in names]).T for y in ys]); t=np.concatenate([np.exp(2*size*o[y]["A"][k]) for y in ys]); W=2*t; n=len(names)
    A=np.vstack([np.c_[X/W[:,None],-np.ones(len(q))],np.c_[-X/W[:,None],-np.ones(len(q))],np.c_[-C,np.zeros(len(C))]]); b=np.r_[(t-q)/W,(q-t)/W,T0-floor]; r=linprog(np.r_[np.zeros(n),1],A_ub=A,b_ub=b,bounds=[(-cap if cap else None,cap)]*n+[(0,None)],method="highs"); return r.x[:-1],r.x[-1]
def show(o,names,k):
    for y in Y0: v=o[y]["q0"]+sum(c*o[y]["ex"][n] for c,n in zip(k,names)); print(f"      y0 {y:<6g} "+" ".join(f"{x:+.3f}" for x in .5*np.log(np.maximum(v,1e-9))))
if __name__=="__main__":
    print("R/Rd             "+" ".join(f"{q:6.2f}" for q in RR))
    for hz in (.1,.2):
        o=solve(hz); print(f"== exponential disc, scale height {hz} Rd; ln V / V_round")
        for y in Y0:
            print(f"   y0 {y:<6g} action "+" ".join(f"{v:+.3f}" for v in o[y]["A"])); print("       1000 d1 "+" ".join(f"{500*v:+.2f}" for v in o[y]["ex"]["p.75 q.75"]))
        for nm,names in (("one constant, p.75 q0",["p.75 q0"]),("one constant, p.75 q.75",["p.75 q.75"]),("one constant, p1 q1",["p1 q1"]),("eleven free weights and more",list(BF))):
            for size in (0.,-.9):
                for lo,hi in ((1.,5.),(2.,5.)):
                    for fl in (.05,.3):
                        k,e=reach(o,names,size,lo,hi,fl); base=max(np.abs(.5*np.log(o[y]["q0"])-size*o[y]["A"])[(RR>=lo)&(RR<=hi)].max() for y in Y0); print(f"   {nm:29s} target size {size:+.1f} from {lo:.0f} to {hi:.0f} Rd, response floor {fl}: worst miss {e:.4f} (quasi-linear {base:.4f})  weights {np.round(k,1).tolist()}")
                        if fl==.05 and lo==1.: show(o,names,k)
