"""KRR and Li et al. for 'balls round the centre' beside counted halos, against the density at which the law lets go (times the mean of ordinary matter)"""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); C22=os.path.join(HERE,"..",".."); P5=os.path.abspath(os.path.join(C22,"PKW_peaked_windows","PKW5_with_cold")); os.chdir(P5); sys.path.insert(0,P5); sys.argv=["pkw5_round.py","lens"]; __file__=P5+"/pkw5_round.py"; sys.dont_write_bytecode=True
src=open("pkw5_round.py").read(); a=src.index("PART = "); b=src.index('def solve('); c=src.index("    LGG = np.arange"); d=src.index("    def table("); e=src.index("    def F_of("); g=src.index('    P("\\n== 1. Controls'); dd=lambda t:"\n".join(x[4:] if x.startswith("    ") else x for x in t.split("\n"))
exec(compile(src[:b]+dd(src[c:d])+dd(src[e:g]),"part","exec"),globals()); import math
law_=lambda gb,a0: gb*(.5+np.sqrt(.25+a0/gb))
def tab(foot,X,halo=True,nolaw=False):
    o=[]; a0=A0[foot]
    for lg in LGG:
        Mb=10**lg; gb=lambda r: GK*Mb/r**2; r=RL
        def parts(r,C):
            c=GK*C/r**2; hh=law_(gb(r),a0)-gb(r); D=(1+X*6.7*(1.3)**0*(2*math.pi*r*r/3)**1.5/Mb)**-1.5 if X else 1.; op=hh>c; t=np.minimum(c/a0,.999999); g1=a0*t*t/(1-t); return np.where(op&(not nolaw),D*(hh-c),0),np.where(op&(not nolaw),D*(gb(r)-g1),0),c
        if halo:
            M2=m200(Mb); sh=shells(M2,.3); ci=lambda s,x: np.interp(np.log(x),np.log(s[0]),np.cumsum(s[1])-s[1]/2,left=0); rg=np.geomspace(.01,1,14)*sh[0][-1]; _,q,c=parts(rg,ci(sh,rg)); s2=answered(sh,rg,answer(gb(rg)+c-q,c)); C=ci(s2,r)
        else: C=0*r
        p,_,c=parts(r,C); o.append((gb(r)+c+p)*r*r/GK/Mb)
    return np.array(o)

def tab2(foot,sig,X1=100,X2=1,inner=True):
    """far law on all matter: pull on everything = max(N, law(sig N)), silent in the mean of all matter (X2 times it); inner law on ordinary matter beside it, lets go at X1"""
    o=[]; a0=A0[foot]; r=RL
    for lg in LGG:
        Mb=10**lg; gb=lambda r: GK*Mb/r**2; M2=m200(Mb); sh=shells(M2,.3); ci=lambda s,x: np.interp(np.log(x),np.log(s[0]),np.cumsum(s[1])-s[1]/2,left=0)
        def far(C,r): Mt=Mb+C; Nn=GK*Mt/r**2; D=(1+X2*6.7*6.41*(2*math.pi*r*r/3)**1.5/Mt)**-1.5; return D*np.maximum(law_(sig*Nn,a0)-Nn,0)
        def near(C,r): c=GK*C/r**2; hh=law_(gb(r),a0)-gb(r); D=(1+X1*6.7*(2*math.pi*r*r/3)**1.5/Mb)**-1.5; return D*np.maximum(hh-c,0)*inner
        C=ci(sh,r); rg=np.geomspace(.01,1,14)*sh[0][-1]; c=GK*ci(sh,rg)/rg**2; s2=answered(sh,rg,answer(gb(rg)+c+far(ci(sh,rg),rg),c)); C=ci(s2,r); o.append((gb(r)+GK*C/r**2+np.maximum(near(C,r),far(C,r)))*r*r/GK/Mb)
    return np.array(o)
sys.path.insert(0,HERE); import edge as E
print("X2 = how many times the cosmic mean T2 lets go at. Infall edge of the Local Group: 0.93 +- 0.12 Mpc (0.05 dex method error beside it), for M = 2e12 and 3e12 Msun; Newton gives %.2f, %.2f"%(E.edge(2e12,1,0,t2=False)[0],E.edge(3e12,1,0,t2=False)[0]))
for f in FEET:
    for sig in (.03,.05,.08):
        for X2 in (1,3,10,30,100):
            t=tab2(f,sig,X2=X2); v=li(t); print("[%-9s] sigma %.2f, lets go at %3gx: KRR %6.1f | Li %5.1f%s | edge %.2f, %.2f Mpc"%(f,sig,X2,krr(t,f),v[0]," ok" if v[0]<30.58 else "",E.edge(2e12,E.A0[f],sig,X2=X2)[0],E.edge(3e12,E.A0[f],sig,X2=X2)[0]),flush=True)
