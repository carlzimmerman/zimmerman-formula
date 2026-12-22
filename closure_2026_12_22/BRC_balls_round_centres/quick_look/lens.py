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
print("lines: KRR 73.68, Li et al. 30.58")
for f in FEET:
    for lab,k in (("law alone, no fog",dict(X=0,halo=False)),("halos alone",dict(X=0,nolaw=True)),("both, never lets go",dict(X=0)))+tuple(("both, lets go at %gx"%X,dict(X=X)) for X in (1,10,100,1000,10000)):
        t=tab(f,**k); v=li(t); print("[%-9s] %-26s KRR %6.1f | Li %5.1f, with simulated surroundings %5.1f"%(f,lab,krr(t,f),v[0],li(t,True)[0]),flush=True)
