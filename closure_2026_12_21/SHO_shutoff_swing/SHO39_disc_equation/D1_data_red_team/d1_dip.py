"""D1: what each effect does to the speed near half a disc length, relative to 2 to 3 lengths, per cent, set-A model galaxies with inclination up to 65 and all. Computed from the effects alone, no observed speeds. python3 d1_dip.py"""
import numpy as np,d1_core as D,d1_effects as E
F=D.F
def dip(f,g,rng=7,**k):
    o=[]
    for n in g:
        x=F.NM[n]; u=x["R"]/x["Rd"]; kk=D.C.used(x)
        if not (u[kk].min()<=.6 and u.max()>=2): continue
        r=np.random.default_rng(rng); o.append(np.mean([(lambda v:np.interp(.5,u,v)-np.interp(2.5,u,v))(f(x,0.,r)) for _ in range(k.get("m",1))]))
    return 100*np.mean(o),100*np.std(o)/max(len(o),1)**.5,len(o)
def halfT(x,A,r): t=x["T"][2,2]/2; return np.where(np.isfinite(t),t,0)
def beam(sc):
    def f(x,A,r):
        P=dict(F.P[x["n"]]); P["scale"]=np.full(len(P["cls"]),sc); k=D.C.used(x); v=D.C.neutral(x,k); B,c=D.C.matrix(x,k,P); o=np.zeros(len(k)); o[k]=np.log(np.maximum(B@v+c,1)/v); return o
    return f
def core(x,A,r):
    """mass-to-light 30 per cent lower inside one disc length (0.15 dex at the centre, fading)"""
    y,g=E.y0(x); w=10**(-.15*np.exp(-(x["R"]/x["Rd"])**2)); g2=np.maximum(x["g"]+x["d"]*w+x["b"],1e-6)/x["R"]; a=g/y; return .5*(np.log(E.nu(g2/a)*g2)-np.log(E.nu(y)*g))
L=[("the action's own field (A = 1)",halfT),("stars 1.5 x thicker",E.M("stars 1.5 x thicker")),("bars, every one lowering the speed by 20 %",E.bar(always=-1,share=2)),("bars, random angles, 60 % of discs",E.bar()),("mass-to-light .15 dex lower at the centre",core),("gradient .005 instead of .03",E.gradient(.005)),("gradient -.02",E.gradient(-.02)),("whole beam left in every curve",beam(1.)),("half the beam left in every curve",beam(.5)),("line of sight through the gas layer",E.los()),("dispersion falling 16 to 6 km/s",E.decl(16,6)),("molecular gas 7 % (wrong sign)",E.M("molecular gas 7 %")),("gas layer in full",E.layer())]
lo=[n for n in D.N if E.deg(F.NM[n])<=65]
for nm,f in L:
    a,b=dip(f,lo,m=20 if "random" in nm else 1),dip(f,D.N,m=20 if "random" in nm else 1); print(f"{nm:46s} inclination to 65: {a[0]:+6.1f} +- {a[1]:.1f} % ({a[2]} discs) | all: {b[0]:+6.1f} +- {b[1]:.1f} % ({b[2]})",flush=True)
