"""W2: where the winning templates come from. Single template with full fits (T = 0, ordinary effects in) in subsamples chosen by ordinary properties. w2_who.py"""
import sys; import w2_vars as v, numpy as np
F,W,O,C,T=v.F,v.W,v.O,v.C,v.T; N=F.names("A"); X=F.NM; tabk=lambda k:(lambda x:v.var(x)[k]); Vl=lambda n:v.var(X[n])["ln V/V_last"]*0
def vl(n): x=X[n]; y,g,_=W.yb(x,2,2); return np.sqrt(W.nu(y)*g*x["R"])[-1]
def sb(n): return X[n]["star"].max()
def y0(n): x=X[n]; return np.median(W.yb(x,2,2)[0][x["R"]<2*x["Rd"]]) if (x["R"]<2*x["Rd"]).any() else 0
bul=lambda n:X[n]["b"].max()>0; deg=lambda n:np.degrees(X[n]["inc"])
def halves(f,g): z={n:f(n) for n in g}; m=np.median(list(z.values())); return [n for n in g if z[n]<m],[n for n in g if z[n]>=m]
def go(sm,k,extra=()):
    cut=v.SAM[sm]; g0=[n for n in N if (C.used(X[n])&cut(X[n])).any()]; L=[("all",g0,{}),("no gradient",g0,dict(gam=0.)),("no beam",g0,dict(blur=False))]+[(f"tracer class {c}",g0,dict(cls=c)) for c in "SCU"]+[("bulge",[n for n in g0 if bul(n)],{}),("no bulge",[n for n in g0 if not bul(n)],{}),("inclination 30-55",[n for n in g0 if deg(n)<=55],{}),("55-65",[n for n in g0 if 55<deg(n)<=65],{}),("above 65",[n for n in g0 if deg(n)>65],{})]
    for nm,f in (("flat speed",vl),("central starlight",sb),("inner acceleration",y0),("distance",lambda n:X[n]["D"])): a,b=halves(f,g0); L+=[(nm+" low half",a,{}),(nm+" high half",b,{})]
    print(f"\n{sm} | {k}")
    for l,g,kw in L:
        S=F.build(g,tabs=[T,tabk(k),O.ord_("10")],cut=cut,**kw)
        if len(S)<5: print(f"   {l:28s} {len(S)} galaxies"); continue
        try: b=F.fit(S,A=[0.,0.,1.],q=None,nb=2)["f"]; r=F.fit(S,A=[0.,None,1.],q=None); print(f"   {l:28s} {r['val'][1]:+.3f} +- {r['err'][1]:.3f}  gain {b-r['f']:5.1f}  ({len(S)} gal, {r['pts']} pts, a0 {np.exp(r['val'][0])*1e10:.2f})",flush=True)
        except Exception as e: print("   ",l,type(e).__name__)
    if sm!="beyond":
        for c in (.3,.5,.8):
            S=F.build(N,tabs=[T,tabk(k),O.ord_("10")],cut=lambda x:cut(x)&(x["R"]>c*x["Rd"])); r=F.fit(S,A=[0.,None,1.],q=None); print(f"   only beyond {c} disc lengths   {r['val'][1]:+.3f} +- {r['err'][1]:.3f}  ({r['n']} gal, {r['pts']} pts)",flush=True)
if __name__=="__main__": go(sys.argv[1],sys.argv[2])
