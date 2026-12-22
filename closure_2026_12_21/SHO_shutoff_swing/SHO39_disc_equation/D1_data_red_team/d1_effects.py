"""D1: the suspects as changes of ln V at their published size. Each is a function (x, A, rng) -> array over all radii. Sizes and sources in NOTE.md."""
import d1_core as D,numpy as np,os
from scipy.special import erfinv
F,C,W,O=D.F,D.C,D.W,D.O; deg=lambda x:np.degrees(x["inc"]); _m={}; j0=np.interp(F.L0,C.AN,np.arange(5)); nu=W.nu
def mass(n):
    if n not in _m: z=np.load(os.path.join(D.HERE,"parts","mass_"+n+".npz")); _m[n]={k:z[k] for k in z}
    return _m[n]
fin=lambda v,x:np.interp(np.arange(len(v)),np.flatnonzero(np.isfinite(v)&(abs(v)<1)),v[np.isfinite(v)&(abs(v)<1)]) if (np.isfinite(v)&(abs(v)<1)).any() else np.zeros(len(v))
def M(k,f=1.):
    """half the change of ln g, of the round relation or of the action"""
    return lambda x,A,r:.5*f*fin((1-A)*mass(x["n"])[k][0]+A*mass(x["n"])[k][1],x)
def at(tab): t=lambda x:tab(x)[2]; i=int(j0); return lambda x:(1-(j0-i))*t(x)[i]+(j0-i)*t(x)[i+1]
def y0(x): g=np.maximum(x["g"]+x["d"]+x["b"],1e-6)/x["R"]; a=np.exp(F.L0)*F.KPC; return g/a,g
def gradient(k):
    """true gradient k solved in full, against the analysis' own .03 applied to the speeds"""
    def f(x,A,r):
        y,g=y0(x); g3=np.maximum(x["g"]+x["d"]*10**C.grad(x,.03)+x["b"],1e-6)/x["R"]; a=g/y; one=np.log(nu(g3/a)*g3)-np.log(nu(y)*g); m=0 if k is None else ((1-A)*mass(x["n"])[f"gradient {k}"][0]+A*mass(x["n"])[f"gradient {k}"][1]); return .5*fin(m-one,x)
    return f
def grad_scatter(s=.05): return lambda x,A,r:(lambda c:M(f"gradient 0.055",c/.055)(x,A,r))(s*r.normal())
def layer(k="h10"):
    """thick gas solved in full with the tracer spread over the layer, against the additive first-order treatment used in the analysis"""
    def f(x,A,r): m=mass(x["n"]); q=m["layer "+k]-m["layer thin"]; return .5*fin((1-A)*q[0]+A*q[1]-at(O.ord_("10",1.,0.))(x),x)
    return f
def ptable(kind):
    """profile tables of SHO23: other smoothing of the gas inversion, other layer, other gas beyond the edge (action only)"""
    def f(x,A,r): z=np.load(os.path.join(C.TAB,x["n"]+".npz")); w=(np.log(9.3603e-11)-np.log(.6e-10))/np.log(1.35/.6); d=(z["Tq"][2]-z["T"][2])[2] if kind=="Tq" else (1-w)*(z[kind]-z["base2"])[0]+w*(z[kind]-z["base2"])[1]; return .5*A*F.LN*fin(d,x)
    return f
def slope(x): return O.gradln(x,x["gas"])
def rnd(s2,dl):
    """random motion with square s2(R) and d ln s2 / d ln R, against 10 km/s constant"""
    def f(x,A,r): y,g=y0(x); V2=nu(y)*g*x["R"]; q=np.log(np.clip(1+s2(x)*(slope(x)+dl(x))/V2,.5,1.2)) if s2 else 0; return .5*(q-np.log(np.clip(1+100*slope(x)/V2,.5,1.2)))
    return f
u=lambda x:x["R"]/x["R"][-1]
const=lambda s:rnd(lambda x:s*s*np.ones(len(x["R"])),lambda x:0.)
decl=lambda a,b:rnd(lambda x:(a*(b/a)**u(x))**2,lambda x:2*np.log(b/a)*u(x))
def height(x,s=1.): z=np.load(os.path.join(D.LANE,"cache","gas2_"+x["n"]+".npz")); return np.maximum(s*z["h10"],.02)
_l={}
def los(s=1.,sg=10.):
    """a tilted layer of the height used in the analysis: the line of sight on the major axis crosses gas at larger radii with a smaller projected speed. HI points only, read as the source read them (mean, peak, envelope)"""
    def f(x,A,r):
        if (x["n"],s) in _l: return _l[x["n"],s]
        R=x["R"]; P=F.P[x["n"]]; V=C.neutral(x,np.ones(len(R),bool)); V=np.where(np.isfinite(V),V,x["V"]); h=height(x,s); z=np.load(os.path.join(D.LANE,"cache","gas2_"+x["n"]+".npz"))["sig"]; z=np.maximum(z,.02*z.max()+1e-9); i=min(x["inc"],np.radians(88)); L=R[-1]; o=np.zeros(len(R)); si=np.sin(i)
        for k in range(len(R)):
            if P["opt"][k]: continue
            t=np.linspace(0,1,400)**1.5*min(5*h.max()/np.cos(i),1.5*L); w=np.gradient(t); q=np.hypot(R[k],t*si); hh=np.interp(q,R,h); d=np.interp(q,R,z)*np.where(q>L,np.exp(-(q-L)/(.2*L)),1)/hh*np.exp(-(t*np.cos(i))**2/2/hh**2)*w; v=np.interp(q,R,V)*R[k]/q*si; how=P["how"][k]
            if how=="mean": o[k]=np.log((d@v)/d.sum()/V[k]/si); continue
            a=np.arange(v.min()-4*sg,v.max()+4*sg,.25); p=(d*np.exp(-(a[:,None]-v)**2/2/sg**2)).sum(1); vv=a[p.argmax()] if how=="peak" else a[np.flatnonzero(p>=.2*p.max())[-1]]-sg*np.sqrt(-2*np.log(.2)); o[k]=np.log(max(vv,1)/V[k]/si)
        _l[x["n"],s]=np.clip(o,-.3,.1); return _l[x["n"],s]
    return f
WARP=np.array([5.3,.7,4.4,1.4,2.7,3.3,4.9,8.8,2.9,0,3.2,0,4.7,17.4,8.1,3.1,4.6,22.4,18.6,26.5,6.1,3.5,20.2,15.7,0,0,0,0,0,5.9,0,0,0,2.6,0,0,15.2,32.8,0,17.,2.3,4.6,0,23.9,2.5,0,0,0,16.4,8.7,0,0])   # Garcia-Ruiz+ 2002, both sides, as transcribed in real_research/data/warps
def warp(sign=None,size=1.,on=4.6):
    """warp from R25 = 4.6 disc lengths (Leroy+ 2008) growing linearly to its angle at 1.5 R25; share cos(azimuth) goes into the inclination; the curve was read with a constant inclination"""
    def f(x,A,r): w=np.radians(size*np.mean(r.choice(WARP,2))); c=np.cos(r.uniform(0,np.pi)); c=c if sign is None else sign*abs(c); t=np.clip((x["R"]/x["Rd"]/on-1)/.5,0,1.5); i=np.clip(x["inc"]+w*c*t,.2,np.pi-.2); return np.log(np.sin(i)/np.sin(x["inc"]))
    return f
def bar(a=.2,share=.6,b=1.3,always=None):
    """bar in a share of the galaxies: mean speed wrong by -a cos(2 phi) inside b disc lengths, fading over a further half length"""
    def f(x,A,r): on=r.uniform()<share; p=r.uniform(0,np.pi); s=-a*np.cos(2*p) if always is None else always*a; return on*s/(1+np.exp((x["R"]/x["Rd"]-b)/.12))
    return f
def stream(a=.045):
    """rings with non-circular motion of 4.5 % (Trachternach+ 2008) that changes sign over about one disc length"""
    def f(x,A,r): t=x["R"]/x["Rd"]; return a*np.sin(2*np.pi*t/r.uniform(1,3)+r.uniform(0,2*np.pi))
    return f
def efe(e,sc=0.):
    def f(x,A,r):
        import s39_phys as Z; K=__import__("s37_core") if "s37_core" in __import__("sys").modules else None
        if K is None: import sys; sys.path.insert(0,os.path.join(D.LANE,"..","SHO37_inner_discs")); import s37_core as K
        y,g=y0(x); return .5*np.log(K.efe(y,1.,e*np.exp(sc*r.normal())))
    return f
def scale(k,s): return lambda x,A,r:np.full(len(x["R"]),s*r.normal()*(.5*x["sD"] if k=="D" else x["ei"]/np.tan(max(x["inc"],.05))))
def tilt(s): return lambda x,A,r:s*np.log(np.clip(x["R"]/x["Rd"]/2,.3,4))
def tot(*fs): return lambda x,A,r:sum(f(x,A,r) for f in fs)
def beamfac(sc,only="C",f=1.):
    """corrected curves still blurred at a share sc of their beam"""
    d={}
    def b(x):
        if x["n"] not in d: P=dict(F.P[x["n"]]); s=P["scale"].copy(); s[np.isin(P["cls"],list(only))]=sc; P["scale"]=s; P["beam"]=P["beam"]*f; d[x["n"]]=C.matrix(x,D.base(x["n"]).k,P)
        return d[x["n"]]
    return b
DRIFT_YES=("CamB","NGC3741","UGC04483","NGC4068","NGC6789","NGC7793"); DRIFT_MAYBE=("UGCA442",)   # DRIFT_TABLE.tsv, set A
def four(x,A,r):
    """galaxies whose published curve already contains the correction for random motion: the analysis takes it off a second time"""
    return rnd(None,None)(x,A,r) if x["n"] in DRIFT_YES+DRIFT_MAYBE else np.zeros(len(x["R"]))
