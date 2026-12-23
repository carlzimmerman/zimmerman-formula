from core import *
from scipy.special import gammainc, gamma
out={}
gal=[q for q in S0 if use(q,"main")]; n=len(gal)
m,x,ye,yi=table(gal,"law_canonical"); d=ye-yi
s0=slope(m,x,d)
# same galaxies, other inside
for v in ("e3","e8","e6","e7"):
    g2=[q for q in gal if use(q,v)]
    a=slope(*(lambda t:(t[0],t[1],t[2]-t[3]))(list(table(g2,"law_canonical","main"))))
    b=slope(*(lambda t:(t[0],t[1],t[2]-t[3]))(list(table(g2,"law_canonical",v))))
    print("same galaxies as",v,len(g2),"main inside",a.round(4),"-> variant inside",b.round(4)); out["same_"+v]=[a,b]
beam=np.array([math.sqrt(q["bmaj"]*q["bmin"]) for q in gal]); rs=np.array([q["rs"] for q in gal]); rl=np.array([q["R"][-1] for q in gal])
rin=np.array([np.median(q["R"][window(q,"main")[0]]) for q in gal]); ser=np.array([q["sersic"] for q in gal]); nr=np.array([len(q["R"]) for q in gal])
dI=np.array([abs(q["INC"][-1]-np.median(q["INC"][window(q,"main")[0]])) for q in gal])
dP=np.array([abs((q["PA"][-1]-np.median(q["PA"][window(q,"main")[0]])+180)%360-180) for q in gal])
C={"log beam/Rd":np.log10(beam/rs),"log rin/beam":np.log10(rin/beam),"rings":np.log10(nr),"sersic n":np.log10(np.clip(ser,.3,6)),"log rlast/Rd":np.log10(rl/rs),"log rin/Rd":np.log10(rin/rs),"log rlast/rin":np.log10(rl/rin),"tilt change":np.minimum(dI,15)/10,"PA change":np.minimum(dP,40)/40,"cos tilt":np.cos(np.radians([q["inc"] for q in gal])),"log D":np.log10([q["D"] for q in gal]),"colour":np.array([q["gr"] for q in gal])}
def z(c): return c-c.mean()
print("covariate: slope of cov on x (own level per mass) | slope of d on cov at fixed mass | x-slope of d with cov in the fit | change")
for k,c in C.items():
    sx=slope(m,x,c); sd=slope(m,c,d); sw=slope(m,x,d,cov=[z(c)])
    es=boot(m,x,c,n=150)[0]; ed=boot(m,c,d,n=150)[0]; e3=boot(m,x,d,n=150,cov=[z(c)])[0]
    print("%-14s %+.3f +- %.3f | %+.4f +- %.4f | %+.4f +- %.4f | %+.4f"%(k,sx,es,sd,ed,sw,e3,sw-s0),flush=True); out[k]=[sx,es,sd,ed,sw,e3]
allc=[z(C[k]) for k in ("log beam/Rd","sersic n","log rlast/Rd","log rin/Rd")]
print("all four size/beam/bulge covariates in:",slope(m,x,d,cov=allc).round(4),"+-",round(boot(m,x,d,n=150,cov=allc)[0],4))
q0=(dI<=3)&(dP<=5); print("steady tilt and angle only: n",q0.sum(),slope(m[q0],x[q0],d[q0]).round(4)," warped: n",(~q0).sum(),slope(m[~q0],x[~q0],d[~q0]).round(4))
for nm,c in (("beam/Rd",C["log beam/Rd"]),("rlast/Rd",C["log rlast/Rd"]),("sersic",C["sersic n"])):
    h=c>np.median(c); print("halves by",nm,"low:",slope(m[~h],x[~h],d[~h]).round(4),"high:",slope(m[h],x[h],d[h]).round(4))
hx=x>np.median(x); print("x above/below middle of the sample; median log rlast/Rd",np.median(C["log rlast/Rd"][hx]).round(2),np.median(C["log rlast/Rd"][~hx]).round(2)," sersic",np.median(ser[hx]).round(2),np.median(ser[~hx]).round(2)," beam/Rd",np.median((beam/rs)[hx]).round(2),np.median((beam/rs)[~hx]).round(2))
# bulge: Sersic light instead of plain disc
def sersic_v2(R,re,nn):
    b=2*nn-1/3+0.009876/nn
    g=np.concatenate([[0],np.geomspace(re*1e-3,re*25,260)]); S=np.exp(-b*((g/re)**(1/nn)-1)); S[-1]=0; S[0]=S[1]
    M=nodes_mass(g,S); return lin_disc(R,g,S)/M        # per unit mass, G/arcsec
def withfac(fn):
    for q in gal: q["vs_fac"]=fn(q)
    t=list(table(gal,"law_canonical")); s=slope(t[0],t[1],t[2]-t[3]); a=slope(t[0],t[1],t[2]); b=slope(t[0],t[1],t[3])
    for q in gal: q["vs_fac"]=None
    return s,a,b
base=lambda q: freeman(q["R"],1.0,q["rs"])
print("types: sersic n 16,50,84",np.percentile(ser,[16,50,84]).round(2))
r1=withfac(lambda q: sersic_v2(q["R"],q["re"],1.0)/base(q)); print("plain disc with the atlas half-light size as is (Rd=0.596 re): d, edge, inside",np.round(r1,4))
r2=withfac(lambda q: sersic_v2(q["R"],q["re"],float(np.clip(q["sersic"],.5,6)))/base(q)); print("atlas Sersic light, thin:",np.round(r2,4))
def bulge(q):
    B=float(np.clip((np.clip(q["sersic"],1,4)-1)/3*0.6,0,0.6)); R=q["R"]
    return (1-B)+B*(G/R)/base(q)     # a point-like bulge of share B, disc unchanged
r3=withfac(bulge); print("point bulge, share 0 at n=1 to 0.6 at n=4:",np.round(r3,4))
out["bulge"]=dict(plain=r1,sersic=r2,point=r3)
json.dump(out,open("attack2.json","w"),indent=1,default=float)
