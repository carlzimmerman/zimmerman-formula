"""SHO39 exploration, set A: is the slope with radius in the baryons or in the law's extra pull? Templates in ln g, each with a free amplitude. s39_side.py ZONE | shape ZONE | who | print"""
import sys,json,numpy as np, s39_fit as F, s39_vars as W
C=F.C; T=W.T; tab=W.tabf; yb=W.yb; s_=lambda x,i,j:W.slope(yb(x,i,j)[0]); lr=lambda x:np.log(x["R"]/x["Rd"])
def share(x,i,j,q):
    g=yb(x,i,j)[1]*x["R"]; m=np.exp(C.UN[i])/.5; return np.clip({"star":x["d"]*m,"bulge":x["b"]*m,"gas":x["g"]}[q]/g,-1,1)
V2={"slope, any cause":tab(lambda x,i,j:lr(x)),"slope in all baryons":tab(lambda x,i,j:s_(x,i,j)*lr(x)),"slope in disc stars":tab(lambda x,i,j:s_(x,i,j)*share(x,i,j,"star")*lr(x)),"slope in gas":tab(lambda x,i,j:s_(x,i,j)*share(x,i,j,"gas")*lr(x)),
    "slope in the extra pull (a0)":tab(lambda x,i,j:(1-s_(x,i,j))*lr(x)),"Newtonian part only":tab(lambda x,i,j:(yb(x,i,j)[0]/(yb(x,i,j)[0]+.3))*lr(x)),"slow gas: -(8 km/s / V)^2 R/Rd":tab(lambda x,i,j:-(8/np.maximum(x["V"],8))**2*x["R"]/x["Rd"])}
_x=np.geomspace(1e-6,1e6,24001)
def nun(y,n): return np.exp(np.interp(np.log(y),np.log(_x*_x/(1+_x**n)**(1/n)),np.log((1+_x**n)**(1/n)/_x)))
V2["sharper law (n = 1.5)"]=tab(lambda x,i,j:np.log(nun(yb(x,i,j)[0],1.5)/W.nu(yb(x,i,j)[0]))); V2["law of the RAR papers"]=tab(lambda x,i,j:np.log(1/(1-np.exp(-np.sqrt(yb(x,i,j)[0])))/W.nu(yb(x,i,j)[0])))
ND=np.log([.15,.3,.5,.75,1,1.5,2,3,4.5,7,12])
def hat(m): return tab(lambda x,i,j:np.interp(np.clip(lr(x),ND[0],ND[-1]),ND,np.eye(len(ND))[m]))
if __name__=="__main__":
    m=sys.argv[1]; N=F.names("A")
    if m in F.ZONE:
        r={}; S=F.build(N,cut=F.ZONE[m]); b=F.fit(S,A=[0.])["f"]
        for n,f in V2.items(): S=F.build(N,tabs=[T,f],cut=F.ZONE[m]); u=F.fit(S,A=[0.,None]); v=F.fit(S,A=[None,None]); r[n]=dict(c=[u["val"][1],u["err"][1]],gain=b-u["f"],cT=[v["val"][1],v["err"][1]],both=b-v["f"])
        S=F.build(N,tabs=[V2["slope in disc stars"],V2["slope in the extra pull (a0)"],V2["slope in gas"]],cut=F.ZONE[m]); v=F.fit(S,A=[None]*3); r["three at once: stars, extra pull, gas"]=dict(three=v["val"][1:],err=v["err"][1:],gain=b-v["f"]); json.dump(r,open(f"parts/side_{m}.json","w"),indent=1)
    elif m=="shape":
        ref=6; z0=F.ZONE[sys.argv[2]]; h=np.concatenate([lr(x)[C.used(x)&(z0(x) if z0 else True)] for x in C.RAW if x["n"] in N]); K=[k for k in range(len(ND)) if k!=ref and (np.interp(np.clip(h,ND[0],ND[-1]),ND,np.eye(len(ND))[k])>.3).sum()>12]; S=F.build(N,tabs=[hat(k) for k in K],cut=F.ZONE[sys.argv[2]]); b=F.fit(S,A=[0.]*len(K))["f"]; v=F.fit(S,A=[None]*len(K)); json.dump(dict(nodes=[float(np.exp(ND[k])) for k in K],val=[q/2 for q in v["val"][1:]],err=[q/2 for q in v["err"][1:]],gain=b-v["f"],a0=float(np.exp(v["val"][0])*1e10)),open(f"parts/shape_{sys.argv[2]}.json","w"))
    elif m=="who":
        f=V2["slope, any cause"]; r={}; B=[x for x in C.RAW if x["n"] in N]; med=lambda q:np.median([q(x) for x in B]); fg=lambda x:np.mean(share(x,2,2,"gas")[x["R"]<2*x["Rd"]]) if (x["R"]<2*x["Rd"]).any() else 1; yy=lambda x:np.median(yb(x,2,2)[0][x["R"]<2*x["Rd"]]) if (x["R"]<2*x["Rd"]).any() else 0
        f=V2[sys.argv[2]] if len(sys.argv)>2 else f; sub={"all":lambda x:True,"high acceleration half":lambda x,m=med(yy):yy(x)>=m,"low acceleration half":lambda x,m=med(yy):yy(x)<m,"with a bulge":lambda x:x["b"].max()>0,"no bulge":lambda x:x["b"].max()==0,"inclination above 65":lambda x:np.degrees(x["inc"])>65,"inclination below 65":lambda x:np.degrees(x["inc"])<=65}
        for n,c in sub.items():
            g=[x["n"] for x in B if c(x)]
            for cl in (("SCU",) if n!="all" else ("SCU","S","C","U")):
                S=F.build(g,tabs=[T,f],cut=F.IN,cls=cl)
                if len(S)<6: continue
                b=F.fit(S,A=[0.,0.]); u=F.fit(S,A=[0.,None]); t=F.fit(S,A=[None,0.]); d=np.array(b["each"])-np.array(u["each"]); i=np.argsort(-d); r[f"{n} {cl if n=='all' else ''}"]=dict(c=[u["val"][1],u["err"][1]],gain=b["f"]-u["f"],gT=b["f"]-t["f"],n=len(S),top=[(u["names"][k],round(float(d[k]),1)) for k in i[:8]],better=int((d>0).sum()))
        json.dump(r,open("parts/who.json","w"),indent=1)
    else:
        for z in F.ZONE:
            print(z)
            for n,v in json.load(open(f"parts/side_{z}.json")).items():
                if "three" in v: print(f"   {n}: "+", ".join(f"{a:+.2f} +- {e:.2f}" for a,e in zip(v["three"],v["err"]))+f"  gain {v['gain']:.0f}")
                else: print(f"   {n:34s} {v['c'][0]:+.3f} +- {v['c'][1]:.3f}, gain {v['gain']:.0f} | with T: T {v['cT'][0]:+.2f} +- {v['cT'][1]:.2f}, gain {v['both']:.0f}")
        for z in F.ZONE: s=json.load(open(f"parts/shape_{z}.json")); print("free shape",z,f"gain {s['gain']:.0f}, a0 {s['a0']:.2f}: ln V relative to 2 lengths  "+"  ".join(f"{n:.2f}:{v:+.3f}({e:.3f})" for n,v,e in zip(s["nodes"],s["val"],s["err"])))
        for n,v in json.load(open("parts/who.json")).items(): print(f"   inside, {n:26s} slope {v['c'][0]:+.3f} +- {v['c'][1]:.3f}, gain {v['gain']:.0f} (T: {v['gT']:.0f}), {v['better']} of {v['n']} better; top {v['top'][:6]}")
