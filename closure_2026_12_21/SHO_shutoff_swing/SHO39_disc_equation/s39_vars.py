"""SHO39 exploration on set A only: which variable does the misfit follow? Each template enters ln g with a free amplitude, alone and together with T. s39_vars.py ZONE | print"""
import sys,json,numpy as np, s39_fit as F
C=F.C; KPC=F.KPC; G=4.30091e-6
def yb(x,i,j): a=np.exp(C.AN[j])*KPC; g=np.maximum(x["g"]+x["d"]*np.exp(C.UN[i])/.5+x["b"]*np.exp(C.UN[i])/.5,1e-6)/x["R"]; return g/a,g,a
def tabf(f): return lambda x:np.array([[f(x,i,j) for j in range(5)] for i in range(5)])
nu=lambda y:.5+np.sqrt(.25+1/y)
def sheet(x,i): return 2*np.pi*G*(np.maximum(x["gas"],0)+np.exp(C.UN[i])*x["star"])*1e6           # pull of the sheet itself, (km/s)^2/kpc
def bm(c): return tabf(lambda x,i,j:np.log(nu(np.sqrt(yb(x,i,j)[0]**2+c*(sheet(x,i)/yb(x,i,j)[2])**2))/nu(yb(x,i,j)[0])))
def edge(x):
    """Newton's pull at R of exponential gas beyond the last point (starting at the last surface density, length R_last/4), thin rings, as d ln g_N times the law's slope"""
    R=x["R"]; s0=x["gas"][-1]*1e6; h=R[-1]/4; rr=R[-1]*np.linspace(1.02,3,60); dm=2*np.pi*rr*s0*np.exp(-(rr-R[-1])/h)*(rr[1]-rr[0]); th=np.linspace(0,np.pi,181)[:-1]+np.pi/360; d=np.zeros(len(R))
    for q,m in zip(rr,dm): s2=R[:,None]**2+q*q-2*R[:,None]*q*np.cos(th)+(.05*q)**2; d+=G*m*((R[:,None]-q*np.cos(th))/s2**1.5).mean(1)
    return d
def slope(y): r=np.sqrt(.25+1/y); return 1-(1/y)/(2*r*(.5+r))
T=lambda x:x["T"]
VAR={"ln R/Rd":tabf(lambda x,i,j:np.log(x["R"]/x["Rd"])),"ln R (kpc)":tabf(lambda x,i,j:np.log(x["R"])),"R/R_last":tabf(lambda x,i,j:x["R"]/x["R"][-1]),"(R/R_last)^4":tabf(lambda x,i,j:(x["R"]/x["R"][-1])**4),"ln y":tabf(lambda x,i,j:np.log(yb(x,i,j)[0])),
     "gas share of pull":tabf(lambda x,i,j:np.clip(x["g"]/x["R"]/yb(x,i,j)[1],-1,1)),"sheet/pull":tabf(lambda x,i,j:np.minimum(sheet(x,i)/yb(x,i,j)[1],3)),"thin-sheet rule":bm(1.),"vertical motion rule":bm(1/3.),"gas beyond the edge":tabf(lambda x,i,j:slope(yb(x,i,j)[0])*edge(x)/yb(x,i,j)[1])}
if __name__=="__main__":
    if sys.argv[1]!="print":
        z=sys.argv[1]; N=F.names("A"); r={}; S=F.build(N,cut=F.ZONE[z]); a=F.fit(S); b=F.fit(S,A=[0.]); r["T alone"]=dict(a=[a["val"][1],a["err"][1]],gain=b["f"]-a["f"])
        for n,f in VAR.items(): S=F.build(N,tabs=[T,f],cut=F.ZONE[z]); u=F.fit(S,A=[0.,None]); v=F.fit(S,A=[None,None]); r[n]=dict(c=[u["val"][1],u["err"][1]],gain=b["f"]-u["f"],cT=[v["val"][1],v["err"][1]],c2=[v["val"][2],v["err"][2]],both=b["f"]-v["f"])
        json.dump(r,open(f"parts/vars_{z}.json","w"),indent=1)
    else:
        for z in F.ZONE:
            r=json.load(open(f"parts/vars_{z}.json")); t=r.pop("T alone"); print(f"{z}: T alone {t['a'][0]:+.2f} +- {t['a'][1]:.2f}, gain over round {t['gain']:.0f}")
            for n,v in r.items(): print(f"   {n:22s} alone {v['c'][0]:+.3f} +- {v['c'][1]:.3f}, gain {v['gain']:.0f} | with T: T {v['cT'][0]:+.2f} +- {v['cT'][1]:.2f}, it {v['c2'][0]:+.3f} +- {v['c2'][1]:.3f}, gain {v['both']:.0f}")
