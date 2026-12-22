"""SHO39 exploration, set A: physically computed causes for the outer decline. Templates in ln g (value 1 = the stated physical size), each alone and with T. s39_phys.py make K | run SEL ZONE | print"""
import os,sys,json,numpy as np, s39_fit as F, s39_vars as W
C=F.C; T=W.T; tab=W.tabf; yb=W.yb; sl=W.slope; nu=W.nu; G=W.G; H=os.path.dirname(os.path.abspath(__file__))
def ringpull(R,Re,sig,h):
    """in-plane pull at R of rings (edges Re, surface density sig in Msun/pc^2, constant inside a ring), scale height h(R) for a sech^2 layer, by direct sums"""
    g=np.zeros(len(R)); th=(np.arange(240)+.5)/240*np.pi; ct=np.cos(th); zq=np.arctanh((np.arange(12)+.5)/12)
    for a,b,s in zip(Re[:-1],Re[1:],sig):
        m=8; rr=a+(np.arange(m)+.5)/m*(b-a); dr=(b-a)/m
        for r in rr:
            hz=max(h(r),1e-3)*zq; k=2*r*dr*s*1e6*G*np.pi*np.mean((R[:,None,None]-r*ct[None,:,None])/(R[:,None,None]**2+r*r-2*R[:,None,None]*r*ct[None,:,None]+hz[None,None,:]**2+(.15*dr)**2)**1.5,axis=(1,2)); g+=k
    return g
def make(n):
    f=os.path.join(H,"cache","gas_"+n+".npz")
    if os.path.exists(f): return
    x=F.NM[n]; R=x["R"]; sg=x["gas"]; Re=np.concatenate([[0],np.sqrt(R[1:]*R[:-1]),[R[-1]+(R[-1]-np.sqrt(R[-1]*R[-2]) if len(R)>1 else .1*R[-1])]]); hR=max(R[-1]/4,1e-3); Rx=np.linspace(Re[-1],Re[-1]+6*hR,25); sx=sg[-1]*np.exp(-((Rx[1:]+Rx[:-1])/2-R[-1])/hR)
    thin=ringpull(R,Re,sg,lambda r:.03); o=dict(thin=thin,flat3=ringpull(R,Re,sg,lambda r:.3),flare=ringpull(R,Re,sg,lambda r:.15+.08*r),ext=ringpull(R,Rx,sx,lambda r:.15+.05*r)); np.savez(f,**o)
def gas(k): 
    def f(x):
        z=np.load(os.path.join(H,"cache","gas_"+x["n"]+".npz")); d=(z[k]-z["thin"]) if k!="ext" else z["ext"]; return tab(lambda x_,i,j:sl(yb(x_,i,j)[0])*d/yb(x_,i,j)[1])(x)
    return f
def press(s):
    """rotation lost to random motion s km/s for the gas profile itself: V^2 = Vc^2 + s^2 dln(Sigma)/dln R, smoothed slope, exponential beyond"""
    def f(x):
        R=x["R"]; l=np.log(np.maximum(x["gas"],1e-3)); w=max(.25*R[-1],x["Rd"]); q=np.array([np.polyfit(R-r,l,1,w=np.exp(-((R-r)/w)**2/4))[0] for r in R]) if len(R)>3 else np.zeros(len(R)); return tab(lambda x_,i,j:np.clip(s*s*q*R/np.maximum(x["V"],15)**2,-1,.3))(x)
    return f
def sph(x):
    R=x["R"]; Re=np.concatenate([[0],np.sqrt(R[1:]*R[:-1]),[R[-1]]]); o=np.empty((5,5,len(R)))
    for i in range(5):
        s=(np.maximum(x["gas"],0)+np.exp(C.UN[i])*x["star"])*1e6; m=np.array([np.pi*(np.minimum(Re[1:],r)**2-np.minimum(Re[:-1],r)**2)@s for r in R]); b=x["b"]*np.exp(C.UN[i])/.5
        for j in range(5): y,g,a=yb(x,i,j); o[i,j]=sl(y)*np.log(np.maximum(G*m/R**2+b/R,.05*g)/g)
    return o
def efe(e): 
    sys.path.insert(0,os.path.join(H,"..","SHO37_inner_discs")); import s37_core as K
    return tab(lambda x,i,j:np.log(K.efe(yb(x,i,j)[0],1.,e)))
def gslope(x): R=x["R"]; return tab(lambda x_,i,j:np.gradient(np.log(yb(x_,i,j)[1]),np.log(R)) if len(R)>2 else np.zeros(len(R)))(x)
def lawbin(m):
    nd=np.log([.01,.03,.1,.3,1,3,10]); return tab(lambda x,i,j:np.interp(np.clip(np.log(yb(x,i,j)[0]),nd[0],nd[-1]),nd,np.eye(7)[m]))
def Tq(x): return np.load(os.path.join(C.TAB,x["n"]+".npz"))["Tq"]*F.LN
V3={"gas layer 0.3 kpc thick":gas("flat3"),"flaring gas layer":gas("flare"),"gas beyond the last point":gas("ext"),"random motion 8 km/s":press(8.),"gas mass +100 %":tab(lambda x,i,j:sl(yb(x,i,j)[0])*np.clip(x["g"]/x["R"]/yb(x,i,j)[1],-1,1)),"law reads enclosed mass":sph,"external field 0.01":efe(.01),"external field 0.03":efe(.03),"local slope of Newton's pull":gslope,"quasi-linear T instead":Tq,"vertical motion rule":W.bm(1/3.)}
SEL={"all":lambda n:True,"to 65":lambda n:np.degrees(F.NM[n]["inc"])<=65}
if __name__=="__main__":
    N=F.names("A")
    if sys.argv[1]=="make":
        for n in F.names("ABX")[int(sys.argv[2])::8]: make(n)
    elif sys.argv[1]=="run":
        g=[n for n in N if SEL[sys.argv[2]](n)]; z=sys.argv[3]; r={}
        for n,f in V3.items(): S=F.build(g,tabs=[T,f],cut=F.ZONE[z]); b=F.fit(S,A=[0.,0.])["f"]; u=F.fit(S,A=[0.,None]); v=F.fit(S,A=[None,None]); r[n]=dict(c=[u["val"][1],u["err"][1]],gain=b-u["f"],cT=[v["val"][1],v["err"][1]],c2=[v["val"][2],v["err"][2]],both=b-v["f"])
        t=F.fit(S,A=[None,0.]); r["T alone"]=dict(c=[t["val"][1],t["err"][1]],gain=b-t["f"],n=t["n"])
        S=F.build(g,tabs=[T]+[lawbin(m) for m in (0,1,2,4,5,6)],cut=F.ZONE[z]); b=F.fit(S,A=[0.]*7)["f"]; Q=[None,None,None,None] + ([None,None,None] if z!="beyond" else [None,0.,0.]); u=F.fit(S,la=F.L0,A=[0.]+Q[1:]); v=F.fit(S,la=F.L0,A=Q); r["free law in 6 steps of y"]=dict(c=[0,0],gain=b-u["f"],cT=[v["val"][0],v["err"][0]],c2=[0,0],both=b-v["f"],steps=[round(q,3) for q in u["val"]],e=[round(q,3) for q in u["err"]])
        json.dump(r,open(f"parts/phys_{sys.argv[2].replace(' ','')}_{z}.json","w"),indent=1)
    else:
        for s in SEL:
            for z in ("beyond","whole","inside"):
                r=json.load(open(f"parts/phys_{s.replace(' ','')}_{z}.json")); t=r.pop("T alone"); print(f"{s} {z}: T alone {t['c'][0]:+.2f} +- {t['c'][1]:.2f}, gain {t['gain']:.0f} ({t['n']} gal)")
                for n,v in r.items(): print(f"   {n:30s} alone {v['c'][0]:+.2f} +- {v['c'][1]:.2f}, gain {v['gain']:.0f} | T {v['cT'][0]:+.2f} +- {v['cT'][1]:.2f} with it {v['c2'][0]:+.2f} +- {v['c2'][1]:.2f}, gain {v['both']:.0f}"+(f"  {v['steps']} {v['e']}" if "steps" in v else ""))
