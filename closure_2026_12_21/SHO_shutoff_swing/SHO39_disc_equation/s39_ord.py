"""SHO39: the two ordinary effects missing from SPARC's mass models, computed from the gas profile and one number, the random speed s of the gas (km/s). No observed rotation speed is used.
(1) thickness: vertical balance of an isothermal layer, h^2 [4 pi G (rho_stars + Sigma_g / (sqrt(2 pi) h)) + (Vc^2 - Vb^2)/R^2] = s^2, Gaussian layer; the pull is averaged over the layer (source and tracer both spread: sqrt(2) h).
(2) random motion: V^2 = Vc^2 + s^2 dln(Sigma_g)/dln R. Vc from the round relation with catalogue values. Table in ln g, amplitude fixed at 1.
s39_ord.py make K | run SET SAMPLE | print SET"""
import os,sys,json,numpy as np
from scipy.special import erfinv
import s39_fit as F, s39_vars as W
C=F.C; T=W.T; yb=W.yb; nu=W.nu; sl=W.slope; G=W.G; H=os.path.dirname(os.path.abspath(__file__)); VAR=("10","8","12","half10","double10")
def pull(R,Re,sig,h,c=np.sqrt(2)):
    """in-plane pull of rings with constant surface density inside each ring, Gaussian layer of width c h(r)"""
    g=np.zeros(len(R)); ct=np.cos((np.arange(240)+.5)/240*np.pi); q=np.sqrt(2)*erfinv((np.arange(12)+.5)/12)
    for a,b,s,hh in zip(Re[:-1],Re[1:],sig,h):
        m=8; rr=a+(np.arange(m)+.5)/m*(b-a); dr=(b-a)/m; hz=max(c*hh,2e-3)*q
        for r in rr: g+=2*np.pi*r*dr*s*1e6*G*np.mean((R[:,None,None]-r*ct[None,:,None])/(R[:,None,None]**2+r*r-2*R[:,None,None]*r*ct[None,:,None]+hz[None,None,:]**2+(.15*dr)**2)**1.5,axis=(1,2))
    return g
def height(x,s):
    R=x["R"]; zd=.196*x["Rd"]**.633; y,g,a=yb(x,2,2); Vc=nu(y)*g*R; K0=4*np.pi*G*.5*x["star"]*1e6/(2*zd)+np.maximum(Vc-g*R,0)/R**2+x["b"]/R**2; k1=4*np.pi*G*np.maximum(x["gas"],0)*1e6/np.sqrt(2*np.pi); return (-k1+np.sqrt(k1**2+4*K0*s*s))/(2*K0)
def edges(R): e=np.sqrt(R[1:]*R[:-1]); return np.concatenate([[0],e,[R[-1]+(R[-1]-e[-1] if len(e) else .1*R[-1])]])
def make(n):
    f=os.path.join(H,"cache","ord_"+n+".npz")
    if os.path.exists(f): return
    x=F.NM[n]; R=x["R"]; Re=edges(R); sg=x["gas"]; thin=pull(R,Re,sg,np.full(len(R),1e-3)); o=dict(thin=thin)
    for s in (8,10,12): h=height(x,float(s)); o[f"h{s}"]=h; o[f"d{s}"]=pull(R,Re,sg,h)-thin
    h=o["h10"]; o["dmid"]=pull(R,Re,sg,h,1.)-thin; o["dhalf"]=pull(R,Re,sg,h/2)-thin; o["ddouble"]=pull(R,Re,sg,2*h)-thin; np.savez(f,**o)
def gradln(x,q,w=None):
    """dln q/dln R, local straight line in R with a Gaussian weight"""
    R=x["R"]; l=np.log(np.maximum(q,1e-3))
    if len(R)<4: return np.zeros(len(R))
    w=max(.25*R[-1],x["Rd"]) if w is None else w; return np.array([np.polyfit(R-r,l,1,w=np.exp(-((R-r)/w)**2/4))[0] for r in R])*R
def ord_(v="10",thick=1.,rand=1.):
    s=float("".join(c for c in v if c.isdigit())); key={"half10":"dhalf","double10":"ddouble"}.get(v,f"d{int(s)}")
    def f(x):
        z=np.load(os.path.join(H,"cache","gas2_"+x["n"]+".npz")); d=z[key]; p=s*s*gradln(x,x["gas"]); return W.tabf(lambda x_,i,j:thick*sl(yb(x_,i,j)[0])*np.clip(d/yb(x_,i,j)[1],-.5,.5)+rand*np.log(np.clip(1+p/(nu(yb(x_,i,j)[0])*yb(x_,i,j)[1]*x_["R"]),.5,1.2)))(x)
    return f
DONE=("CamB","NGC3741","NGC4068","NGC6789","NGC7793","UGC04483","UGCA442","DDO161","ESO444-G084","NGC3109","KK98-251")        # published curve already corrected for random motion (yes or probable), from the papers: D1_data_red_team/DRIFT_TABLE.tsv
def ordfix(v="10",thick=1.,rand=1.):
    """ord_ without the random-motion term where the published curve already contains that correction; used by the one-time tests"""
    a,b=ord_(v,thick,rand),ord_(v,thick,0.); return lambda x:b(x) if x["n"] in DONE else a(x)
CLEAN=lambda x:(x["R"]>=2*x["Rd"])|(np.degrees(x["inc"])<=65); LOW=lambda x:np.full(len(x["R"]),np.degrees(x["inc"])<=65)
SAM={"clean":CLEAN,"clean inside":lambda x:LOW(x)&F.IN(x),"beyond":F.OUT,"beyond to 65":lambda x:LOW(x)&F.OUT(x),"to 65":LOW,"edge-on inside":lambda x:(~LOW(x))&F.IN(x)}
if __name__=="__main__":
    if sys.argv[1]=="make":
        for n in F.names("ABX")[int(sys.argv[2])::8]: make(n)
    elif sys.argv[1]=="run":
        import s39_side as D; SL=D.V2["slope in disc stars"]; st,sm=sys.argv[2],sys.argv[3]; g=F.names(st); r={}
        for nm,f in [("none",ord_("10",0.,0.)),("both, 10 km/s",ord_("10")),("thickness only",ord_("10",1.,0.)),("random motion only",ord_("10",0.,1.)),("both, 8",ord_("8")),("both, 12",ord_("12")),("layer half as thick",ord_("half10")),("layer twice as thick",ord_("double10"))]:
            S=F.build(g,tabs=[T,f,SL],cut=SAM[sm]); a=F.fit(S,A=[None,1.,0.]); b=F.fit(S,A=[0.,1.,0.])["f"]; c=F.fit(S,A=[1.,1.,0.])["f"]; d=F.fit(S,A=[None,1.,None]); r[nm]=dict(A=[a["val"][1],a["err"][1]],round=b,field=c,best=a["f"],n=a["n"],pts=a["pts"],a0=float(np.exp(a["val"][0])*1e10),slope=[d["val"][2],d["err"][2]],As=[d["val"][1],d["err"][1]],fs=d["f"])
            if nm in ("none","both, 10 km/s"):
                for fn,la in (("can",F.L0),("alt",F.LALT)): q=F.fit(S,la=la,A=[None,1.,0.]); r[nm][fn]=[q["val"][0],q["err"][0]]
                if nm!="none": q=F.fit(S,A=[None,None,0.]); r[nm]["amp"]=[q["val"][2],q["err"][2],q["val"][1],q["err"][1]]
        json.dump(r,open(f"parts/ord2_{st}_{sm.replace(' ','')}.json","w"),indent=1)
    else:
        for sm in SAM:
            r=json.load(open(f"parts/ord2_{sys.argv[2]}_{sm.replace(' ','')}.json")); z=r["none"]["round"]; print(f"SET {sys.argv[2]} {sm}: {r['none']['n']} galaxies, {r['none']['pts']} points")
            for n,v in r.items(): print(f"   {n:22s} A {v['A'][0]:+.2f} +- {v['A'][1]:.2f}"+(f" (can {v['can'][0]:+.2f}, alt {v['alt'][0]:+.2f})" if "can" in v else " "*24)+f" | better than plain round by: round {z-v['round']:+.0f}, action {z-v['field']:+.0f} | action minus round {v['field']-v['round']:+.0f} | a0 {v['a0']:.2f} | with star slope {v['slope'][0]:+.2f} +- {v['slope'][1]:.2f}: A {v['As'][0]:+.2f} +- {v['As'][1]:.2f}"+(f" | size of the effect if free {v['amp'][0]:+.2f} +- {v['amp'][1]:.2f}, A {v['amp'][2]:+.2f} +- {v['amp'][3]:.2f}" if "amp" in v else ""))
