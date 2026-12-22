"""attack: real halos in place of the law's smoothed cloud; what other pictures read; streaming, pressure, beam, smoothing; three-way split"""
from mass import *
import sys,json
part=sys.argv[1]; kern=sys.argv[2] if len(sys.argv)>2 else "exp"; foot=sys.argv[3] if len(sys.argv)>3 else "canonical"
G=load(); A=A0[foot]; a=a0kms(A); MM=pickle.load(open("mass.pkl","rb")); H=pickle.load(open("halos.pkl","rb")); OUT={}
NZ={"exp":(1e-3,.119,5.),"m32":(1e-3,.144,.977)}[kern]; X0=np.log(NZ); KW=dict(kernel=kern)
def save(): json.dump(OUT,open("att3_%s_%s_%s.json"%(part,kern,foot),"w"),indent=1,default=float)
def go(tag,S,lead=True,**k):
    F=fit(S,fast=True,x0=X0,**k); R,infl=summarize(S,F); R["p"]=[float(v) for v in F["p"]]
    cs,_,_=robust(S,F); R["ep"]=[float(v) for v in np.sqrt(np.diag(cs))[:len(F["p"])]]; R["lead"]=float("nan")
    if lead and k.get("coef") is None:
        F1=fit(S,fix_t=1.0,x0=F["x"],fast=True); F0=fit(S,fix_t=0.0,x0=F["x"],fast=True); R["lead"]=2*(F1["lnL"]-F0["lnL"]); R["q0"]=F0["p"][0]; R["q1"]=F1["p"][0]; R["lnL0"]=F0["lnL"]; R["lnL1"]=F1["lnL"]
    OUT[tag]=R; save()
    print("%-28s N%4d lnL %.1f q %.2f t %+.2f +- %.2f (h %.2f) z0 %.2f z1 %.2f %s"%(tag,R["ngal"],R["lnL"],R["q"],R["t"],R["se"],R["se_hess"],R["z0"],R["z1"],R["word"]),"lead %.1f"%R["lead"],"p",np.round(F["p"],2),"+-",np.round(R["ep"],2),flush=True); return F
def halocurve(kind):
    def f(g,A,ms=1.,mg=1.,degc=2):
        b=np.maximum(bary(g,ms,mg),1e-3); Sx=0.5*np.log(b+np.maximum(H[kind][g["name"]][1],1e-3)); return np.array([Sx,0.5*np.log(lawV2(b,g["r"],A))-Sx])
    return f
def lin_reading(S,Y):
    """noise-free curves Y read by the main fit's weights (masses fixed): t and q by least squares"""
    S.setY(Y); GG,_=S.gram(*NZ); M=GG.sum(0); M2=M[1:3,1:3]; ab=np.linalg.solve(M2,M[1:3,0]); return ab[1]/ab[0],ab[0]
if part=="halo":
    go("cloud(main)",Sample(G,A,**KW))
    for kd in H: go("halo_"+kd,Sample(G,A,curvefun=halocurve(kd),**KW))
    # squeezed halo between the unsqueezed halo (t=0) and itself (t=1)
    def ac_nfw(g,A,ms=1.,mg=1.,degc=2):
        b=np.maximum(bary(g,ms,mg),1e-3); C=np.maximum(H["ac1.0"][g["name"]][1],1e-3); S0=.5*np.log(b+np.exp(poly_smooth(np.log(g["r"]),np.log(C),2))); return np.array([S0,.5*np.log(b+C)-S0])
    go("squeezed_vs_its_smooth",Sample(G,A,curvefun=ac_nfw,**KW))
if part=="read":
    S=Sample(G,A,**KW); C0=[curves(g,a) for g in G]
    def rd(tag,Y): t,q=lin_reading(S,Y); OUT["read_"+tag]=dict(t=t,q=q); save(); print("%-46s reads t %+.2f  q %.2f"%(tag,t,q),flush=True)
    rd("cloud itself",[c[0] for c in C0]); rd("law itself",[c[0]+c[1] for c in C0])
    for kd in H: rd("halo fitted to own speeds: "+kd,[halocurve(kd)(g,a)[0] for g in G])
    # NFW fitted to the law's own curve, then squeezed by smooth enclosed mass
    import copy
    for kd in ("nfw","ac1.0","ac0.6","burk"):
        Y=[]
        for g in G:
            h=dict(g); h["V"]=np.sqrt(lawV2(np.maximum(bary(g),1e-3),g["r"],a)); h["e"]=0.02*h["V"]; p,v2,c=fit_halo(h,MM[g["name"]],kd); Y.append(.5*np.log(np.maximum(bary(g),1e-3)+v2))
        rd("halo fitted to the law's curve: "+kd,Y)
    # round cloud held by the matter inside each radius
    rd("round cloud held by mass inside r",[.5*np.log(np.maximum(bary(g),1e-3)+(lambda bs:lawV2(bs,g["r"],a)-bs)(np.maximum(Gn*Mb(g,MM[g["name"]],g["r"])/g["r"],1e-3))) for g in G])
    def full(g,which):
        m=MM[g["name"]]; r=m["rf"]; b=np.maximum(.5*m["vd2"]+.7*m["vb2"]+m["gv2"],1.); V2=lawV2(b,r,a)
        if which=="law": return r,.5*np.log(V2)
        k=np.isin(r,g["r"]); x=np.log(r); xo=np.log(g["r"]); c=np.polyfit(xo-xo.mean(),np.log(lawV2(np.maximum(bary(g),1e-3),g["r"],a)-np.maximum(bary(g),1e-3)),2)
        return r,.5*np.log(b+np.exp(np.polyval(c,np.maximum(x,xo[0]-.7)-xo.mean())))
    def sig(g,r):
        m=MM[g["name"]]; s=np.interp(r,m["gn"],m["gs"]); mx=np.max(m["gs"])+1; return np.maximum(s,1e-3*mx)
    for which in ("cloud","law"):
        for bm in (0.3,0.6,1.0):
            for w in ("even","gas-weighted"):
                Y=[]
                for g in G:
                    r,l=full(g,which); V=np.r_[0,np.exp(l)]; R=np.r_[0,r]; f=np.linspace(-r[-1],r[-1]*1.3,1500); vv=np.interp(abs(f),R,V)*np.sign(f); wt=sig(g,abs(f)) if w!="even" else np.ones(len(f)); s=bm*g["Rd"]/2.355
                    K=np.exp(-.5*((g["r"][:,None]-f[None,:])/s)**2)*wt; Y.append(np.log(np.maximum((K*vv).sum(1)/K.sum(1),1.)))
                rd("%s seen through a beam of %.1f Rd, %s"%(which,bm,w),Y)
        Y=[]
        for g in G:
            r,l=full(g,which); V=np.exp(l); V3=V.copy(); V3[1:-1]=(V[:-2]+V[1:-1]+V[2:])/3 if len(V)>2 else V[1:-1]; Y.append(np.log(np.interp(g["r"],r,V3)))
        rd(which+" smoothed over three points",Y)
        for cs in (8.,):
            Y=[]
            for g in G:
                r,l=full(g,which); xx=np.log(g["r"]); f=np.linspace(-.15,.15,7); ls=np.array([np.log(sig(g,g["r"]*np.exp(d))) for d in f]); sl=np.polyfit(f,ls,1)[0]; V2=np.exp(2*np.interp(g["r"],r,l)); Y.append(.5*np.log(np.maximum(V2+cs**2*np.clip(sl,-8,8),.2*V2)))
            rd(which+" with gas pressure, 8 km/s",Y)
if part=="stream":
    S=Sample(G,A,**KW)
    def slope(g,which):
        m=MM[g["name"]]; f=np.linspace(-.15,.15,7); n,s=(m["gn"],m["gs"]) if which=="gas" else (m["sn"],m["ss"]); mx=np.max(s)+1
        ls=np.array([np.log(np.maximum(np.interp(g["r"]*np.exp(d),n,s),1e-2*mx)) for d in f]); return np.clip(np.polyfit(f,ls,1)[0],-8,8),ls[3]
    SL={g["name"]:(slope(g,"star"),slope(g,"gas")) for g in G}
    def cur(cols):
        def f(g,A,ms=1.,mg=1.,degc=2):
            B=list(curves(g,A,ms,mg,degc)); (ds,s),(dg,sg)=SL[g["name"]]; V=.5*np.log(1)+g["r"]*0
            v2=np.exp(2*B[0]); D={"star_dens":.1*s,"star_slope":.1*ds,"gas_dens":.1*sg,"gas_slope":.1*dg,"pressure":100*dg/(2*v2)}
            return np.array(B+[D[c] for c in cols])
        return f
    for cols in (["star_dens"],["star_slope"],["gas_dens"],["gas_slope"],["pressure"],["star_dens","star_slope","gas_dens","gas_slope"]):
        go("+".join(cols),Sample(G,A,curvefun=cur(cols),**KW),coef=lambda p:(p[0],p[0]*p[1],*p[2:]),p0=[.6,.3]+[0.]*len(cols))
if part=="split":
    def cur6(g,A,ms=1.,mg=1.,degc=2,sd=2):
        x=np.log(g["r"]); st=0.5*g["vd"]+0.7*g["vb"]; sts=np.exp(poly_smooth(x,np.log(np.maximum(st,1e-3)),sd)); gs=poly_smooth(x,g["vg"],sd)
        def c(u,b): h=dict(g); h["vd"]=2*u; h["vb"]=0*u; h["vg"]=b; return curves(h,A,ms,mg,degc)
        Bn=c(sts,gs); Bs=c(st,gs); Bf=c(st,g["vg"]); return np.array([Bs[0]-Bn[0],Bf[0]-Bs[0],Bn[0],Bs[1]-Bn[1],Bf[1]-Bs[1],Bn[1]])
    S=Sample(G,A,curvefun=cur6,**KW)
    go("one_q",S,coef=lambda p:(p[0],p[0],p[0],p[0]*p[1],p[0]*p[1],p[0]*p[1]),p0=[.6,.3])
    go("q_star,t,q_gas+rest",S,coef=lambda p:(p[0],p[2],p[2],p[0]*p[1],p[2]*p[1],p[2]*p[1]),p0=[.6,.1,.9])
    go("q_star,t,q_gas,q_rest",S,coef=lambda p:(p[0],p[2],p[3],p[0]*p[1],p[2]*p[1],p[3]*p[1]),p0=[.6,.1,.9,.9])
    go("q_star,t,q_gas,rest=1",S,coef=lambda p:(p[0],p[2],1.,p[0]*p[1],p[2]*p[1],p[1]),p0=[.6,.1,.9])
    go("q_star,t,q_gas,rest_own",S,coef=lambda p:(p[0],p[2],p[3],p[0]*p[1],p[2]*p[1],p[4]),p0=[.6,.1,.9,.9,.1])
