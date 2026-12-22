"""SHO39 exploration, set A: Newton's disc pull is kept and only the extra pull is round (it reads the enclosed mass). Template value 1 = exactly that. s39_round.py run SEL ZONE | print"""
import sys,json,numpy as np, s39_fit as F, s39_vars as W, s39_phys as Q, s39_side as D
C=F.C; T=W.T; yb=W.yb; nu=W.nu; sl=W.slope; G=W.G
def menc(x,i,part="both"):
    """G M(<R) / R^2 of the flat parts as if round (rings of the light and gas profiles), bulge already round"""
    R=x["R"]; Re=np.concatenate([[0],np.sqrt(R[1:]*R[:-1]),[R[-1]]]); s=np.zeros(len(R))
    if part in ("both","gas"): s=s+np.maximum(x["gas"],0)
    if part in ("both","star"): s=s+np.exp(C.UN[i])*x["star"]
    return np.array([np.pi*(np.minimum(Re[1:],r)**2-np.minimum(Re[:-1],r)**2)@s for r in R])*1e6*G/R**2
def rnd(mode):
    def f(x):
        o=np.empty((5,5,len(x["R"])))
        for i in range(5):
            m=np.exp(C.UN[i])/.5; b=x["b"]*m/x["R"]; ms,mg=menc(x,i,"star"),menc(x,i,"gas"); gd,gg=x["d"]*m/x["R"],x["g"]/x["R"]
            for j in range(5):
                y,g,a=yb(x,i,j); gs=np.maximum({"both":ms+mg+b,"gas":mg+gd+b,"star":ms+gg+b}[mode[1]],.02*g)
                o[i,j]=np.log((g+(nu(gs/a)-1)*gs)/(nu(y)*g)) if mode[0]=="extra" else np.log(nu(gs/a)*gs/(nu(y)*g))
        return o
    return f
V4={"extra pull round":rnd(("extra","both")),"extra pull round, gas only":rnd(("extra","gas")),"extra pull round, stars only":rnd(("extra","star")),"all pull round":rnd(("all","both"))}
if __name__=="__main__":
    N=F.names("A")
    if sys.argv[1]=="run":
        g=[n for n in N if Q.SEL[sys.argv[2]](n)]; z=sys.argv[3]; r={}
        for bs in ("plain","with gas layer and random motion"):
            ex=[Q.gas("flare"),Q.press(10.)]; fx=[1.,1.] if bs!="plain" else [0.,0.]
            for n,f in V4.items():
                S=F.build(g,tabs=[T,f]+ex,cut=F.ZONE[z]); b=F.fit(S,A=[0.,0.]+fx)["f"]; t=F.fit(S,A=[None,0.]+fx); u=F.fit(S,A=[0.,None]+fx); v=F.fit(S,A=[None,None]+fx); o=F.fit(S,A=[0.,1.]+fx)["f"]; r[f"{n} | {bs}"]=dict(T=[t["val"][1],t["err"][1]],gT=b-t["f"],c=[u["val"][1],u["err"][1]],gain=b-u["f"],one=b-o,field=b-F.fit(S,A=[1.,0.]+fx)["f"],cT=[v["val"][1],v["err"][1]],c2=[v["val"][2],v["err"][2]],both=b-v["f"],base=b)
        json.dump(r,open(f"parts/round_{sys.argv[2].replace(' ','')}_{z}.json","w"),indent=1)
    else:
        for s in Q.SEL:
            for z in ("whole","inside","beyond"):
                r=json.load(open(f"parts/round_{s.replace(' ','')}_{z}.json")); b0=r["extra pull round | plain"]["base"]
                for bs in ("plain","with gas layer and random motion"):
                    q=r[f"extra pull round | {bs}"]; print(f"{s} {z}, {bs}: baseline {b0-q['base']:+.0f}; action's effect {q['T'][0]:+.2f} +- {q['T'][1]:.2f} (gain {q['gT']:.0f}; at 1: {q['field']:+.0f})")
                    for n in V4: v=r[f"{n} | {bs}"]; print(f"      {n:30s} {v['c'][0]:+.2f} +- {v['c'][1]:.2f}, gain {v['gain']:.0f}, at exactly 1: {v['one']:+.0f} | with action's effect {v['cT'][0]:+.2f} +- {v['cT'][1]:.2f}: {v['c2'][0]:+.2f} +- {v['c2'][1]:.2f}, gain {v['both']:.0f}")
