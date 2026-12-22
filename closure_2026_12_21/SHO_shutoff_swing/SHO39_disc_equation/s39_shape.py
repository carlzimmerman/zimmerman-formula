"""SHO39 exploration, set A: free shape of ln V minus the round relation against R / disc length, by group, beside the mean of the action's own effect at the same nodes. s39_shape.py GROUP | print"""
import sys,json,numpy as np, s39_fit as F, s39_vars as W
C=F.C; N=F.names("A"); deg=lambda n:np.degrees(F.NM[n]["inc"]); ND=np.log([.25,.5,.8,1.25,2,3,4.5,8]); REF=4; lr=lambda x:np.log(x["R"]/x["Rd"])
def ym(n): x=F.NM[n]; k=C.used(x)&(x["R"]<3*x["Rd"]); k=k if k.any() else C.used(x); return np.median(W.yb(x,2,2)[0][k])
def fg(n): x=F.NM[n]; k=C.used(x); g=W.yb(x,2,2)[1]*x["R"]; return np.median(np.clip(x["g"]/g,0,1)[k])
my,mg=np.median([ym(n) for n in N]),np.median([fg(n) for n in N])
GR={"all":lambda n:True,"incl to 65":lambda n:deg(n)<=65,"incl above 65":lambda n:deg(n)>65,"low acc, incl to 65":lambda n:ym(n)<my and deg(n)<=65,"high acc, incl to 65":lambda n:ym(n)>=my and deg(n)<=65,"low acc, incl above 65":lambda n:ym(n)<my and deg(n)>65,"high acc, incl above 65":lambda n:ym(n)>=my and deg(n)>65}
hat=lambda m:W.tabf(lambda x,i,j:np.interp(np.clip(lr(x),ND[0],ND[-1]),ND,np.eye(len(ND))[m]))
if sys.argv[1]!="print":
    g=[n for n in N if GR[sys.argv[1]](n)]; K=[k for k in range(len(ND)) if k!=REF]; S=F.build(g,tabs=[hat(k) for k in K]); la=F.L0; b=F.fit(S,la=None,A=[0.]*len(K)); cov=[int(sum((np.interp(np.clip(np.log(s.R/s.x["Rd"])[s.c],ND[0],ND[-1]),ND,np.eye(len(ND))[k])>.3).any() for s in S)) for k in range(len(ND))]
    bad=[i for i,k in enumerate(K) if cov[k]<4]; A0=[0. if i in bad else None for i in range(len(K))]; v=F.fit(S,la=b["val"][0],A=A0); va=dict(zip(v["keys"],zip(v["val"],v["err"]))); T=[[],[]]
    for k in range(len(ND)):
        q=[]
        for s in S:
            h=np.log(s.R/s.x["Rd"]); t=s.x["T"][2,2][s.k]; 
            if h.min()<=ND[k]<=h.max(): q.append(np.interp(ND[k],h,t)/2-(np.interp(ND[REF],h,t)/2 if h.min()<=ND[REF]<=h.max() else np.nan))
        T[0].append(float(np.nanmean(q)) if len(q) else None)
    json.dump(dict(n=len(S),gain=b["f"]-v["f"],val={str(k):[va[f"A{i}"][0]/2,va[f"A{i}"][1]/2] for i,k in enumerate(K) if f"A{i}" in va},T=T[0],cov=cov),open("parts/shape2_"+sys.argv[1].replace(" ","_").replace(",","")+".json","w"))
else:
    print("ln V minus round, zero at 2 disc lengths; action's own effect in brackets".ljust(40)); print(" "*27+"   ".join(f"{np.exp(q):>15.2f}" for q in ND))
    for n in GR:
        r=json.load(open("parts/shape2_"+n.replace(" ","_").replace(",","")+".json")); print(f"{n:24s}{r['n']:3d} "+"   ".join((f"{r['val'][str(k)][0]:+.2f}±{r['val'][str(k)][1]:.2f}" if str(k) in r["val"] else ("0" if k==REF else "-")).rjust(8)+f" ({r['T'][k]:+.2f})" if r["T"][k] is not None else "-".rjust(15) for k in range(len(ND)))+f"  gain {r['gain']:.0f}")
