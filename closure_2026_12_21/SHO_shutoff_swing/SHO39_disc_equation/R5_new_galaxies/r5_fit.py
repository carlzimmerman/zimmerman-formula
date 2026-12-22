"""R5 step 3: fields, pipeline check, power and the one test, by CRITERIA.md. Uses the lead's fitter (s39_fit) and SHO23's Model and solver.
r5_fit.py make K OF | check | power K OF | test | words"""
import os,sys,json,time,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); sys.dont_write_bytecode=True
import r5_sample as R5, s39_gas as GA
import s39_fit as F, s39_ord as O, s39_vars as W, sho23_field as SF, sho23_solver as S
CA=os.path.join(H,"cache"); PA=os.path.join(H,"parts"); LN=np.log(10); H0=67.4; TAU=.02
def fields(x):
    """x: dict of r5_sample.pack. Newton's pull, the action's pull, enclosed mass on SHO23's 5 x 5 nodes; gas layer for the ordinary effects"""
    f=os.path.join(CA,x["n"]+".npz")
    if not os.path.exists(f):
        m=SF.Model(dict(R=x["R"],sb=x["sb"],Rd=x["Rd"],b=x["bb"],g=x["vg"],d=np.ones(len(x["R"])),h=x["h"],S0=x["S0"],MHI=x["MHI"])); g=m.g; R=m.R; nR=len(R); o={k:np.zeros((5,5,nR)) for k in ("gN","act","msph")}; T=np.zeros((5,5,nR)); res=0
        for i,U in enumerate(SF.UN):
            M=m.Mg+U*m.Md+1.4*U*m.Mb; o["gN"][i]=(m.gc[0]+U*m.gc[1]+1.4*U*m.gc[2])[None]; o["msph"][i]=np.interp(R,g.rf,np.concatenate([[0],2*M.sum(1).cumsum()]))[None]
            for j,a in enumerate(SF.AN): T[i,j]=m.T(U,a)*LN; res=max(res,m.res); o["act"][i,j]=S.nu_s(np.maximum(o["gN"][i,j],1e-9)/(a/S.ACC))*o["gN"][i,j]*np.exp(T[i,j])
        t=GA.thinof(R); s,B=GA.invert(R,x["vg"]/R,t); np.savez(f,T=T,sig=m.sig,res=res,gc=np.array(m.gc),sig2=s,**o)
    return dict(np.load(f))
def ready(x):
    """x in the lead's form"""
    z=fields(x); R=x["R"]; y=dict(x); y["g"]=x["vg"]; y["d"]=.5*x.get("dd",z["gc"][1]*R); y["b"]=.7*x["bb"]; y["T"]=z["T"]; y["gas"]=np.maximum(z["sig"],.05*z["sig"].max()+1e-6); y["star"]=np.maximum(x["sb"],1e-3*x["sb"].max()+1e-6); y["z"]=z
    F.NM[x["n"]]=y; F.P[x["n"]]=dict(cls=np.where(x["dat"],"S","N")); f=os.path.join(CA,"gas2_"+x["n"]+".npz")
    if not os.path.exists(f) and x["smp"]!="phangs": t=GA.thinof(R); q=z["sig2"]; h=O.height(dict(y,gas=q),10.); np.savez(f,d10=GA.matrix(R,h,np.sqrt(2),t)@q-GA.matrix(R,None,1.,t)@q)
    return y
AA=(SF.AN/S.ACC)[None,:,None]; rnd=lambda z:S.nu_s(np.maximum(z["gN"],1e-9)/AA)*z["gN"]
def lnr(p,x): r=rnd(x["z"]); ok=(p>0)&(r>0); return np.where(ok,np.log(np.where(ok,p,1)/np.where(ok,r,1)),x["T"])
def cloudpull(x): z=x["z"]; s=np.maximum(S.G*z["msph"]/x["R"]**2,1e-9); return (S.nu_s(s/AA)-1)*s
def settle(x): z=x["z"]; t=2*np.pi*np.sqrt(x["R"]/rnd(z))*H0/1e3; w=1/(1+(t/TAU)**2); return lnr(z["gN"]+w*(z["act"]-z["gN"])+(1-w)*cloudpull(x),x)
def cloud(x): return lnr(x["z"]["gN"]+cloudpull(x),x)
def ordi(x):
    if x["smp"]=="phangs": return np.zeros_like(x["T"])
    O.H=H; return O.ord_("10",1.,0. if x["smp"]=="dwarf" else 1.)(x)
act=lambda x:x["T"]; TABS=[act,settle,cloud,ordi]; LAW=dict(round=[0.,0.,0.,1.],action=[1.,0.,0.,1.],settling=[0.,1.,0.,1.],cloud=[0.,0.,1.,1.])
ZON={"clean":O.CLEAN,"clean inside":O.SAM["clean inside"],"beyond":F.OUT,"all":None}
def sample(): X,_=R5.sample(); return [ready(x) for x in X]
def judge(X,z,la=None,V=None,left=False):
    S_=F.build([x["n"] for x in X],tabs=TABS,V=V,cut=ZON[z],blur=False); r={k:F.fit(S_,A=A,q=None,la=la) for k,A in LAW.items()}; o=dict(n=r["round"]["n"],pts=r["round"]["pts"],names=r["round"]["names"],a0={k:float(np.exp(v["p"]["la"])*1e10) for k,v in r.items()},q={k:float(v["p"]["q"][0]) for k,v in r.items()})
    for nm,a,b in (("settling over round","round","settling"),("settling over action","action","settling"),("cloud over round","round","cloud"),("action over round","round","action")):
        e=np.array(r[a]["each"])-np.array(r[b]["each"]); i=np.argsort(-e); o[nm]=dict(gain=float(e.sum()),errors=float(e.sum()/(e.std()*np.sqrt(len(e)))) if len(e)>1 else float("nan"),no3=float(e[i[3:]].sum()),up=int((e>0).sum()),each=[float(v) for v in e],best=[r[a]["names"][k] for k in i[:3]],worst=[r[a]["names"][k] for k in i[-3:]])
    if left: t=F.fit(S_,A=[None,1.,0.,1.],q=None,la=la); k=t["keys"].index("A0"); o["left"]=[t["val"][k],t["err"][k]]; t=F.fit(S_,A=[None,0.,0.,1.],q=None,la=la); o["A"]=[t["val"][k],t["err"][k]]
    return o
def mock(X,law,seed):
    r=np.random.default_rng(seed); V={}
    for x in X:
        v=x["V"].copy(); V[x["n"]]=v; g=F.Gx(x,[f(x) for f in TABS],blur=False); M=g.curve(r.normal(size=4),dict(la=np.log(1.2e-10),A=LAW[law],q=[.65,1.]))[0]; Lc=np.linalg.cholesky(np.diag(g.e**2+1e-9)+F.C.LANE[0]**2*np.outer(M,M)*F.C.LANE[1]**g.lag); i=np.flatnonzero(g.k)[g.c]; v[i]=np.maximum(M+Lc@r.normal(size=len(M)),2.)
    return V
def show(o):
    s=o["settling over round"]; a=o["settling over action"]; c=o["cloud over round"]; t=o["action over round"]; w=lambda d:f"{d['gain']:+6.1f} = {d['errors']:+.1f} errors ({d['no3']:+.1f} without best 3, up in {d['up']})"
    return f"{o['n']} gal {o['pts']} pts | settling over round {w(s)} | over action {w(a)} | cloud over round {w(c)} | action over round {w(t)} | a0 {o['a0']['settling']:.2f} (round {o['a0']['round']:.2f}) q {o['q']['settling']:.2f}"+(f" | leftover {o['left'][0]:+.2f}+-{o['left'][1]:.2f}, A {o['A'][0]:+.2f}+-{o['A'][1]:.2f}" if "left" in o else "")+f" | best {', '.join(s['best'])}; worst {', '.join(s['worst'])}"
if __name__=="__main__":
    m=sys.argv[1]; t0=time.time()
    if m=="make":
        X,_=R5.sample()
        for x in X[int(sys.argv[2])::int(sys.argv[3])]: z=fields(x); print(x["n"],f"{time.time()-t0:.0f} s, residual {z['res']:.1e}, recon gas {np.nanmax(abs(z['gc'][0]*x['R']-x['vg'])[x['dat']]/np.maximum(abs(x['vg']).max(),1)):.3f}",flush=True)
    elif m=="check":
        raw={x["name"]:x for x in SF.rows()}; NN=("NGC2403","UGC05721","DDO161") ; NN=[n for n in NN if F.SPLIT.get(n)=="A"] or []; NN+=[n for n in F.names("A") if n not in NN and len(raw[n]["R"])>15][:3-len(NN)]; X=[]
        for n in NN:
            r=raw[n]; x=dict(name=n+"_chk",n=n+"_chk",smp="things",D=r["D"],sD=F.NM[n]["sD"],inc=F.NM[n]["inc"],ei=F.NM[n]["ei"],Rd=r["Rd"],R=r["R"],V=r["V"],e=r["e"],dat=np.ones(len(r["R"]),bool),sb=r["sb"],vg=r["g"],bb=r["b"],MHI=r["MHI"],h=r["h"],S0=r["S0"],lh=F.NM[n]["lh"],dd=r["d"]); y=ready(x); q=np.load(os.path.join(R5.UP,"cache","e4_"+n+".npz")); L=F.NM[n]
            print(n,len(r["R"]),"largest ratio off by: "+", ".join(f"{k} {np.nanmax(abs(y['z'][k]/q[k]-1)):.1e}" for k in ("gN","act","msph")),f"| star pull of my profile route over SPARC's {np.round((y['z']['gc'][1]*r['R']/np.maximum(r['d'],1e-9))[[1,len(r['R'])//2,-1]],3)}")
            import s39_settle as ST, e4_score as E4
            la=ST.settle("s","sq",.02)(L); lc=E4.tab(E4.LIST["RMs"][2])(L); print("     settling table, largest difference in ln g",f"{np.nanmax(abs(settle(y)-la)):.1e}","cloud",f"{np.nanmax(abs(cloud(y)-lc)):.1e}")
            for lab,tb,nm in (("lead",[act,lambda x:ST.settle('s','sq',.02)(x),lambda x:E4.tab(E4.LIST['RMs'][2])(x),O.ord_("10")],n),("mine",TABS,n+"_chk")):
                O.H=R5.UP if lab=="lead" else H; G=F.build([nm],tabs=tb,cls="SCUX",blur=False); f={k:F.fit(G,A=A,q=.65,la=np.log(1.2e-10))["f"] for k,A in LAW.items()}; print(f"     {lab}: gain of settling over round {f['round']-f['settling']:+.3f}, over action {f['action']-f['settling']:+.3f}, cloud over round {f['round']-f['cloud']:+.3f}")
    elif m=="power":
        X=sample(); J=[(l,s) for s in range(6) for l in ("round","action","settling")]
        for l,s in J[int(sys.argv[2])::int(sys.argv[3])]:
            V=mock(X,l,100+s); o={z:judge(X,z,V=V) for z in ("clean","all")}; json.dump(o,open(os.path.join(PA,f"mock_{l}_{s}.json"),"w")); print(l,s,show(o["clean"]),f"{time.time()-t0:.0f} s",flush=True)
    elif m=="powerwords":
        for z in ("clean","all"):
            for l in ("round","action","settling"):
                Q=[json.load(open(os.path.join(PA,f"mock_{l}_{s}.json")))[z] for s in range(6)]; print(f"{z:6s} truth {l:9s}"+" | ".join(f"{k}: mean {np.mean([q[k]['gain'] for q in Q]):+.1f} ({min(q[k]['gain'] for q in Q):+.1f} to {max(q[k]['gain'] for q in Q):+.1f}), {np.mean([q[k]['errors'] for q in Q]):+.1f} errors" for k in ("settling over round","settling over action","cloud over round","action over round")))
    elif m=="test":
        X=sample(); R={}
        for z in ZON:
            for nm,la in (("free",None),("can",F.L0),("alt",F.LALT)): R[f"{z}|{nm}"]=judge(X,z,la,left=nm=="free"); print(f"{z}, a0 {nm}: {show(R[f'{z}|{nm}'])}",flush=True)
        for sm in ("dwarf","things","phangs"):
            for z in ("clean","all"): Y=[x for x in X if x["smp"]==sm]; R[f"{sm}|{z}"]=judge(Y,z); print(f"{sm} alone, {z}: {show(R[f'{sm}|{z}'])}",flush=True)
        json.dump(R,open(os.path.join(PA,"test.json"),"w"),indent=1)
