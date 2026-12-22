"""SHO40: the one test, by FROZEN_CRITERIA.md. Same fit, noise and samples as the finalists of A13 (s39_cand.py); a0, the ripple factor and four nuisances per galaxy are refitted for every law.
s40_test.py run SETS PROCS | words SETS | power PROCS | powerwords      SETS = A (rehearsal), B, AB, X.   Refuses B, AB, X and power unless the criteria are committed."""
import sys,json,os,time,numpy as np, s40_core as C
F,O,K,H=C.F,C.O,C.K,C.H; TAB=[K.T,K.settling(.02)]+[C.tab(v) for v in C.VAR]+[O.ordfix("10")]; NAME=("round","action","settling")+C.VAR
def amp(l): a=[0.]*len(TAB); a[-1]=1.; i=("action","settling")+C.VAR; (l!="round") and a.__setitem__(i.index(l),1.); return a
LA=dict(free=None,can=F.L0,alt=F.LALT); ZON=K.ZON; W0=F.Gx.white
TASK=[(z,la,.03,False,1) for z in ZON for la in LA]+[("clean",la,.03,False,2) for la in LA]+[("beyond","free",.03,False,2),("clean","free",0.,False,1),("clean","free",.03,True,1)]
def build(names,z,gam=.03,V=None,sets="B"): return F.build(names,tabs=TAB,cut=ZON[z],gam=gam,V=V,**(dict(cls="X",blur=False) if sets=="X" else {}))
def judge(sets,task,V=None,laws=NAME,left=True):
    z,la,gam,small,noise=task; g=F.names(sets)
    F.Gx.white=K.white2 if noise==2 else W0
    if small: g=[n for n in g if F.NM[n]["V"].max()>K.SMALL]
    S=build(g,z,gam,V,sets); o=dict(task=task,each={},a0={},q={}); kw=dict(q=None,la=LA[la])
    for l in laws: r=F.fit(S,A=amp(l),nb=2,**kw); o["each"][l]=[float(v) for v in r["each"]]; o["a0"][l]=float(np.exp(r["p"]["la"])*1e10); o["q"][l]=float(r["p"]["q"][0]); o.update(names=r["names"],pts=r["pts"])
    if left:
        for l in ("tipped","settling"): a=amp(l); a[0]=None; t=F.fit(S,A=a,**kw); i=t["keys"].index("A0"); w=K.own(S,t["p"],0); o["left_"+l]=[t["val"][i],t["err"][i],w["mean"],w["err"]]
    return o
def st(o,a,b):
    """gain of law b over law a: sum, in errors (scatter of the galaxies' own gains), without its three best, galaxies that gain"""
    e=np.array(o["each"][a])-np.array(o["each"][b]); s=np.sort(e)[::-1]; i=np.argsort(-e); return dict(g=float(e.sum()),z=float(e.sum()/(e.std()*np.sqrt(len(e)))),n3=float(s[3:].sum()),up=int((e>0).sum()),n=len(e),best=[o["names"][k] for k in i[:3]],e=e)
def f_(sets,k): return os.path.join(H,"parts",f"t_{sets}_{k}.json")
def _run(a): json.dump(judge(a[0],TASK[a[1]]),open(f_(*a),"w"),default=float)
def fmt(d): return f"{d['g']:+6.1f} = {d['z']:+.1f} e ({d['n3']:+6.1f}, {d['up']}/{d['n']})"
def words(sets):
    R={tuple(TASK[k]):json.load(open(f_(sets,k))) for k in range(len(TASK))}; P=lambda z,la="free",gam=.03,small=False,noise=1:R[z,la,gam,small,noise]
    print(f"SET {sets}. Gains in -2 ln L; e = errors, from the scatter of the galaxies' own gains; in brackets without the three best galaxies, and how many galaxies gain")
    for k,t in enumerate(TASK):
        o=R[t]; z,la,gam,small,noise=t; lab=f"{z}, a0 {la}"+(", no mass-to-light gradient" if gam==0 else "")+(", without galaxies under 35 km/s" if small else "")+(", second noise model" if noise==2 else ""); L_=o["left_tipped"]
        print(f"  {lab:46s} {len(o['names'])} gal {o['pts']} pts | tipped over settling {fmt(st(o,'settling','tipped'))} | tipped over round {fmt(st(o,'round','tipped'))} | tipped over action {fmt(st(o,'action','tipped'))} | settling over round {fmt(st(o,'round','settling'))} | leftover T {L_[0]:+.2f} +- {L_[1]:.2f}, own {L_[2]:+.2f} +- {L_[3]:.2f} | a0 {o['a0']['tipped']:.2f} q {o['q']['tipped']:.2f}")
        if la=="free" and gam and not small and noise==1: print("       beside, over the round relation: "+", ".join(f"{v} {st(o,'round',v)['g']:+.1f} ({st(o,'round',v)['z']:+.1f} e)" for v in C.VAR[1:]))
    def data(la,noise=1):
        o=P("clean",la) if noise==1 else P("clean",la,noise=2); a=st(o,"round","tipped"); b=st(o,"action","tipped"); lo=[P(z,la)["left_tipped"] for z in ("clean inside","beyond")]; c=[abs(v[0])<=2*v[1] and abs(v[2])<=2*v[3] for v in lo]; return min(a["g"],b["g"])>=9 and all(c),a,b,c
    ok,a,b,c=data("free"); fr=[]; [fr.append(f"a0 {la}") for la in ("can","alt") if data(la)[0]!=ok]; a["n3"]<=0 and fr.append("three best galaxies"); a["z"]<2 and fr.append("below 2 errors"); w2=("FITS, NOT A THEORY"+(" (FRAGILE: "+", ".join(fr)+")" if fr else "")) if ok else "NOT FOUND"
    d=st(P("clean"),"settling","tipped"); w1="BEATS" if d["g"]>=9 and d["n3"]>0 else "LOSES" if d["g"]<=-9 else "LEVEL"; k1=[la for la in ("can","alt") if ("BEATS" if (q:=st(P("clean",la),"settling","tipped"))["g"]>=9 and q["n3"]>0 else "LOSES" if q["g"]<=-9 else "LEVEL")!=w1]
    print(f"\nWORD T1, tipped cloud against the settling rule, set {sets}: {w1}"+(f" (moves with a0 {', '.join(k1)})" if k1 else "")+f"\nWORD T2, the data conditions of A12, set {sets}: {w2}   [gain over the better of round and action {min(a['g'],b['g']):+.1f}; leftover inside and beyond within 2 errors: {c}]"); return w1,w2
def mock(a):
    """simulated copy of set B number k: truth k%4 = settling, tipped, round, action"""
    k,sets=a; kind=("settling","tipped","round","action")[k%4]; r=np.random.default_rng(4000+k); V={}; nz=F.C.LANE
    for n in F.names(sets):
        x=F.NM[n]; g=F.Gx(x,[t(x) for t in TAB],cls="SCUX"); v=x["V"].copy()*0+50.
        if g.ok: M=g.curve(r.normal(size=4),dict(la=F.L0,A=amp(kind),q=[1.,1.]))[0]; Lc=np.linalg.cholesky(np.diag(g.e**2+1e-9)+nz[0]**2*np.outer(M,M)*nz[1]**g.lag); v[np.flatnonzero(g.k)[g.c]]=np.maximum(M+Lc@r.normal(size=len(M)),2.)
        V[n]=v
    o=judge(sets,("clean","free",.03,False,1),V=V,laws=("round","action","settling","tipped"),left=False); o["kind"]=kind; json.dump(o,open(os.path.join(H,"parts",f"mock_{sets}_{k}.json"),"w"),default=float)
def powerwords(sets="B"):
    import glob; D=[json.load(open(f)) for f in glob.glob(os.path.join(H,"parts",f"mock_{sets}_*.json"))]
    for kind in ("settling","tipped","round","action"):
        Q=[o for o in D if o["kind"]==kind]
        if not Q: continue
        s=np.array([[st(o,*p)["g"] for p in (("settling","tipped"),("round","tipped"),("action","tipped"),("round","settling"))]+[st(o,"settling","tipped")["n3"]] for o in Q]); q=lambda j:f"{s[:,j].mean():+.1f} (sd {s[:,j].std(ddof=1):.1f}, {s[:,j].min():+.0f} to {s[:,j].max():+.0f})"
        print(f"truth {kind:9s} {len(Q)} sets | tipped over settling {q(0)} | tipped over round {q(1)} | tipped over action {q(2)} | settling over round {q(3)} | T1 word BEATS {((s[:,0]>=9)&(s[:,4]>0)).mean():.2f}, LOSES {(s[:,0]<=-9).mean():.2f}")
if __name__=="__main__":
    from multiprocessing import get_context
    m=sys.argv[1]; t0=time.time(); sets=sys.argv[2] if m in("run","words") else "B"; m!="rehearse" and C.guard(sets)
    if m=="run":
        with get_context("fork").Pool(int(sys.argv[3])) as p: list(p.imap_unordered(_run,[(sets,k) for k in range(len(TASK))],chunksize=1))
        print(f"{time.time()-t0:.0f} s"); words(sets)
    elif m=="words": words(sets)
    elif m in("power","rehearse"):
        s="A" if m=="rehearse" else "B"
        with get_context("fork").Pool(int(sys.argv[2])) as p: list(p.imap_unordered(mock,[(k,s) for k in range(int(sys.argv[3]) if len(sys.argv)>3 else 48)],chunksize=1))
        print(f"{time.time()-t0:.0f} s"); powerwords(s)
    else: powerwords()
