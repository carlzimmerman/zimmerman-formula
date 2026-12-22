"""SHO39: attack on the settling rule (s39_settle.py: round cloud RM-s that settles to the action's field, w = 1/(1+(t_orb H0/0.02)^2)). Set A only.
s39_attack.py keys       is orbital time special? the same switch run on other variables, three scales each
s39_attack.py robust     the rule under other analysis choices
s39_attack.py mock K     simulated set A number K (truth: K%3 = 0 round relation, 1 action's field, 2 the rule), all twelve members of the family
s39_attack.py mockwords  table of the simulated samples"""
import os,sys,json,glob,time,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,os.path.join(H,"E4_cold_dark_energy")]; os.chdir(H)
import s39_try as Y, s39_fit as F, s39_ord as O, e4_score as E, s39_settle as R
C=F.C; T=Y.T; S=E.S; Z4=("clean","clean inside","beyond","all"); ORD=O.ord_("10"); W0=F.Gx.white
def tab(weight,cloud="s"):
    def f(x):
        q=E.z(x); r=q["R"][None,None]; w=weight(x,q,r); p=q["gN"]+w*(q["act"]-q["gN"])+(1-w)*R.CLOUD[cloud](q,r); g=E.rnd(q); ok=(p>0)&(g>0); return np.where(ok,np.log(np.where(ok,p,1)/np.where(ok,g,1)),x["T"])
    return f
sq=lambda u:1/(1+u*u)
KEY={"orbital time / t0":(lambda x,q,r:R.torb(q,r),(.014,.02,.028)),"R / Rd / x0":(lambda x,q,r:r/x["Rd"],(1.,2.,4.)),"R / r0 (kpc)":(lambda x,q,r:r,(2.,4.,8.)),"a_c / g_N":(lambda x,q,r:E.AA/np.maximum(q["gN"],1e-9),(1.,3.,10.)),"V_c / V":(lambda x,q,r:100/np.sqrt(E.rnd(q)*r),(.6,1.,1.7)),"no switch, half and half":(lambda x,q,r:np.ones_like(q["gN"]),(1.,))}
def white2(s):
    """second noise model: 10 per cent correlated over two disc lengths plus 3 per cent for each point"""
    M=s.V; p=dict(la=F.L0,A=[.5]+[0.]*(len(s.E)-1),q=[1.,1.]); d=abs(s.R[s.c][:,None]-s.R[s.c][None])
    for _ in range(3): Lc=np.linalg.cholesky(np.diag(s.e**2+(.03*M)**2+1e-9)+.01*np.outer(M,M)*np.exp(-d/(2*s.x["Rd"]))); s.W=np.linalg.inv(Lc); M=s.inner(p)[2]
    s.ld=2*np.log(np.diag(Lc)).sum()
SMALL=[n for n in F.names("A") if F.NM[n]["V"].max()<=35]; BEST=tab(lambda x,q,r:sq(R.torb(q,r)/.02))
ROB={"as found":{},"second noise model":dict(noise=2),"no gas effects":dict(ordinary=0.),"no mass-to-light gradient":dict(gam=0.),"no beams":dict(blur=False),"a0 canonical":dict(la=F.L0),"a0 alt":dict(la=F.LALT),"without galaxies under 35 km/s":dict(drop=SMALL),"without UGC00731 and CamB":dict(drop=["UGC00731","CamB"]),"beam class U left out":dict(cls="SC"),"ripples kept whole (q = 1)":dict(q=1.)}
def job(a):
    kind,k,i,z=a
    if kind=="key": f,v=KEY[k]; t=tab(lambda x,q,r:sq(f(x,q,r)/v[i])); kw={}
    else: t=BEST; kw=dict(ROB[k])
    F.Gx.white=white2 if kw.pop("noise",1)==2 else W0; d=kw.pop("drop",[]); r=Y.one(z,t,gal=[n for n in F.names("A") if n not in d],nb=100,**kw); e=sorted(r["each"].values(),reverse=True); return a,dict(g=r["gain"],b=sum(e[3:]),act=r["over_action"],up=sum(v>0 for v in e),n=len(e),size=r["size"],T=r["left"],a0=r["a0"])
def table(J,log):
    from multiprocessing import get_context
    with get_context("fork").Pool(6) as p: D=dict(p.imap_unordered(job,J,chunksize=1))
    f=os.path.join(H,"parts","trials_settle.tsv")
    for k in dict.fromkeys(a[:3] for a in J):
        nm=f"{k[1]} {KEY[k[1]][1][k[2]]:g}" if k[0]=="key" else k[1]; print(f"{nm:34s}",end="")
        for z in Z4:
            r=D[k+(z,)]; print(f" | {z} {r['g']:+6.1f} ({r['b']:+6.1f}) act {r['act']:+6.1f} T {r['T'][0]:+.2f}+-{r['T'][1]:.2f}",end="")
            if log: open(f,"a").write("\t".join(str(v) for v in [time.strftime("%Y-%m-%d %H:%M"),f"switch on {k[1]}","R relaxation",f"scale {KEY[k[1]][1][k[2]]:g} (control)",z,r["n"],"",round(r["g"],1),round(r["act"],1),""]+[round(float(v),3) for v in (*r["size"],*r["T"],r["a0"])]+["",""])+"\n")
        print(flush=True)
def mock(kind,seed,la=F.L0,nz=C.LANE):
    """simulated speeds of set A: truth table (round relation, the action's T or the rule), gas effects in, nuisances and noise drawn from the model"""
    r=np.random.default_rng(seed); o={}; f=[lambda x:np.zeros_like(x["T"]),T,BEST][kind]
    for n in F.names("A"):
        x=F.NM[n]; g=F.Gx(x,[f(x),ORD(x)],cls="SCUX"); V=x["V"].copy()
        if not g.ok: o[n]=V; continue
        M=g.curve(r.normal(size=4),dict(la=la,A=[1.,1.],q=[1.,1.]))[0]; Lc=np.linalg.cholesky(np.diag(g.e**2+1e-9)+nz[0]**2*np.outer(M,M)*nz[1]**g.lag); V[np.flatnonzero(g.k)[g.c]]=np.maximum(M+Lc@r.normal(size=len(M)),2.); o[n]=V
    return o
FAM=[(c,f,t) for c in ("phi","s") for f in ("exp","sq") for t in (.01,.02,.04)]
def mrun(k):
    V=mock(k%3,5000+k); o=dict(kind=k%3); tb=[R.settle(*m) for m in FAM]
    for z in Z4:
        G=F.build(F.names("A"),tabs=[T,ORD]+tb,V=V,cut=Y.SAM[z]); w=dict(q=None,nb=2); n=len(FAM); r=F.fit(G,A=[0.,1.]+[0.]*n,**w)["f"]; o[z]=dict(action=r-F.fit(G,A=[1.,1.]+[0.]*n,**w)["f"],fam=[r-F.fit(G,A=[0.,1.]+[float(i==j) for i in range(n)],**w)["f"] for j in range(n)])
    json.dump(o,open(f"parts/attack_mock{k}.json","w"))
if __name__=="__main__":
    m=sys.argv[1]
    if m=="keys": table([("key",k,i,z) for k in KEY for i in range(len(KEY[k][1])) for z in Z4],True)
    elif m=="robust": table([("rob",k,0,z) for k in ROB for z in Z4],False)
    elif m=="mock": mrun(int(sys.argv[2]))
    elif m=="mockwords":
        D=[json.load(open(f)) for f in sorted(glob.glob("parts/attack_mock*.json"))]; b=FAM.index(("s","sq",.02))
        for kind,nm in enumerate(("round relation","action's field","the settling rule")):
            d=[x for x in D if x["kind"]==kind]
            if not d: continue
            print(f"truth: {nm} ({len(d)} samples). Gain over the round relation: the rule (mean, lowest, highest) | best of the 12 members | action")
            for z in Z4: a=np.array([x[z]["fam"][b] for x in d]); c=np.array([max(x[z]["fam"]) for x in d]); e=np.array([x[z]["action"] for x in d]); print(f"   {z:13s} {a.mean():+6.1f} ({a.min():+.1f} to {a.max():+.1f}) | {c.mean():+6.1f} ({c.min():+.1f} to {c.max():+.1f}) | {e.mean():+6.1f} ({e.min():+.1f} to {e.max():+.1f})")
