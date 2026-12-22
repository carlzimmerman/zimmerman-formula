"""R7 step 4: attack on the tipped cloud (belt with opening s = 1 - w, w = 1/(1+(t_orb H0/0.02)^2): same constant and same switch as the frozen settling rule, other geometry). Set A only.
r7_attack.py robust PROCS   other analysis choices
r7_attack.py keys PROCS     other switches with the same geometry
r7_attack.py mock K         simulated set A number K (truth K%4: round relation, action's field, settling rule, tipped cloud); every law fitted to it
r7_attack.py mockwords"""
import os,sys,json,glob,time,numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import r7_core as K, s39_attack as AT, s39_ord as O, s39_fit as F
Y,E,S,Z4,L=K.Y,K.E,K.S,K.Z4,K.L; BELT=K.belt("orb",.02,"sq"); SETTLE=AT.BEST; W0=AT.W0
def belt_u(uf,form="sq"):
    """opening of the belt under another switch u(shell), on the shells of r7_core.ing"""
    def p(q,R,n):
        o=K.ing(n); s=np.clip(1-K.FORM[form](uf(o,n))*np.ones_like(o["dM"]),K.SG[0],1); k=np.clip(np.searchsorted(K.SG,s)-1,0,len(K.SG)-2); t=(s-K.SG[k])/(K.SG[k+1]-K.SG[k]); b=K.B(n); v=np.zeros(o["dM"].shape[:2]+(len(o["R"]),))
        for m in range(len(K.SG)-1): u=(k==m)*o["dM"]; v+=np.einsum("ijk,nk->ijn",u*(1-t),b[m])+np.einsum("ijk,nk->ijn",u*t,b[m+1])
        return q["gN"]+v+o["M0"][:,:,None]*K.G/R**2
    return K.tab(p)
rd=lambda n:F.NM[n]["Rd"]
KEYS={f"radius {x:g} kpc":belt_u(lambda o,n,x=x:o["r"]/x) for x in (1,2,4,8)}|{f"radius {x:g} disc lengths":belt_u(lambda o,n,x=x:o["r"]/(x*rd(n))) for x in (.5,1,2,4)}|{f"orbit time {x:g}":belt_u(lambda o,n,x=x:o["torb"]/x) for x in (.014,.02,.028)}|{f"Newton's pull {x:g} a0":belt_u(lambda o,n,x=x:x*(1-o["fd"])/np.maximum(o["fd"],1e-6)**2) for x in (.3,1,3)}|{f"speed {x:g} km/s":belt_u(lambda o,n,x=x:x/o["V"]) for x in (60,100,170)}
ROB={k:dict(v) for k,v in AT.ROB.items()}
def job(a):
    kind,k,z=a; tb={"belt":BELT,"settling":SETTLE}.get(k[1]) if kind=="rob" else KEYS[k]; kw=dict(ROB[k[0]]) if kind=="rob" else {}
    F.Gx.white=AT.white2 if kw.pop("noise",1)==2 else W0; d=kw.pop("drop",[]); r=Y.one(z,tb,gal=[n for n in F.names("A") if n not in d],nb=100,**kw); e=np.array(sorted(r["each"].values(),reverse=True)); return a,r,e[3:].sum(),e.sum()/(e.std()*np.sqrt(len(e)))
def table(J,pr):
    from multiprocessing import get_context
    t0=time.time()
    with get_context("fork").Pool(pr) as p: D={a:v for a,*v in p.imap_unordered(job,J,chunksize=1)}
    f=os.path.join(L,"parts","trials_R7.tsv")
    for k in dict.fromkeys(a[1] for a in J):
        nm=" / ".join(k) if isinstance(k,tuple) else k; print(f"{nm:42s}",end="")
        for z in Z4:
            r,b,e=next(v for a,v in D.items() if a[1]==k and a[2]==z); print(f" | {z} {r['gain']:+6.1f} ({e:+.1f}e, {b:+6.1f}) act {r['over_action']:+6.1f} T {r['left'][0]:+.2f}+-{r['left'][1]:.2f} a0 {r['a0']:.2f}",end="")
            open(f,"a").write("\t".join(str(v) for v in [time.strftime("%Y-%m-%d %H:%M"),f"tipped cloud, {nm}","R7 drag of the disc","control or robustness",z,r["n"],r["pts"],round(r["gain"],1),round(r["over_action"],1),round(r["action"],1)]+[round(float(v),3) for v in (*r["size"],*r["left"],r["a0"],*r["q"])])+"\n")
        print(flush=True)
    print(f"{time.time()-t0:.0f} s")
TRUTH=("round relation","action's field","settling rule","tipped cloud")
def mock(k,nz=F.C.LANE):
    kind=k%4; r=np.random.default_rng(7000+k); V={}; f=[lambda x:np.zeros_like(x["T"]),Y.T,SETTLE,BELT][kind]; OR=O.ord_("10")
    for n in F.names("A"):
        x=F.NM[n]; g=F.Gx(x,[f(x),OR(x)],cls="SCUX"); v=x["V"].copy()
        if g.ok: M=g.curve(r.normal(size=4),dict(la=F.L0,A=[1.,1.],q=[1.,1.]))[0]; Lc=np.linalg.cholesky(np.diag(g.e**2+1e-9)+nz[0]**2*np.outer(M,M)*nz[1]**g.lag); v[np.flatnonzero(g.k)[g.c]]=np.maximum(M+Lc@r.normal(size=len(M)),2.)
        V[n]=v
    o=dict(kind=kind)
    for z in Z4:
        G=F.build(F.names("A"),tabs=[Y.T,OR,SETTLE,BELT],V=V,cut=Y.SAM[z]); w=dict(q=None,nb=2); a=F.fit(G,A=[0.,1.,0.,0.],**w)["f"]; o[z]=dict(action=a-F.fit(G,A=[1.,1.,0.,0.],**w)["f"],settling=a-F.fit(G,A=[0.,1.,1.,0.],**w)["f"],belt=a-F.fit(G,A=[0.,1.,0.,1.],**w)["f"])
    json.dump(o,open(os.path.join(L,"parts",f"r7_mock{k}.json"),"w"))
if __name__=="__main__":
    m=sys.argv[1]
    if m=="robust": table([("rob",(k,l),z) for k in ROB for l in ("belt","settling") for z in Z4],int(sys.argv[2]))
    elif m=="keys": table([("key",k,z) for k in KEYS for z in Z4],int(sys.argv[2]))
    elif m=="mock": mock(int(sys.argv[2]))
    else:
        D=[json.load(open(f)) for f in sorted(glob.glob(os.path.join(L,"parts","r7_mock[0-9]*.json")))]
        for kind,nm in enumerate(TRUTH):
            d=[x for x in D if x["kind"]==kind]
            for z in Z4:
                if d: print(f"truth {nm:16s} {len(d)} sets, {z:13s} "+" | ".join(f"{l} over round {np.mean([x[z][l] for x in d]):+6.1f} ({min(x[z][l] for x in d):+.0f} to {max(x[z][l] for x in d):+.0f})" for l in ("action","settling","belt"))+f" | belt over settling {np.mean([x[z]['belt']-x[z]['settling'] for x in d]):+.1f} ({min(x[z]['belt']-x[z]['settling'] for x in d):+.0f} to {max(x[z]['belt']-x[z]['settling'] for x in d):+.0f})")
