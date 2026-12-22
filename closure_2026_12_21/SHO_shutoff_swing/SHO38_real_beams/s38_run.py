"""SHO38 run. s38_run.py PART SOURCE, with PART = lead0 lead1 lead2 lead3 est sys0 sys1 sys2 sys3 split ; SOURCE = real or mock:N (N-th sealed sample). Writes parts/SOURCE_PART.json. Real data need the frozen beam table (FREEZE.txt, committed)."""
import sys,os,json,hashlib,subprocess
import numpy as np, s38_core as C, s38_est2 as E, s38_beams as BT
part,src=sys.argv[1:3]; os.makedirs(os.path.join(C.HERE,"parts"),exist_ok=True); OUT=os.path.join(C.HERE,"parts",f"{src.replace(':','')}_{part}.json"); GAM=.03; DG=.025
if src=="real":
    F=os.path.join(C.HERE,"FREEZE.txt"); h=hashlib.sha256(open(BT.T,"rb").read()).hexdigest(); assert os.path.exists(F) and h in open(F).read(),"beam table is not the frozen one"
    r=subprocess.run(["git","status","--porcelain","--","BEAM_TABLE.tsv","FREEZE.txt","s38_core.py","s38_est2.py","s38_beams.py"],cwd=C.HERE,capture_output=True,text=True).stdout; assert not r.strip(),"commit the frozen table and code first: "+r
    V=None
else:
    j=int(src.split(":")[1]); Z=np.load(os.path.join(C.HERE,"mock_speeds_beams.npz")); V={k:Z[k][j].astype(float) for k in Z.files}; GAM=0.
P=BT.per_point(); Zn=C.ZONES; CL=lambda s,z=None:(lambda x:np.isin(P[x["n"]]["cls"],list(s))&(z(x) if z else True))
IN,OUTZ=Zn["inside 2 lengths"],Zn["beyond 2 lengths"]; SAM=[("whole",CL("SCU")),("inside 2 lengths",CL("SCU",IN)),("beyond 2 lengths",CL("SCU",OUTZ)),("S and C alone",CL("SC"))]
EXTRA=[("S alone",CL("S")),("S alone, inside 2 lengths",CL("S",IN)),("S alone, beyond 2 lengths",CL("S",OUTZ)),("C alone",CL("C")),("U alone",CL("U")),("S and C, inside 2 lengths",CL("SC",IN)),("X alone",CL("X"))]
def var(kind):
    """beam tables of the systematic variants"""
    o={}
    for n,b in P.items():
        b=dict(b,beam=b["beam"].copy(),how=b["how"].copy(),scale=b["scale"].copy()); u=b["cls"]=="U"; c=b["cls"]=="C"; x=b["cls"]=="X"
        if kind=="C half": b["scale"][c]=.5; b["beam"][c&(b["beam"]==0)]=standin(n)
        elif kind[:4]=="U x1" or kind[:4]=="U x0": b["beam"][u]*=float(kind[3:])
        elif kind in ("U mean","U peak","U envelope"): b["how"][u]=kind[2:]
        elif kind=="X back": b["scale"][x]=1.; b["beam"][x&(b["beam"]==0)]=standin(n)
        elif kind=="no blur": b["scale"][:]=0.
        o[n]=b
    return o
def standin(n): x=C.NAME[n]; r=x["R"]*206.265/x["D"]; return .72*2*np.median(np.diff(r[:6])) if len(r)>1 else r[0]
res={}
if part[:4]=="lead":
    C.GRAD=GAM; nm,cut=SAM[int(part[4])]; bm=dict(P)
    def one(tab,ct,nb=0,noblur=False):
        T=C.table(C.sample(tab,V,ct,noblur=noblur)); s=T.sum(0); r=[C.best(s,l)[0] for l in (None,C.L0,C.LALT)]; return (r,[C.boot(T,l,nb) for l in (None,C.L0,C.LALT)],len(T),float(C.best(s)[1])) if nb else r
    r=one(bm,cut,300); res[nm]=dict(A=r[0],e=r[1],n=r[2],a0=r[3])
    for k in ("C half","U x1.2","U x0.8","U mean","U peak","U envelope"): res[nm][k]=one(var(k),cut)
    x2=dict(SAM_X=("SCUX",{0:None,1:IN,2:OUTZ,3:None}[int(part[4])]))["SAM_X"]; res[nm]["X back"]=one(var("X back"),CL(*x2)); res[nm]["no blur at all"]=one(None,cut,noblur=True); C.GRAD=0.; res[nm]["no gradient"]=one(bm,cut)
elif part=="est":
    rw=E.raw(V)
    for nm,cut in SAM+EXTRA: G=E.sample(rw,P,"main",cut,gam=GAM); r,e,q=E.fit(G,nb=300); res[nm]=dict(A=r,e=e,n=len(G),points=int(sum(len(g.V) for g in G)),a0=float(np.exp(q[0])),field_minus_round=q[1])
elif part[:3]=="sys":
    i=int(part[3]); nm,cut=SAM[i]; rw=E.raw(V); f=lambda tag="main",tab=P,ct=cut,g=GAM,r=rw,fr=C.LANE,**kw:E.fit(E.sample(r,tab,tag,ct,gam=g,**kw),fr); o={"main":f()}
    for k in ("C half","U x1.2","U x0.8","U mean","U peak","U envelope"): o[k]=f(k,var(k))
    o["X back"]=f("X back",var("X back"),CL("SCUX",{0:None,1:IN,2:OUTZ,3:None}[i])); o["no blur at all"]=f("no blur",var("no blur")); o["no gradient"]=f(g=0.); o["gradient high"]=f(g=GAM+DG); o["gradient low"]=f(g=GAM-DG)
    for k,q in (("quasi-linear equation",dict(field="Tq")),("stars thicker",dict(field="zs2")),("stars thinner",dict(field="zs05")),("gas thicker",dict(field="zg2")),("gas thinner",dict(field="zg05")),("pressure support",dict(sigma=8.)),("molecular gas",dict(stars=1.07)),("law shape",dict(law="usual"))): o[k]=f(**q)
    o["noise r 0.90"]=f(fr=(.155,.90)); o["noise f 0.10"]=f(fr=(.10,.98)); o["noise f 0.20"]=f(fr=(.20,.98)); res[nm]=o
elif part=="split":
    rw=E.raw(V); D={x["name"]:x for x in rw}; md=np.median([x["SBd"] for x in rw]); bar=lambda x:x["bar"] is not None and x["bar"]>=.5; main=CL("SCU"); sub=lambda f:{n for n,x in D.items() if f(x)}
    for nm,names,ct in (("gas-rich",sub(lambda x:x["fgas"]>.5),main),("star-dominated",sub(lambda x:x["fgas"]<=.5),main),("high surface brightness",sub(lambda x:x["SBd"]>md),main),("low surface brightness",sub(lambda x:x["SBd"]<=md),main),("no barred galaxies",sub(lambda x:not bar(x)),main),("inner points removed (1 kpc or beam)",None,lambda x:main(x)&(x["R"]>=np.maximum(1.,P[x["n"]]["beam"]*x["D"]/206.265))),("quality 1",sub(lambda x:x["Q"]==1),main),("no bulge",sub(lambda x:x["b"].max()==0),main)):
        r,e,q=E.fit(E.sample(rw,P,"main",ct,names,GAM),nb=200); res[nm]=dict(A=r,e=e)
json.dump(res,open(OUT,"w"),indent=1); print(part,src,json.dumps(res)[:300])
