"""R7: simulated copies of set A with per-galaxy gains kept (to set the thresholds of the next test). Truth: K even = settling rule, odd = tipped cloud (solver tables). noise as the fit assumes, plus optional extra scatter X between galaxies in the size of non-circular motion.
r7_mock2.py mock K | words"""
import os,sys,json,glob,numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import r7_attack as A
Y,F,O,L=A.Y,A.F,A.O,A.L; SET=A.SETTLE; TIP=Y.load("tip02")
def mock(k,nz=F.C.LANE):
    r=np.random.default_rng(9100+k); V={}; f=(SET,TIP)[k%2]; OR=O.ord_("10")
    for n in F.names("A"):
        x=F.NM[n]; g=F.Gx(x,[f(x),OR(x)],cls="SCUX"); v=x["V"].copy()
        if g.ok: M=g.curve(r.normal(size=4),dict(la=F.L0,A=[1.,1.],q=[1.,1.]))[0]; Lc=np.linalg.cholesky(np.diag(g.e**2+1e-9)+nz[0]**2*np.outer(M,M)*nz[1]**g.lag); v[np.flatnonzero(g.k)[g.c]]=np.maximum(M+Lc@r.normal(size=len(M)),2.)
        V[n]=v
    o=dict(kind=k%2)
    for z in ("clean",):
        G=F.build(F.names("A"),tabs=[Y.T,OR,SET,TIP],V=V,cut=Y.SAM[z]); w=dict(q=None,nb=2); q={l:list(map(float,F.fit(G,A=a,**w)["each"])) for l,a in (("round",[0.,1.,0.,0.]),("action",[1.,1.,0.,0.]),("settling",[0.,1.,1.,0.]),("tipped",[0.,1.,0.,1.]))}; o[z]=q
    json.dump(o,open(os.path.join(L,"parts",f"r7_mockb{k}.json"),"w"))
if __name__=="__main__":
    if sys.argv[1]=="mock": mock(int(sys.argv[2]))
    else:
        D=[json.load(open(f)) for f in glob.glob(os.path.join(L,"parts","r7_mockb*.json"))]
        for kind,nm in enumerate(("settling rule","tipped cloud")):
            d=[x["clean"] for x in D if x["kind"]==kind]; R=[]
            for q in d:
                e=np.array(q["settling"])-np.array(q["tipped"]); u=np.array(q["round"])-np.array(q["tipped"]); s=np.sort(e)[::-1]; t=np.sort(u)[::-1]; R.append((e.sum(),s[3:].sum(),e.sum()/(e.std()*np.sqrt(len(e))),u.sum(),t[3:].sum(),u.sum()/(u.std()*np.sqrt(len(u)))))
            R=np.array(R); print(f"truth {nm}: {len(R)} sets"); [print(f"   {l:42s} mean {R[:,j].mean():+6.1f} sd {R[:,j].std(ddof=1):5.1f} range {R[:,j].min():+6.1f} to {R[:,j].max():+6.1f}") for j,l in enumerate(("tipped over settling","  without best three","  in errors","tipped over round","  without best three","  in errors"))]
            print("   share of sets with tipped over settling >= 9 and > 0 without best three:",round(float(((R[:,0]>=9)&(R[:,1]>0)).mean()),2),"| <= -9:",round(float((R[:,0]<=-9).mean()),2))
