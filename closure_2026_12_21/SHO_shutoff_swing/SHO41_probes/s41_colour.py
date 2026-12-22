"""SHO41, after the run, decides nothing: do the tilt puzzle and the gap between the two fits go away once the star weight may differ? python3 s41_colour.py [1|2|3|4]   (needs cache/, as p41_run.py leaves it)
1 my tilts against the release's; 2 speed over the round relation against tilt, light, length, colour; 3 the first fit with a free star scale and a star weight that follows colour; 4 the second fit (I1) with a free star scale."""
import csv,os,pickle,sys,warnings; warnings.filterwarnings("ignore")
import numpy as np; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); sys.dont_write_bytecode=True
from multiprocessing import get_context
E=[35,42,49,57,63,69,74,78.1]; fl=lambda s:float(s) if s not in ("","nan",None) else np.nan
def rob(A,y):
    """robust straight-line fit: slopes, errors, scatter, all in per cent"""
    w=np.ones(len(y))
    for _ in range(40): c=np.linalg.lstsq(A*w[:,None],y*w,rcond=None)[0]; e=y-A@c; s=1.48*np.median(abs(e)); w=1/np.sqrt(1+(e/2/s)**2)
    C=np.linalg.inv((A*w[:,None]).T@(A*w[:,None]))*s*s; return 100*c,100*np.sqrt(np.diag(C)),100*s
def part12():
    import p41_fit as F
    L=open(os.path.join(HERE,"raw/structural_parameters.csv")).read().splitlines(); T={r["name"]:r for r in csv.DictReader(L[1:])}
    M=F.build("locked"); r=F.solve(M,"round",A=0); m0=M.model("round",np.zeros_like(r["T"]),r["G"]); y=[]; X=[]
    for i,o in enumerate(M.S): k=len(o.V); a=m0[i,:k]; b=M.r0[i,:k]; x=o.g.x; y.append(np.log((a@b)/(a@a))); X.append((x["inc"],np.log10(.5*x["L"]),np.log10(x["rd"]),x["gr"],np.degrees(fl(T[x["n"]].get("inclination|Ri24:r")))))
    y=np.array(y); inc,ls,rd,gr,ir=np.array(X).T; print(len(y),"discs. 1: tilt in the release minus mine, degrees (scatter), by my tilt",E,":"," ".join(f"{np.nanmedian((ir-inc)[(inc>=a)&(inc<b)]):+.1f}({np.nanstd((ir-inc)[(inc>=a)&(inc<b)]):.1f})" for a,b in zip(E[:-1],E[1:])))
    o=np.ones(len(y)); V=dict(tilt=(inc-60)/10,light=ls-10.4,length=rd-.55,colour=gr-.55); print("2: speed over the round relation, per cent, per 10 degrees of tilt, per dex of star light, per dex of disc length, per magnitude of g - r")
    for n in (("tilt",),("tilt","light"),("tilt","length"),("tilt","colour"),("tilt","light","length"),("tilt","light","length","colour")): c,e,s=rob(np.stack([o]+[V[k] for k in n],1),y); print("   "," ".join(f"{k} {a:+.1f} +- {b:.1f}" for k,a,b in zip(n,c[1:],e[1:])),f"| scatter {s:.1f}")
    print("    middle g - r by my tilt:"," ".join(f"{np.median(gr[(inc>=a)&(inc<b)]):.2f}" for a,b in zip(E[:-1],E[1:])),"| middle log star mass:"," ".join(f"{np.median(ls[(inc>=a)&(inc<b)]):.2f}" for a,b in zip(E[:-1],E[1:])))
def setup():
    import p41_fit as F
    if "cu" in F.STEP: return F
    lnp0=F.Many.lnp
    def lnp(s,law,t,G):
        if "cu" not in G and "cm" not in G: return lnp0(s,law,t,G)
        sh=(G.get("cu",0.)*(s.gr-.55)+G.get("cm",0.)*(s.ls-10.4))*F.LN/s.sig[:,0]; t=t.copy(); t[:,0]=t[:,0]+sh; return lnp0(s,law,t,G)
    F.Many.lnp=lnp; F.Many.ARR=F.Many.ARR+("gr","ls","inc"); F.STEP.update(cu=.1,cm=.05); F.LIM.update(cu=.6,cm=.3); return F
CASES=("frozen","star scale free by 0.1 dex","the same + colour","the same + colour + star light"); PK={"all":None,"tilt<57":lambda g:g.x["inc"]<57,"tilt>57":lambda g:g.x["inc"]>=57}
def job(a):
    F=setup(); c,p,l=a; M=F.build("locked",pick=PK[p]); M.gr=np.array([o.g.x["gr"] for o in M.S]); M.ls=np.array([np.log10(.5*o.g.x["L"]) for o in M.S]); M.inc=np.array([o.g.x["inc"] for o in M.S]); fr=F.FREE+((),("lu",),("lu","cu"),("lu","cu","cm"))[c]; q={k:v for k,v in dict(lu=.1*F.LN,cu=1.,cm=.3).items() if k in fr}
    r=F.solve(M,l,A=0 if l=="round" else None,free=fr,pri=q); f1=F.solve(M,l,A=1,free=fr,pri=q)["F"] if l!="round" and p=="all" else np.nan; return a,(r["F"],r["G"],r["err"],f1,M.n)
def part3():
    J=[(c,p,l) for c in range(4) for p in PK for l in ("round","action","settling") if p=="all" or l=="round"]
    with get_context("fork").Pool(5) as pool: O=dict(pool.map(job,J,chunksize=1))
    print("3: first fit. -2 ln L of the round relation; a0 in 1e-10 m/s^2; star scale in solar units (the frozen fit holds 0.50)")
    for c,name in enumerate(CASES):
        f0,g,e,_,n=O[c,"all","round"]; ex=" ".join(f"{t} {g[k]:+.2f} +- {e[k]:.2f}" for k,t in (("cu","dex of star weight per magnitude of g - r"),("cm","per dex of star light")) if k in g); print(f"  {name}: round {f0:.1f}, {n} discs | a0 {np.exp(g['la'])*1e10:.2f} +- {np.exp(g['la'])*1e10*e['la']:.2f}, star scale {.5*np.exp(g.get('lu',0)):.2f} {ex}")
        for l in ("action","settling"): f,g,e,f1,_=O[c,"all",l]; print(f"      size of {l:9s} {g['A']:+.2f} +- {e['A']:.2f}; best {f-f0:+.1f}, at full strength {f1-f0:+.1f} against round")
        a,b=O[c,"tilt<57","round"],O[c,"tilt>57","round"]; d=a[1]["la"]-b[1]["la"]; print(f"      ln a0, discs tilted less than 57 degrees ({a[4]}) minus the others ({b[4]}): {d:+.2f} +- {np.hypot(a[2]['la'],b[2]['la']):.2f}; two groups better by {f0-a[0]-b[0]:.1f}",flush=True)
def job4(a):
    sys.path.insert(0,os.path.join(HERE,"I1_independent")); import i1_fit as I
    law,z,w=a; sp=I.SP.copy(); sp[6]=w*I.L10; s=I.Sam("locked",law); p,l,e,_=s.fit(np.log([.015,.062,.067,.617,1.16]),sp=sp,fixed={} if z is None else {7:z},hess=z is None); return a,(p,l,e)
def part4():
    with get_context("fork").Pool(5) as po: O=dict(po.map(job4,[(k,z,w) for k in "AB" for z in (None,0.,1.) for w in (0.,.1)],chunksize=1))
    print("4: second fit (I1), A = the action's field, B = the settling rule")
    for w in (0.,.1):
        for k in "AB": p,l,e=O[k,None,w]; print(f"  star scale free by {w} dex | {k} {p[7]:+.2f} +- {e[7]:.2f} | a0 {np.exp(p[0]):.2f}, star scale {np.exp(p[6]):.2f} | held at 0 {O[k,0.,w][1]-l:+.1f}, at 1 {O[k,1.,w][1]-l:+.1f}, so full strength against round {O[k,1.,w][1]-O[k,0.,w][1]:+.1f}",flush=True)
if __name__=="__main__":
    a=sys.argv[1:] or ["1","3","4"]
    if "1" in a or "2" in a: part12()
    if "3" in a: part3()
    if "4" in a: part4()
