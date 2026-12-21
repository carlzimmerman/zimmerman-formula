#!/usr/bin/env python3
"""SHO31 step 3: G2 run for real. python3 sho31_g2.py canonical|alt [MUTATE] ; about 3 GB, one thread.
The committed estimator (SFA1's preamble: ARA6 bins, TWR1 pipeline) is exec'd read-only from its text; only the boost table is this lane's own."""
import os, sys, json, math, time, io, contextlib
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
sys.dont_write_bytecode=True
HERE=os.path.dirname(os.path.abspath(__file__)); REPO=os.path.abspath(os.path.join(HERE,"..","..","..")); sys.path.insert(0,HERE)
import numpy as np, own
from scipy.interpolate import RegularGridInterpolator
FT=sys.argv[1]; MUT="MUTATE" in sys.argv; K={"canonical":"can","alt":"alt"}[FT]; TAG=f"{FT}{'_MUTATE' if MUT else ''}"
SRCP=os.path.join(REPO,"closure_2026_12_08/SFA1_symmetric_filter_action/sfa1.py"); src=open(SRCP).read()
pre=src[:src.index("# ================================================================================================ STAGE 1 (controls only)")]
argv=sys.argv; sys.argv=[SRCP,"stage1"]; ns={"__file__":SRCP,"__name__":"sfa1_pre"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(pre,"sfa1.py:preamble","exec"),ns)
sys.argv=argv
OUT=[]; FAILS=list(ns["FAILS"])
def P(s=""): print(s,flush=True); OUT.append(str(s))
def check(n,ok,m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: FAILS.append(n)
A0=ns["A0"][FT]; KAU=ns["KAU"]; popF=ns["popF"]; PL=ns["PL"]; GP,MSP=ns["GP"],ns["MSP"]; draw=ns["draw"]; fit=ns["fit"]; vt=ns["vt_custom"]; BAND=ns["BAND"][FT]
check("record_controls",not ns["FAILS"],"the record's own pins and replay controls pass inside this run")
NEW=[310001,310002,310003,310004]; SETS={"S4":ns["SAVED"][FT],"EXT":ns["EXT"]}
for s in NEW:
    r=np.random.default_rng(s); SETS[f"N{s}"]=[draw(r) for _ in range(16)]
XO=np.geomspace(1e-2,3e2,150); XI=np.geomspace(0.25,4.0,25)
def table(gext,a0,resp=True):
    ye=own.newt_of_total(gext/a0); T=np.array([own.boost(XO,xi,ye,npd=40,nmu=64,resp=resp) for xi in XI])
    return RegularGridInterpolator((np.log(XI),np.log(XO)),T,method="cubic")
def dense(R):
    a=np.linspace(math.log(XI[0]),math.log(XI[-1]),200); b=np.linspace(math.log(XO[0]),math.log(XO[-1]),900); M=np.meshgrid(a,b,indexing="ij")
    return RegularGridInterpolator((a,b),R(np.column_stack([M[0].ravel(),M[1].ravel()])).reshape(200,900))
TC={}
def gam(pop,ell,gext,a0,G_,MS_,resp=True):
    k=(gext,a0,resp)
    if k not in TC: TC[k]=dense(table(*k))
    xi=ell*KAU/np.sqrt(G_*pop["Mt"]*MS_/a0); x=(pop["g_true"]/a0)**-0.5
    return 1+TC[k](np.column_stack([np.log(np.clip(xi,XI[0],XI[-1])),np.log(np.clip(x,XO[0],XO[-1]))])),float(np.mean((xi<XI[0])|(xi>XI[-1])))
RES={}
def run(name,ell,gext,a0=A0,sets=("S4","EXT")+tuple(f"N{s}" for s in NEW),resp=True):
    t0=time.time(); g,cl=gam(popF,ell,gext,a0,PL["G"],PL["MSUN"],resp); t=ns["template"](g,FT); c=float(ns["chi2"](t)); r=dict(ell=ell,gext=gext,a0=a0,chi2=c,template=t.tolist(),clip=cl)
    for s in sets:
        st=0 if s=="S4" else 1; tail=[] if s in("S4","EXT") else [int(s[1:])]
        r[s]=[fit(FT,vt(p,np.sqrt(np.maximum(gam(p,ell,gext,a0,GP,MSP,resp)[0],0))),p,np.random.default_rng([20261208,0 if FT=="canonical" else 1,k,st]+tail)) for k,p in enumerate(SETS[s])]
    RES[name]=r; allp=[v for s in sets for v in r[s]]; n=len(allp)
    if n>=16:
        a=np.array(allp); m=a.mean(); se=a.std(ddof=1)/math.sqrt(n); r["all"]=[m,se,float(a.std(ddof=1))]
    fm=" ".join(f"{s} {np.mean(r[s]):.4f}{'*' if BAND[0]<=np.mean(r[s])<=BAND[1] else ' '}" for s in sets)
    P(f"  {name:34s} ell {ell:6.3f} g {gext*1e10:5.3f} a0 {a0*1e11:6.3f} | chi2 {c:6.2f}{'*' if c<=14.067 else ' '} | {fm} | "+(f"all {n}: {m:.4f} +- {se:.4f}{'*' if BAND[0]<=m<=BAND[1] else ' '}, one population scatters {r['all'][2]:.4f}" if n>=16 else "")+f"  [{time.time()-t0:.0f}s]")
    json.dump(RES,open(os.path.join(HERE,f"g2_{TAG}.json"),"w"),indent=0,default=float); return r
L={"canonical":6.978,"alt":7.234}[FT]; REC={"canonical":(12.404,1.1631,1.1670),"alt":(13.279,1.2194,1.1972)}[FT]
P(f"SHO31 G2 {TAG}: band {BAND}, bins line 14.067; * = inside. Common random numbers across rows. S4, EXT = the record's seeds; N = this lane's seeds")
if MUT:
    r=run("filter on source side only",L,1.9e-10,sets=("S4",),resp=False); m=np.mean(r["S4"])
    check("model_in_band",BAND[0]<=m<=BAND[1] and r["chi2"]<=14.067 and abs(m-REC[1])<0.003,f"mutated boost gives {m:.4f}, chi2 {r['chi2']:.2f}")
else:
    r=run("model A, record's field",L,1.9e-10); check("reproduces_record",abs(r["chi2"]-REC[0])<0.02 and abs(np.mean(r["S4"])-REC[1])<0.0013 and abs(np.mean(r["EXT"])-REC[2])<0.0013,f"record {REC}")
    run("model A, field of G1 (1.778)",L,1.778e-10); run("model A, field 2.32",L,2.32e-10)
    s=("S4","EXT","N310001","N310002")
    for d in (-1,1): run(f"a0 {d:+d} sigma (16.4 per cent)",L,1.9e-10,A0*(1+0.164*d),s)
    for l in (6.0,6.5,6.75,7.0,7.25,7.5,7.75,8.0,8.5): run(f"length scan {l}",l,1.9e-10)
    for l in (6.5,7.0,7.5,8.0): run(f"length scan {l}, 1.778",l,1.778e-10,A0,s)
    for l in (6.5,7.0,7.5,8.0): run(f"length scan {l}, 2.32",l,2.32e-10,A0,s)
    for d in (-1,1):
        for l in (6.0,6.5,7.5,8.0,8.5): run(f"a0 {d:+d} sigma, length {l}",l,1.9e-10,A0*(1+0.164*d),s)
    run("no filter (bare law)",0.0,1.9e-10,A0,s) if False else None
import resource
P(f"peak memory {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024**3:.2f} GB; {len(FAILS)} FAIL {FAILS}")
open(os.path.join(HERE,f"sho31_g2_{TAG}.out"),"w").write("\n".join(OUT)+"\n"); sys.exit(1 if FAILS else 0)
