#!/usr/bin/env python3
"""SHO31: Sun and planets, allowed region, Pal 4, SPARC, unused predictions. python3 sho31.py [MUTATE]
MUTATE: (i) the response side of the filter is dropped at the Sun, (ii) the environment switch is removed. Both must FAIL."""
import os,sys,json,math,csv,glob,io,contextlib
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
sys.dont_write_bytecode=True
HERE=os.path.dirname(os.path.abspath(__file__)); REPO=os.path.abspath(os.path.join(HERE,"..","..","..")); sys.path.insert(0,HERE); rel=lambda p:os.path.join(REPO,p)
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
import own
from own import A0,PARK,HEES,AU,PC,G,MSUN,solar,nu1,newt_of_total
np.seterr(all="ignore")
MUT="MUTATE" in sys.argv; TAG="_MUTATE" if MUT else ""; OUT=[]; FAILS=[]; TAB={}
def P(s=""): print(s,flush=True); OUT.append(str(s))
def check(n,ok,m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: FAILS.append(n)
FT=(("can","canonical",6.978),("alt","alt",7.234)); LHI=30.0; XC=0.12; S15=0.164
P(f"SHO31{TAG}. Information only; footings never pooled; kappa = 1/2 FITTED")

P("\n== 1. Controls of the own solver")
ye=50.0; lam=ye*(nu1(ye*1.0001)-nu1(ye*.9999))/(ye*.0002); n2=(4*np.pi)**-1.5; tr,zz=own.sun(1.0,ye)
check("linear_limit",abs(tr/(4*np.pi*(nu1(ye)+lam/3)*n2)-1)<1e-5 and abs(1.5*(zz-tr/3)/(8*np.pi/15*lam*n2)-1)<1e-4,"strong-field limit equals the closed forms for pull and quadrupole")
a=solar("can",6.978,1.778e-10,"actual"); b=solar("can",6.978,1.778e-10,"actual",npd=128,nmu=192); check("grid",abs(a["Q2"]/b["Q2"]-1)<1e-6 and abs(a["Saturn"]/b["Saturn"]-1)<1e-6,"doubling the grid changes nothing at 1e-6")

P("\n== 2. Sun and planets (part of each line; Q2 line 5.2e-27; Mars 1.40e-15, Saturn 6.9e-15 m/s^2)")
P("field read as the actual pull (record's convention, converted through the law) or as the Newtonian pull")
SUN={}
for k,f,l in FT:
    for g in (1.778e-10,1.9e-10,2.078e-10,2.32e-10):
        for rd in ("actual","newtonian"):
            s=solar(k,l,g,rd,resp=not MUT); SUN[f"{f}|{g}|{rd}"]=s
            P(f"  [{f:9s}] l {l} kAU, field {g*1e10:.3f} {rd:9s}: Q2 {s['Q2']:.3e} = {s['Q2']/PARK:.3f} | Earth {s['Earth']:.3f} Mars {s['Mars']:.3f} Saturn {s['Saturn']:.3f} | Saturn with the quadrupole added at its worst angle {s['Sat_tot']:.3f}")
    s=SUN[f"{f}|1.778e-10|actual"]; t=SUN[f"{f}|2.32e-10|actual"]
    check(f"G1_{f}",max(s["Q2"],t["Q2"])<=PARK,f"Q2 {s['Q2']:.2e} at 1.778, {t['Q2']:.2e} at 2.32")
    check(f"G3_{f}",max(s["Saturn"],s["Mars"],t["Saturn"],t["Mars"])<=1,f"Saturn {s['Saturn']:.3f} at 1.778, {t['Saturn']:.3f} at 2.32")
TAB["sun"]=SUN

if not MUT:
    P("\n== 3. Allowed near length against field and a0. Floor: Saturn. Ceiling and second floor: G2 band and bins, from this lane's own G2 runs")
    FL={}
    for k,f,l in FT:
        for d in (-1,0,1):
            a0=A0[k]*(1+S15*d); r=[]
            for g in np.arange(1.70,2.401,0.05):
                r.append(brentq(lambda x:solar(k,x,g*1e-10,"actual",a0,npd=32,nmu=64)["Saturn"]-1,4,12,xtol=1e-4))
            FL[f"{f}|{d}"]=r; P(f"  [{f}] a0 {d:+d} sigma: shortest length Saturn allows (kAU), field 1.70 to 2.40 in steps of 0.05: "+" ".join(f"{x:.2f}" for x in r))
        # Saturn against a0 at the kept length
        P(f"  [{f}] length kept at {l}: Saturn at the gate field for a0 -1, 0, +1 sigma: "+" ".join(f"{solar(k,l,1.778e-10,'actual',A0[k]*(1+S15*d))['Saturn']:.3f}" for d in(-1,0,1))
          +"; largest a0 it survives: "+f"{100*(brentq(lambda q:solar(k,l,1.778e-10,'actual',A0[k]*q)['Saturn']-1,.8,1.5)-1):+.1f} per cent"+f"; smallest field: {brentq(lambda g:solar(k,l,g*1e-10,'actual')['Saturn']-1,1.2,2.2):.3f}e-10")
    TAB["saturn_floor"]=dict(fields=list(np.arange(1.70,2.401,0.05)),**FL)
    W={}
    for k,f,l in FT:
        J=json.load(open(os.path.join(HERE,f"g2_{f}.json"))); lo,hi={"canonical":(1.1614,1.1814),"alt":(1.1917,1.2267)}[f]
        # smooth fits of pooled gamma and chi2 in (length, field), and at a0 +-1 sigma in length
        def pts(cond): return [r for r in J.values() if cond(r)]
        base=pts(lambda r:abs(r["a0"]/J["model A, record's field"]["a0"]-1)<1e-9)
        def mean(r,w): return np.mean(r[w]) if w in("S4","EXT") else np.mean(r["S4"]+r["EXT"]+r["N310001"]+r["N310002"])
        def fitf(w):
            L_=np.array([r["ell"]-7 for r in base]); g_=np.array([r["gext"]*1e10-2 for r in base]); y=np.array([r["chi2"] if w=="chi2" else mean(r,w) for r in base])
            A=lambda L,g:np.stack([np.ones_like(L),L,g,L*L,g*g,L*g],-1); c,*_=np.linalg.lstsq(A(L_,g_),y,rcond=None); res=float(np.abs(A(L_,g_)@c-y).max())
            return (lambda L,g:float(A(np.array(L-7.),np.array(g-2.))@c)),res
        F={w:fitf(w) for w in("S4","EXT","all","chi2")}; P(f"  [{f}] smooth fits to the G2 runs, largest miss: "+", ".join(f"{w} {v[1]:.4f}" for w,v in F.items()))
        ls=np.arange(5.5,9.5001,0.01); gs=np.arange(1.70,2.401,0.01)
        sat=CubicSpline(np.arange(1.70,2.401,0.05),FL[f"{f}|0"])
        for nm,sets in (("record's two settings (S4 and EXT)",("S4","EXT")),("mean of 52 populations",("all",))):
            row={}
            for g in gs:
                ok=[x for x in ls if x>=sat(g) and F["chi2"][0](x,g)<=14.067 and all(lo<=F[w][0](x,g)<=hi for w in sets)]
                row[round(float(g),2)]=(round(float(min(ok)),2),round(float(max(ok)),2)) if ok else None
            W[f"{f}|{nm}"]={str(q):v for q,v in row.items()}
            P(f"  [{f}] {nm}: allowed length (kAU) by field, one field used for Sun and binaries: "+"; ".join(f"{q:.2f}: {('%.2f to %.2f'%row[q]) if row[q] else 'none'}" for q in (1.70,1.75,1.78,1.80,1.85,1.90,1.95,2.00,2.05,2.10,2.20,2.32)))
            inn=[q for q,v in row.items() if v and v[0]<=l<=v[1]]; P(f"      SHO25's length {l}: allowed for fields {f'{min(inn):.2f} to {max(inn):.2f}' if inn else 'none'}")
        # one field for everything at the gate's value
        P(f"  [{f}] SHO25's length at ONE field: "+"; ".join(f"{g}: S4 {np.mean(J[n]['S4']):.4f}, EXT {np.mean(J[n]['EXT']):.4f}, all {J[n]['all'][0]:.4f}, chi2 {J[n]['chi2']:.2f}" for g,n in ((1.778,"model A, field of G1 (1.778)"),(1.9,"model A, record's field"),(2.32,"model A, field 2.32"))))
        # scatter of the 4-population setting
        for n in ("model A, record's field","model A, field of G1 (1.778)"):
            r=J[n]; new=np.array(sum((r[s] for s in r if s.startswith("N31")),[])); rng=np.random.default_rng(5); m4=rng.choice(new,(20000,4)).mean(1); m16=rng.choice(new,(20000,16)).mean(1)
            P(f"      {n}: a fresh draw of 4 populations lands in the band {np.mean((m4>=lo)&(m4<=hi)):.2f} of the time (scatter {m4.std():.4f}), of 16 populations {np.mean((m16>=lo)&(m16<=hi)):.2f} (scatter {m16.std():.4f})")
        # a0 moved: refit length?
        for d in (-1,1):
            a=[r for r in J.values() if abs(r["a0"]/J["model A, record's field"]["a0"]-(1+S15*d))<1e-6]; a.sort(key=lambda r:r["ell"]); L_=np.array([r["ell"] for r in a]); y=np.array([mean(r,"all") for r in a]); c2=np.array([r["chi2"] for r in a]); xs=np.arange(6,8.501,.01)
            Y=np.polyval(np.polyfit(L_,y,2),xs); C=np.polyval(np.polyfit(L_,c2,2),xs); fl=CubicSpline(np.arange(1.70,2.401,0.05),FL[f"{f}|{d}"])(1.9); ok=xs[(Y>=lo)&(Y<=hi)&(C<=14.067)&(xs>=fl)]
            P(f"      a0 {d:+d} sigma, length refitted, field 1.9: "+(f"{ok.min():.2f} to {ok.max():.2f} kAU" if len(ok) else "none between 6 and 8.5 kAU")+f" (Saturn floor {fl:.2f}, G2 {Y[0]:.3f} at 6 to {Y[-1]:.3f} at 8.5, bins chi2 {C.min():.1f} to {C.max():.1f})")
            n=f"a0 {d:+d} sigma (16.4 per cent)"; P(f"      a0 {d:+d} sigma, length kept: S4 {np.mean(J[n]['S4']):.4f}, all {J[n]['all'][0]:.4f}, chi2 {J[n]['chi2']:.2f} (band {lo} to {hi})")
    TAB["window"]=W

# ------------------------------------------------------------------ extended bodies: own filter on any round mass profile
GG,GW=np.polynomial.legendre.leggauss(96); GM_,GWM=np.polynomial.legendre.leggauss(64)
def filt(r,m,xi):
    """enclosed mass after the Gaussian filter: integral of m(a) (-dW/da)"""
    if xi<=0: return m
    S=CubicSpline(np.log(r),m); out=np.empty_like(m); b0=0.02*xi
    def one(b):
        lo,hi=max(0.0,b-9*xi),b+9*xi; e=np.linspace(lo,hi,4); tot=0
        for q in range(3):
            a=e[q]+(GG+1)/2*(e[q+1]-e[q]); w=GW*(e[q+1]-e[q])/2; em=np.exp(-((a-b)/xi)**2/2); ep=np.exp(-((a+b)/xi)**2/2); c=1/(np.sqrt(2*np.pi)*xi)
            dW=c*(ep-em)+(xi/np.sqrt(2*np.pi))*((em-ep)/a**2+((a-b)*em-(a+b)*ep)/(a*xi**2)); ma=np.where(a<r[0],m[0]*(a/r[0])**3,S(np.log(np.clip(a,r[0],r[-1])))); tot+=np.sum(w*ma*(-dW))
        return tot
    small=None
    for i,b in enumerate(r):
        if b<b0:
            if small is None: small=one(b0)
            out[i]=small*(b/b0)**3
        else: out[i]=one(b)
    return out
def pull(r,m,xi,ye):
    """angular mean of the total pull, units a0; r in the unit length, m = G M(<r)/(a0 r_unit^2), xi in unit length"""
    mk=filt(r,m,xi); g=mk/r**2; Y=np.sqrt(g[:,None]**2+ye*ye+2*g[:,None]*ye*GM_); n=nu1(Y); ne=nu1(ye) if ye>0 else 0
    F=r**2*0.5*((n*(g[:,None]+ye*GM_)-ne*ye*GM_)@GWM); return (m+filt(r,F,xi))/r**2
def length_pc(X,l_near,lhi=None):
    lo=l_near*1e3*AU/PC; h=(LHI if lhi is None else lhi); h=lo if MUT else h; return math.sqrt(lo*lo+(h*h-lo*lo)*math.exp(-(X/XC)**2))

P("\n== 4. Pal 4 through P4R1's likelihood, own filtered field")
PS=open(rel("closure_2026_12_07/PAL1_outer_halo_globulars/pal1.py")).read(); RS=open(rel("closure_2026_12_08/P4R1_pal4_robustness/p4r1.py")).read(); argv=sys.argv; sys.argv=[argv[0]]
ns={"__file__":rel("closure_2026_12_07/PAL1_outer_halo_globulars/pal1.py"),"__name__":"slice"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(PS[:PS.index("# ------------------------------------------------------------------ K2 Newton limit")],ns); ns["UPSG"]=np.geomspace(0.1,8.0,15)
    exec(PS[PS.index("# ------------------------------------------------------------------ binaries and likelihoods"):PS.index("# ------------------------------------------------------------------ words")],ns)
    import time
    rs={"np":np,"math":math,"json":json,"os":os,"time":time,"HERE":rel("closure_2026_12_08/P4R1_pal4_robustness"),"REPO":REPO,"T0":0,"MUTATE":False,"ns":ns,"P":lambda *a:None,"PAL1DIR":rel("closure_2026_12_07/PAL1_outer_halo_globulars"),
        "PAL1CHK":{"K0":{"value":"0"}},"CHK":{},"check":lambda *a:None}
    exec(RS[RS.index("np_ = np; G, Msun"):RS.index("# ------------------------------------------------------------------ K0: PAL1 reproduced")],rs)
sys.argv=argv
P4J=json.load(open(rel("closure_2026_12_08/P4R1_pal4_robustness/p4r1.json"))); UPSG=ns["UPSG"]; RR=np.geomspace(1e-3,3e3,260)
def plum(am_pc,Mtot,a0): return G*Mtot*MSUN/(a0*(am_pc*PC)**2)*RR**3/(1+RR**2)**1.5
P4={}
for k,f,l in FT:
    a0=A0[k]
    for ek in ("E_lo","E_mid","E_hi"):
        for n in ("Pal 4","NGC 2419"):
            g=ns["GC"][n]; X=newt_of_total(float(ns["g_of"](f,ek,g["RGC"]*ns["kpc"]))/a0)
            for s in (1.0,1.3):
                am=s*g["rhl"]; Rb=g["Rbin_pc"]/am; un=math.sqrt(a0*am*PC)/1e3
                for col,lp in (("9000",0.0),("9030",length_pc(X,l))):
                    rs["TABS"][rs["tkey"](f,ek,n,s)][col]=[math.sqrt(ns["jeans_t"](RR,pull(RR,plum(am,u*g["LV"],a0),lp/am,X),[Rb],1/s)[0][0])*un for u in UPSG]
            if ek=="E_mid" and n=="Pal 4": P(f"  [{f}] key at Pal 4 X = {X:.4f}, length there {length_pc(X,l):.2f} pc")
    cells={q:v["cfg"] for q,v in P4J["results"][f]["cells"].items() if v["justified"]}
    for col,nm in ((9000,"no filter"),(9030,"model A")):
        r={q:rs["cell"](f,col,c,need_p=q in("central","corner")) for q,c in cells.items()}; c,kk=r["central"],r["corner"]; bad=[q for q,v in r.items() if v["Delta"]>=3.84]; P4[f"{f}|{nm}"]={q:v["Delta"] for q,v in r.items()}
        P(f"  [{f}] {nm:9s}: central Delta {c['Delta']:+.2f}, p {c['p_R']:.3f}, sigma {c['sig_R']:.2f} (Newton {c['sig_N']:.2f}, measured {c['obs']:.2f}); corner Delta {kk['Delta']:+.2f}, p {kk['p_R']:.3f}; cells rejecting {len(bad)} of {len(r)}")
        if col==9000: check(f"pal4_control_{f}",c["Delta"]>=3.84,"without a filter the law is rejected, as on record")
        else: check(f"G6_{f}",not bad and c["p_R"]>=0.05 and kk["p_R"]>=0.05,"no justified cell rejects model A, central and corner p above 0.05")
TAB["pal4"]=P4

P("\n== 5. SPARC (G10a), 30 pc everywhere = worst case")
for k,f,l in FT:
    a0=A0[k]; dd=[]
    for fn in sorted(glob.glob(rel("real_research/data/sparc_data/*_rotmod.dat"))):
        d=np.genfromtxt(fn,comments="#")
        if d.ndim!=2 or len(d)<3: continue
        R,Vo,eV,Vg,Vd,Vb=(d[:,j] for j in range(6)); B=Vg*np.abs(Vg)+.5*Vd*np.abs(Vd)+.7*Vb*np.abs(Vb); q=(R>0)&(Vo>0)&(eV/np.maximum(Vo,1e-9)<.1)&(B>0)
        if q.sum()<3: continue
        R=R[q]*1e3; m=np.maximum.accumulate(B[q]*1e6*R*PC)/(a0*PC*PC); r=np.geomspace(min(R[0]/10,3),R[-1]*5,140)
        mr=np.where(r<R[0],m[0]*(r/R[0])**3,np.exp(np.interp(np.log(r),np.log(R),np.log(m)))); dd+=list(np.interp(np.log(R),np.log(r),np.log10(pull(r,mr,LHI if not MUT else length_pc(0,l),0.)/pull(r,mr,0.,0.))))
    dd=np.array(dd); rm=float(np.sqrt(np.mean(dd**2))); r0={"canonical":0.05626,"alt":0.05583}[f]
    P(f"  [{f}] {len(dd)} points: change rms {rm:.5f} dex, largest {np.abs(dd).max():.4f}; the record's scatter {r0} (carried) becomes at most {r0+rm:.4f}"); check(f"G10a_{f}",r0+rm<=0.066,"under 0.0660 dex")

P("\n== 6. What was not used in choosing the numbers")
rows=[x for x in csv.DictReader(open(rel("real_research/data/dsph/lvd_dwarf_mw.csv")))]; D=[]
for x in rows:
    try: s,e1,e2,mv,rh,dg=(float(x[c]) for c in("vlos_sigma","vlos_sigma_em","vlos_sigma_ep","M_V","rhalf_physical","distance_gc"))
    except ValueError: continue
    if mv<-8 or x["name"] in("LMC","SMC","Sagittarius"): continue
    D.append((x["name"],s,(e1+e2)/2,10**(-.4*(mv-4.83)),rh,dg))
def test(name,L,k,f,l,verbose):
    a0=A0[k]; res=[]
    for nm,s,e,lum,rh,dg,ups,Rb in L:
        X=newt_of_total(float(ns["g_of"](f,"E_mid",dg*ns["kpc"]))/a0); lp=length_pc(X,l); un=math.sqrt(a0*rh*PC)/1e3; m=plum(rh,ups*lum,a0); pr=[]
        for q in ("law","A","N"):
            gg=m/RR**2 if q=="N" else pull(RR,m,(lp if q=="A" else 0.)/rh,X); j=ns["jeans_t"](RR,gg,[Rb/rh if Rb else 1.0],1.0); pr.append(math.sqrt(j[0][0] if Rb else j[1])*un)
        res.append((nm,rh,X,lp,s,e,*pr))
    A=np.array([[*t[1:]] for t in res]); w2=(A[:,4]/A[:,3]/math.log(10))**2+0.075**2         # 0.15 dex in M/L = 0.075 in sigma
    off=[np.log10(A[:,3]/A[:,j]) for j in(5,6,7)]; c=[float(np.sum(o**2/w2)) for o in off]
    P(f"  [{f}] {name}, {len(L)} objects: median log10(measured/predicted) law {np.median(off[0]):+.3f}, model A {np.median(off[1]):+.3f}, Newton {np.median(off[2]):+.3f}; chi2 law {c[0]:.1f}, model A {c[1]:.1f}, Newton {c[2]:.1f}")
    if verbose:
        for t in res: P(f"      {t[0]:18s} size {t[1]:6.1f} pc, X {t[2]:.4f}, length {t[3]:5.1f} pc: measured {t[4]:.2f} +- {t[5]:.2f}; law {t[6]:.2f}, model A {t[7]:.2f}, Newton {t[8]:.2f}")
    return dict(chi2=c,med=[float(np.median(o)) for o in off],rows=res)
par={r[0]:r for r in (q.rstrip("\n").split("\t") for q in open(rel("real_research/data/globular_clusters/baumgardt_gc_parameters.tsv"),encoding="utf-8")) if len(r)>12 and not r[0].startswith("#")}
prof=[q.rstrip("\n").split("\t") for q in open(rel("real_research/data/globular_clusters/baumgardt_gc_veldisp_profiles.tsv"),encoding="utf-8")]; GCs=[]
for n in ("Pal 3","Crater","Pyxis","NGC 2419","Pal 14","Pal 15"):
    p=par[n]; DD,RG,Mm,ML,rh=(float(p[j].split("+-")[0].replace("10","10")) if j!=7 else None for j in(3,4,7,9,11)); mt=p[7]; Mm=float(mt.split("+-")[0])*10**float(mt.split("10")[-1].strip().lstrip("^") or 0); LV=Mm/ML
    for q in prof:
        if q[0]==n and q[6]=="RV": GCs.append((f"{n} at {float(q[1]):.0f}\"",float(q[3]),(float(q[4])+float(q[5]))/2,LV,rh,RG,1.6,float(q[1])/206265*DD*1e3))
SMALL=[x for x in D if x[4]<60]; BIG=[x for x in D if x[4]>=60]
for k,f,l in FT:
    v=k=="can"
    TAB[f"gc|{f}"]=test("outer clusters other than Pal 4 (mass-to-light 1.6)",GCs,k,f,l,v)
    TAB[f"noTides|{f}"]=test("  the same without Pal 14 and Pal 15",[g for g in GCs if g[0][:6] not in("Pal 14","Pal 15")],k,f,l,False)
    TAB[f"small|{f}"]=test("Milky Way dwarfs fainter than M_V -8, half-light radius under 60 pc (mass-to-light 2)",[(*x,2.0,None) for x in SMALL],k,f,l,v)
    test("  the same with mass-to-light 4",[(*x,4.0,None) for x in SMALL],k,f,l,False)
    TAB[f"big|{f}"]=test("  dwarfs over 60 pc",[(*x,2.0,None) for x in BIG],k,f,l,False)
json.dump(TAB,open(os.path.join(HERE,f"sho31_tables{TAG}.json"),"w"),indent=0,default=float)
P(f"\n{len(FAILS)} FAIL {FAILS}"); open(os.path.join(HERE,f"sho31{TAG}.out"),"w").write("\n".join(OUT)+"\n"); sys.exit(1 if FAILS else 0)
