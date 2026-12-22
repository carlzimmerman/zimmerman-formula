"""SYN18: all rows and both words, from the stored parts. python3 -B syn18_rows.py collect (needs $SYN18_SCRATCH; writes rows.json) ; python3 -B syn18_rows.py -> syn18_rows.out
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os,sys,json,math,numpy as np
sys.dont_write_bytecode=True; HERE=os.path.dirname(os.path.abspath(__file__)); REPO=os.path.abspath(os.path.join(HERE,*[".."]*3)); FT=("canonical","alt"); C=("MW ultra-faint","bright M31","Coma UDGs","MW classical","M31 others","LG field")
if sys.argv[1:]==["collect"]:
    S=os.environ["SYN18_SCRATCH"]; J=lambda p:json.load(open(p)); get=lambda r,f,c:(r["footings"][f]["coma"]["post"]["screened"]["main"]["post"] if c=="Coma UDGs" else r["footings"][f]["classes"][c]["stats"]["screened"])
    D=dict(mw={str(i):J(f"{S}/mw_{i}.json") for i in range(5)},mw2={str(i):J(f"{S}/mw_{i}_f2.json") for i in (0,3)},formA={k:J(f"{S}/formA_{k}.json") for k in ("0.1_72","1_72","10_72","1_96")},floors={f:J(f"{S}/../fl_{f}.json") for f in "QA"},
        dwarfs={t:{f:{c:dict(median=get(r,f,c)["median"],ci95=get(r,f,c)["ci95"]) for c in C} for f in FT} for t in ("Q_L24","Q_new","A_new") for r in [J(f"{S}/rb2_{t}.json")]})
    json.dump(D,open(HERE+"/rows.json","w"),indent=0); sys.exit()
D=json.load(open(HERE+"/rows.json")); O=open(HERE+"/syn18_rows.out","w"); BAD=0
def P(*x): print(*x,flush=True); print(*x,file=O,flush=True)
def ck(ok,m):
    global BAD; BAD+=not ok; P(("PASS " if ok else "FAIL ")+m)
g=lambda v:v[0] if isinstance(v,list) else v; law=lambda x:(x+np.sqrt(x*x+4*x))/2; lab=lambda s:"CONSISTENT" if s["ci95"][0]<=0<=s["ci95"][1] else "FAILS HIGH" if s["ci95"][0]>0 else "FAILS LOW"
P("R4c. Form A against form Q in ideal exponential discs, log10 of the speed over the round relation's"); worst=0
for k,o in D["formA"].items():
    n=np.array(o["gN"]); L=lambda e:np.log10((n+np.array(e))/law(n))/2; a,q,q2=L(o["A"]),L(o["Q"]),L(o["Q2"]); R=np.array(o["R"]); m=R>=.5; worst=max(worst,abs(a-q)[m].max()); P(f"   y0 {o['y0']:4g} grid {o['n']}: A "+" ".join(f"{v:+.3f}" for v in a)+f" | largest A minus Q beyond half a length {abs(a-q)[m].max():.3f}, two codes for Q differ by {abs(q2-q)[m].max():.4f}, last Newton step {o['hist'][-1]:.0e}")
a,b=(np.array(D["formA"][k]["A"]) for k in ("1_72","1_96")); ck(abs(a/b-1).max()<.01,f"finer grid moves form A's extra pull by at most {abs(a/b-1).max():.1e}"); ck(worst<.03,f"A and Q differ by at most {worst:.3f} dex (line 0.03): R4 need not be repeated for form A")
P("\nR5. Pull toward the plane 1.1 kpc above the Sun, over 2 pi G [Msun/pc^2]; measured 66.4 +- 2.2"); d={}
ROW=("low","middle lower","middle upper","high","McMillan (not in the row)")
for i in range(5):
    o=D["mw"][str(i)]; k=o["K1.1"]; v=[k["newton"]+x for x in k["extra"]]; P(f"   {ROW[i]:26s} Newton {k['newton']:6.2f}; this law {v[0]:6.2f} / {v[1]:6.2f}; finer grid moves the extra by {max(abs(x/y-1) for x,y in zip(o['fine'],k['extra'])):.1e}; law switched off gives Newton to {k['check']/k['newton']-1:+.3f}")
    if i<4: d[i]=[(x-66.4)/2.2 for x in v]
for j,f in enumerate(FT):
    z=min(d[i][j] for i in d); y=D["mw"]["0"]["K1.1"]["newton"]; a0=(9.3603e-11,1.1312e-10)[j]/(2*math.pi*6.6743e-11)*(3.0857e16**2/1.98841e30); P(f"WORD R5 {f}: {'EXCLUDED' if z>3 else 'NOT EXCLUDED'} (nearest row {z:.1f} errors above; the record's exact field {(2.02,3.91)[j]}); the law for a wide flat sheet of the same column, by itself: {a0*law(y/a0):.1f}")
P("   second filter, low and high row: "+"; ".join(f"{D['mw2'][i]['K1.1']['newton']+D['mw2'][i]['K1.1']['extra'][0]:.1f} / {D['mw2'][i]['K1.1']['newton']+D['mw2'][i]['K1.1']['extra'][1]:.1f}" for i in ("0","3"))+" (also excluded)")
P("   information, circular speed minus the round relation's [km/s] at 8.1, 12, 16 kpc: "+"; ".join(f"{ROW[i]} "+", ".join(f"{D['mw'][str(i)]['curve'][r]['v'][0]-D['mw'][str(i)]['curve'][r]['round'][0]:+.1f}" for r in ("8.122","12.0","16.0")) for i in range(4)))
P("\nR6. Star clusters (Pal 4, Pal 14, NGC 2419; D10's likelihood, prior P1): least L* [pc] in this law's meaning")
for F in "QA":
    for f in FT:
        o=D["floors"][F][f]; l=g(o["P1"]); P(f"   form {F} {f:9s} {l:5.1f}; other priors {g(o['P2']):.1f}, {g(o['P3']):.1f}; virial {g(o['virial']):.1f}, Wolf {g(o['Wolf']):.1f}, without Pal 14 {g(o['without Pal 14']):.1f} -> WORD R6 {'PASS' if l<=90 else 'FAIL'} (line 90)")
P("\nR7. Dwarfs at that L*, medians [dex] (measured minus forecast)"); OLD=dict(canonical="HHCCHC",alt="HHCCHC")      # SYN17's table at its own least L*
for t in ("Q_new","A_new","Q_L24"):
    for f in FT:
        o=D["dwarfs"][t][f]; w="".join({"FAILS HIGH":"H","CONSISTENT":"C","FAILS LOW":"L"}[lab(o[c])] for c in C); P(f"   form {t[0]} {'L* 24 pc (information)' if '24' in t else 'at its least L*'} {f:9s} "+" | ".join(f"{c} {o[c]['median']:+.3f} {lab(o[c])}" for c in C)+("" if "24" in t else f" -> WORD R7 {'PASS' if all(x==y or y=='H' for x,y in zip(w,OLD[f])) else 'FAIL'}"))
P("\nWORD frozen, both footings: NO ACTION (R2 misses its own line, 7.2 per cent at ten body sizes against 1)")
P("WORD after the fact (R2b and R9 in place of R2), both footings: ACTION FOUND (AT REST), FAILS A ROW: R5, the vertical pull [R4 FRAGILE: passes within 10 per cent of its line]")
P("ALL PASS" if not BAD else f"{BAD} FAIL")
