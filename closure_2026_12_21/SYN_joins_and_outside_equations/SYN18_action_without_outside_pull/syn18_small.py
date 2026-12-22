"""SYN18 R6, R7, R8: star clusters, dwarfs and the planets with the size cut at L* (sizes below L* carry no law).
python3 -B syn18_small.py clusters <Q|A> | dwarfs <Q|A> <tag> <L canonical> <L alt> | show    ($SYN18_SCRATCH holds the parts)
D10's likelihood for Pal 4, Pal 14, NGC 2419 and RB2's classes, both unchanged; only the round isolated solution is replaced. Information only; kappa = 1/2 and L* FITTED; footings never pooled."""
import os,sys,json,math,io,contextlib
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
sys.dont_write_bytecode=True; HERE=os.path.dirname(os.path.abspath(__file__)); REPO=os.path.abspath(os.path.join(HERE,*[".."]*3)); DD=REPO+"/doors_push_2026_10_22/D10_native_Lstar"; RB=REPO+"/closure_2026_11_09/RB2_form_b_hosted_rows"; SC=os.environ["SYN18_SCRATCH"]; arg=sys.argv[1:]; sys.path.insert(0,DD)
import numpy as np
from syn18_round import Round,plummer,plummer_rho
_R=[]
def total(form,y,lcut):
    """r and total pull of a Plummer body, a = 1, a0 = 1"""
    if not _R: _R.append(Round().newton(plummer_rho))
    s=_R[0]; g=plummer(s.r,y); return s.r,g+(s.Q(y,lcut) if form=="Q" else s.A(g,y,lcut=lcut))
def d10():
    src=open(DD+"/d10_native_lstar.py").read(); a,b,c,d=(src.index(s) for s in ("# ------------------------------------------------------------------ K1 sympy","# ------------------------------------------------------------------ production","def prior_of(pk, name):",'if not MUT:\n    P("\\n--- L*_95')); G={"__file__":DD+"/d10_native_lstar.py","__name__":"d10"}; k=sys.argv; sys.argv=["x"]
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:a],"head","exec"),G)
    sys.argv=k; old=json.load(open(DD+"/d10_native_lstar_results.json")); ups=np.geomspace(.1,8.,15); LG=np.geomspace(2.,500.,24); G.update(UPSG=ups,LG=LG,SIGI=np.array(old["sigma_int_grid"]),LIK={(k.split("|")[0],float(k.split("|")[1])):np.array(v) for k,v in old["lik_tables"].items()}); exec(compile(src[c:d],"lik","exec"),G); return G,ups,LG,old
def clusters(form):
    G,ups,LG,old=d10(); S,GC,A0,PC,Ms=(G[k] for k in ("S","GC","A0","PC","Msun"))
    for f,a0 in A0.items():
        for i,g in enumerate(GC):
            r=g["rhl"]*PC; unit=math.sqrt(a0*r)/1e3; tab=np.full((3,15,26),np.nan)
            for iu,u in enumerate(ups):
                y=G["G"]*u*g["LV"]*Ms/(r*r*a0)
                for il,L in enumerate([0.]+list(LG)): rf,gr=total(form,y,L/g["rhl"]); s2,v,w=S.jeans(rf,gr,[g["Rbin"]]); tab[:,iu,il]=[s2[0],v,w]
                rf=_R[0].r; s2,v,w=S.jeans(rf,plummer(rf,y),[g["Rbin"]]); tab[:,iu,25]=[s2[0],v,w]
            np.savez(f"{SC}/clu_{form}_{f}_{i}.npz",sig=np.sqrt(tab)*unit)
    print("clusters",form,"done",flush=True)
def dwarfs(form,tag,Lc,La):
    s=open(RB+"/rb2.py").read(); a='LFLOOR = {"canonical": 21.68, "alt": 22.85}'; m='Lam = LFLOOR[f] / r["rh"]; rs, gs, st = S.iso_1d(y0, Lam)'; c='S.iso_1d(y, LFLOOR[f] * PC_ / a)'; assert s.count(a)==1 and s.count(m)==1 and s.count(c)==1
    s=s.replace(m,m.replace("LFLOOR","LNEW").replace("S.iso_1d","NEWISO")).replace(c,c.replace("LFLOOR","LNEW").replace("S.iso_1d","NEWISO")).replace(a,a+f"; LNEW = {dict(canonical=Lc,alt=La)!r}")
    for e in ("json","out"): o=f'open(os.path.join(HERE, TAG + ".{e}"), "w")'; assert s.count(o)==1; s=s.replace(o,f'open({f"{SC}/rb2_{form}_{tag}.{e}"!r}, "w")')
    sys.path.insert(0,RB); sys.argv=["rb2.py"]; exec(compile(s,RB+"/rb2.py","exec"),{"__file__":RB+"/rb2.py","__name__":"__main__","NEWISO":lambda y,L:(*total(form,y,L),0)})
def floors(form):
    G,ups,LG,old=d10(); N=[g["name"] for g in G["GC"]]; out={}
    G["SIGT"]={(f,ek,N[i]):np.load(f"{SC}/clu_{form}_{f}_{i}.npz")["sig"] for f in G["A0"] for i in range(4) for ek in ("E_lo","E_mid","E_hi")}
    for f in G["A0"]:
        o={}
        for pk in ("P1","P2","P3"): l,dd=G["L95"](G["chi2_curve"](f,"E_mid",pk,.3,0,G["PRIMARY"])); o[pk]=(float(l),float(dd[0]),float(dd[-1]))
        for i,e in enumerate(("profile","virial","Wolf")): o[e]=(float(G["L95"](G["chi2_curve"](f,"E_mid","P1",.3,i,G["PRIMARY"]))[0]),)
        o["without Pal 14"]=(float(G["L95"](G["chi2_curve"](f,"E_mid","P1",.3,0,["Pal 4","NGC 2419"]))[0]),); o["speeds"]={n:[float(np.interp(math.log(x),np.log(LG),G["SIGT"][f,"E_mid",n][0,9,1:-1])) if x else float(G["SIGT"][f,"E_mid",n][0,9,0 if x==0 else 25]) for x in (0,24,30,90,None)] for n in N}; out[f]=o
    return out,{g["name"]:g["so"] for g in G["GC"]}
if __name__=="__main__":
    if arg[0]=="clusters": clusters(arg[1])
    elif arg[0]=="floors": print(json.dumps(floors(arg[1])[0]))
    elif arg[0]=="dwarfs": dwarfs(arg[1],arg[2],float(arg[3]),float(arg[4]))
