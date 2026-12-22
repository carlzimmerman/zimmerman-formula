"""R4 part 2: other flattening tests on disk, frozen rule (0.02), nothing fitted beyond each lane's own nuisance. Not blind; moves no gate word.
python3 -B r4_other.py g10 | flare | dms | hud"""
import os,sys,json,math
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
sys.dont_write_bytecode=True
import numpy as np
H=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.abspath(os.path.join(H,"../../../..")); H0=67.4e-3; TAU=.02; LOG=[]; FT=("canonical","alt")
def P(*a): s=" ".join(str(x) for x in a); print(s,flush=True); LOG.append(s)
nu=lambda y:.5+np.sqrt(.25+1/np.maximum(y,1e-300))
share=lambda R,v:1/(1+(2*np.pi*R/np.maximum(v,1e-6)*H0/TAU)**2)
def imp(d,n): sys.path.insert(0,os.path.join(ROOT,d)); return __import__(n)
# ---------------------------------------------------------------- G10a, G10b: QX8's exact field (stored), SPD1's grader
def _mass(i):
    import qx8 as Q8
    q=Q8.load_sparc()[i]; g=Q8.grid_for(q,Q8.GRID); c=Q8.components(q,g,Q8.Dep(g)); cum=lambda M:np.interp(q["R"],g.rf,np.concatenate([[0],2*M.sum(1).cumsum()])); return i,[cum(c[k]) for k in ("Mg","Md","Mb")],[c["v2"][k] for k in ("gas","disk","bul")]
def g10():
    from multiprocessing import get_context
    Q8=imp("closure_2026_11_06/QX8_sparc_exact_field","qx8"); SP=imp("closure_2026_12_07/SPD1_sparc_primary_distances","spd1"); GAL=Q8.load_sparc(); n=len(GAL); G=Q8.A.G; cf=os.path.join(H,"g10_mass.npz")
    if os.path.exists(cf): z=np.load(cf,allow_pickle=True); D=dict(enumerate(z["D"]))
    else:
        with get_context("fork").Pool(3) as p: D={i:(m,v) for i,m,v in p.imap_unordered(_mass,range(n),chunksize=2)}
        o=np.empty(n,object); o[:]=[D[i] for i in range(n)]; np.savez(cf,D=o)
    P("G10a (scatter line 0.0660, M/L 0.50-0.80) and G10b (tilt line 0.15) with SPD1's grader, 175 galaxies, a0 at each footing; description of the frozen rule, only the grader's own M/L per galaxy is free")
    for f in FT:
        a0=Q8.FOOT[f]; a=Q8.A.a0_kpc(a0); TA=[np.load(os.path.join(Q8.PARTS,f,f"{i:03d}.npz"))["T"] for i in range(n)]; T=dict(action=TA,rule=[],cloud=[]); W=[]
        for i,q in enumerate(GAL):
            m,v2=D[i]; R=q["R"]; r=[]; c=[]
            for j,U in enumerate(Q8.NODES):
                gN=(v2[0]+U*v2[1]+1.4*U*v2[2])/R; gs=G*(m[0]+U*m[1]+1.4*U*m[2])/R**2; ok=gN>0; gn=np.where(ok,gN,1.); law=nu(gn/a)*gn; act=law*10**TA[i][j]; cl=gn+(nu(gs/a)-1)*gs; w=share(R,np.sqrt(R*law)); ru=w*act+(1-w)*cl
                r.append(np.where(ok,np.log10(ru/law),0)); c.append(np.where(ok,np.log10(cl/law),0))
                if U==.6: W.append(np.median(w))
            T["rule"].append(np.array(r)); T["cloud"].append(np.array(c))
        for x in ("action","rule","cloud"): P(f+" "+SP.fmt(x,SP.grade_set(GAL,T[x],a0,range(n),False,np.random.default_rng(SP.SEED))))
        V=np.array([q["meta"]["Vflat"] for q in GAL]); W=np.array(W); P(f"   median share settled per galaxy: slow (0<V<100) {np.median(W[(V>0)&(V<100)]):.2f}, fast (>150) {np.median(W[V>150]):.2f}")
# ---------------------------------------------------------------- flaring: VKZ2 stage 3's stored rings and errors
def flare():
    K=imp("closure_2026_12_07/VKZ2_public_hi_cubes_flaring","vkz2s2_kz"); S=json.load(open(os.path.join(ROOT,"closure_2026_12_07/VKZ2_public_hi_cubes_flaring/vkz2s3_grade.json")))["galaxies"]; G=K.G; th=(np.arange(200)+.5)/200; tot={}; NR=0
    P("gas thickness of VKZ2's five edge-on galaxies, stage-3 errors; three readings of the line width: S0 as fitted, S_int cap at the galaxy's 25th percentile, S_ext cap 8 km/s. chi2 (resolved rings), and median log10(predicted/observed)")
    for n,v in S.items():
        q=K.galaxy(n); Rk=np.array(v["R"]); ok=np.array(v["resolved"]); h=np.array(v["h_obs"]); s=np.array(v["sigma_fit"]); eh,es=np.array(v["e_h"]),np.array(v["e_s"]); F=K.fields(q,lambda R:np.interp(R,Rk,np.maximum(h,.02),left=max(h[0],.02),right=max(h[-1],.02)),foots=FT); NR+=ok.sum()
        kz,_=K.model_kzs(q,F,FT); rs=np.geomspace(.05*Rk[0],3*Rk[-1]+20,200)
        # Newton's flux mass and plane pull from the catalogue curve of the same baryons; enclosed mass from a grid integral
        g=K.make_grid(q); comp=K.components(q,g,K.Q8.Dep(g),lambda R:np.interp(R,Rk,np.maximum(h,.02),left=max(h[0],.02),right=max(h[-1],.02))); Mb=np.interp(rs,g.rf,np.concatenate([[0],2*comp["M"].sum(1).cumsum()])); gp=np.interp(rs,q["R"],np.maximum(F["vb2"],1e-6)/q["R"]); far=rs>q["R"][-1]; gp[far]=np.maximum(F["vb2"][-1],1e-6)/q["R"][-1]*(q["R"][-1]/rs[far])**2; near=rs<q["R"][0]; gp[near]*=1
        for f in FT:
            a=K.A.a0_kpc(K.FOOT[f]); vr=np.sqrt(rs*nu(gp/a)*gp); clr=lambda r:(lambda y:(nu(y/a)-1)*y)(G*np.interp(r,rs,Mb)/r**2); rvr=lambda r:np.interp(r,rs,vr)**2/r-G*np.interp(r,rs,Mb)/r**2
            sp=lambda c:(lambda R,z:F["newton"](R,z)+c(np.hypot(R,z))*np.asarray(z)/np.hypot(R,z))
            def ru(R,z,f=f,clr=clr,vr=vr): w=share(np.asarray(R,float),np.interp(R,rs,vr)); N=F["newton"](R,z); return N+w*(F[f](R,z)-N)+(1-w)*clr(np.hypot(R,z))*np.asarray(z)/np.hypot(R,z)
            M=dict(action=F[f],rule=ru,cloud=sp(clr),round=sp(rvr)); sl=v["s_low"]; line=f" {n} {f:9s} w {share(Rk,np.interp(Rk,rs,vr))[ok].min():.2f}-{share(Rk,np.interp(Rk,rs,vr))[ok].max():.2f}"
            for rd,su in (("S0",s),("S_int",np.minimum(s,sl)),("S_ext",np.minimum(s,8.))):
                o=[]
                for x,k in M.items(): c,hp=K.chi2_model(k,Rk[ok],h[ok],su[ok],eh[ok],es[ok],0.); tot[f,rd,x]=tot.get((f,rd,x),0)+c; o.append(f"{x} {c:.1f} ({np.median(np.log10(hp/h[ok])):+.2f})")
                b=min((K.chi2_model(kz[x],Rk[ok],h[ok],su[ok],eh[ok],es[ok],0.)[0],x) for x in kz if x not in FT); tot[f,rd,"best halo"]=tot.get((f,rd,"best halo"),0)+b[0]; line+=f" | {rd}: "+", ".join(o)+f", halo {b[0]:.1f}"
                if rd=="S0" and f=="canonical": P(f"   check: action chi2 {float(o[0].split()[1]):.1f}, record {v['S0'][f]['chi2N_aqual']*ok.sum():.1f}")
            P(line)
    P(f"sum over {NR} rings:")
    for f in FT:
        for rd in ("S0","S_int","S_ext"): P(f"  {f:9s} {rd:5s} "+", ".join(f"{x} {tot[f,rd,x]:.1f}" for x in ("action","rule","cloud","round","best halo")))
# ---------------------------------------------------------------- DiskMass: CFG577's solver with the law's own kernel
def dms():
    src=open(os.path.join(ROOT,"campaign_fresh_gravity/CFG577_diskmass_grid/cfg577_diskmass_grid.py")).read().split('T0 = time.time()')[0]; ns={"__file__":os.path.join(ROOT,"campaign_fresh_gravity/CFG577_diskmass_grid/cfg577_diskmass_grid.py"),"__name__":"h"}; exec(compile(src,"h577","exec"),ns); n5=ns["n516"]; FM,Base,PD,RS,GR,G=ns["FieldModel"],ns["Base"],ns["build_PD"],ns["RS"],ns["GR"],ns["G"]
    P("DiskMass, 30 galaxies: predicted / measured vertical speed of the stars, CFG577's solver and data. M/L fitted to each law's own in-plane speed. Median [68 %]")
    a={u:ns["fit_and_predict"](g,1.5,"canonical","PD") for u,g in ns["gal"].items()}; r=ns["median_ci"]([x["r"] for x in a.values() if x]); P(f"  check, unchanged CFG577 PD canonical 1.5: {r[0]:.3f} (record 1.551)")
    n5["nu_mono"]=nu; n5["ns"]["nu_mono"]=nu
    class Mix:
        def __init__(s,b,pd,a0,law): s.b,s.pd,s.a0,s.law=b,pd,a0,law; s.v=np.sqrt(RS*nu(np.abs(b.gNplane)/a0)*np.abs(b.gNplane))
        def gRz(s,R,z):
            R=np.asarray(R,float); z=np.asarray(z,float); N=s.b.m.gRz(R,z); rr=np.hypot(R,z); Mb=n5["Mtab"](s.b.Menc,rr); gs=G*Mb/rr**2; c=(nu(gs/s.a0)-1)*gs if s.law!="round" else np.interp(np.log(rr),np.log(RS),s.v)**2/rr-gs; c=(c*R/rr,c*np.abs(z)/rr)
            if s.law in("cloud","round"): return N[0]+c[0],N[1]+c[1]
            A=s.pd.gRz(R,z); w=share(R,np.interp(np.log(R),np.log(RS),s.v)); s.lw=w; return tuple(x+w*(p-x)+(1-w)*y for x,p,y in zip(N,A,c))
        def vc(s,R): R=np.asarray(R,float); return np.sqrt(np.maximum(R*s.gRz(R,np.full_like(R,GR.zc[0]))[0],0))
        def Kz(s,R,z): return s.gRz(R,z)[1]
    def models(t,Y,foot,which,a0mult_rm=1.):
        b=Base("gal",ns["rho_fun"](t,Y)); x=which[0]; pd=PD(b,1.,foot)[0] if x in("action","rule") else None; return {x:pd if x=="action" else Mix(b,pd,n5["A0"][foot],x)}
    ns["models"]=models
    for f in FT:
        for rad in (1.5,2.2):
            o=[]
            for x in ("action","rule","cloud","round"):
                a=[ns["fit_and_predict"](g,rad,f,x) for g in ns["gal"].values()]; r=ns["median_ci"]([y["r"] if y else None for y in a]); o.append(f"{x} {r[0]:.3f} [{r[1]:.3f}, {r[2]:.3f}] n {r[3]} M/L {np.median([y['Y'] for y in a if y]):.2f}")
            ww=[]
            for g in ns["gal"].values(): t=ns["galaxy"](g); R=rad*t["hR"]; ww.append(float(share(R,t["vrc"](R))))
            P(f"  {f:9s} {rad} disc lengths, share settled {np.median(ww):.2f} ({min(ww):.2f}-{max(ww):.2f}): "+"; ".join(o))
# ---------------------------------------------------------------- faint gas-rich discs: ideal exponential gas disc
def hud():
    A=imp("closure_2026_11_06/QX4_udg","aqual"); P("ideal thin gas discs (exponential, height 0.1 Rd): log10 of the law's pull changed against the round relation on the disc's own Newton pull, which is what G10c grades (HCR1 disc_g then g_law). Negative = predicts less = nearer the G10c line")
    for f in FT:
        a=A.a0_kpc(dict(canonical=9.3603e-11,alt=1.1312e-10)[f])
        for Mb,Rd in ((1e9,3.),(1.7e9,3.),(1.7e9,5.),(3e9,4.)):
            g=A.Grid(.01*Rd,1000*Rd,160,48); M=g.deposit(lambda R,z:Mb/(2*np.pi*Rd**2)*np.exp(-R/Rd)*np.exp(-np.abs(z)/(.1*Rd))/(.2*Rd)); R=Rd*np.array([1.5,2.,3.,4.,5.]); s=lambda p:A.midplane_vc(g,p,R)**2/R; gN=s(A.solve(g,M,a,mu_one=True)[0]); act=s(A.solve(g,M,a,tol=1e-6)[0]); gs=A.G*np.interp(R,g.rf,np.concatenate([[0],2*M.sum(1).cumsum()]))/R**2; law=nu(gN/a)*gN; cl=gN+(nu(gs/a)-1)*gs; w=share(R,np.sqrt(R*law)); ru=w*act+(1-w)*cl; l=lambda x:" ".join(f"{y:+.3f}" for y in np.log10(x/law))
            P(f" {f:9s} {Mb:.1e} Msun Rd {Rd:g} kpc, V {np.sqrt(R*law)[2]:.0f} km/s, at 1.5 2 3 4 5 Rd: rule {l(ru)} | action {l(act)} | cloud {l(cl)} | w "+" ".join(f"{x:.2f}" for x in w))
if __name__=="__main__":
    k=sys.argv[1]; dict(g10=g10,flare=flare,dms=dms,hud=hud)[k](); open(os.path.join(H,f"r4_{k}.out"),"w").write("\n".join(LOG)+"\n")
