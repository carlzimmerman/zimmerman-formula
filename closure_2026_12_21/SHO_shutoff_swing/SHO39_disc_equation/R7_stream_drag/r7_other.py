"""R7 step 7: the tipped cloud against two flattening tests on disk that are not rotation curves: DiskMass (vertical speed of the stars, 30 galaxies) and the thickness of the gas in five edge-on galaxies.
Same code paths as R4_milky_way_gates/r4_other.py; the constant 0.02 frozen; nothing fitted beyond each lane's own nuisance. Not blind.   r7_other.py dms | flare"""
import os,sys,json,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(H); sys.dont_write_bytecode=True; sys.path[:0]=[os.path.join(L,"R4_milky_way_gates"),H]
import r4_other as O4, r7_kern as KN; ROOT,FT,nu,imp=O4.ROOT,O4.FT,O4.nu,O4.imp; LOG=[]
def P(*a): s=" ".join(str(x) for x in a); print(s,flush=True); LOG.append(s)
CASE={"tipped .02 sq":dict(x0=.02,form="sq"),"tipped .02 rate":dict(x0=.02,form="rate"),"round cloud":dict(rounded=True)}
def dms():
    f0=os.path.join(ROOT,"campaign_fresh_gravity/CFG577_diskmass_grid/cfg577_diskmass_grid.py"); src=open(f0).read().split('T0 = time.time()')[0]; ns={"__file__":f0,"__name__":"h"}; exec(compile(src,"h577","exec"),ns); n5=ns["n516"]; FM,Base,PD,RS,GR,G=ns["FieldModel"],ns["Base"],ns["build_PD"],ns["RS"],ns["GR"],ns["G"]
    n5["nu_mono"]=nu; n5["ns"]["nu_mono"]=nu; P("DiskMass, 30 galaxies: predicted / measured vertical speed of the stars. Median [68 %]; mass-to-light fitted to each law's own in-plane speed")
    class Tip:
        def __init__(s,b,a0,case,hR): s.b=b; s.k=KN.cloud(lambda r:n5["Mtab"](b.Menc,r),a0,G,.01*hR,300*hR,**CASE[case])
        def gRz(s,R,z): R=np.asarray(R,float); z=np.asarray(z,float); N=s.b.m.gRz(R,z); c=s.k(np.maximum(R,1e-6),z); return N[0]+c[0],N[1]+c[1]
        def vc(s,R): R=np.asarray(R,float); return np.sqrt(np.maximum(R*s.gRz(R,np.full_like(R,GR.zc[0]))[0],0))
        def Kz(s,R,z): return s.gRz(R,z)[1]
    def models(t,Y,foot,which,a0mult_rm=1.): b=Base("gal",ns["rho_fun"](t,Y)); return {which[0]:PD(b,1.,foot)[0] if which[0]=="action" else Tip(b,n5["A0"][foot],which[0],t["hR"])}
    ns["models"]=models; out={}
    for f in FT:
        for rad in (1.5,2.2):
            o=[]
            for x in ["action"]+list(CASE):
                a=[ns["fit_and_predict"](g,rad,f,x) for g in ns["gal"].values()]; r=ns["median_ci"]([y["r"] if y else None for y in a]); o.append(f"{x} {r[0]:.3f} [{r[1]:.3f}, {r[2]:.3f}] n {r[3]} M/L {np.median([y['Y'] for y in a if y]):.2f}"); out[f"{f} {rad} {x}"]=[y["r"] if y else None for y in a]
            P(f"  {f:9s} {rad} disc lengths: "+"; ".join(o))
    json.dump(out,open(os.path.join(H,"r7_dms.json"),"w"))
def flare():
    K=imp("closure_2026_12_07/VKZ2_public_hi_cubes_flaring","vkz2s2_kz"); S=json.load(open(os.path.join(ROOT,"closure_2026_12_07/VKZ2_public_hi_cubes_flaring/vkz2s3_grade.json")))["galaxies"]; G=K.G; tot={}; NR=0
    P("Gas thickness, five edge-on galaxies (VKZ2 stage 3 rings and errors); three readings of the line width as in r4_flare.out. chi2 and median log10(predicted/observed)")
    for n,v in S.items():
        q=K.galaxy(n); Rk=np.array(v["R"]); ok=np.array(v["resolved"]); h=np.array(v["h_obs"]); s=np.array(v["sigma_fit"]); eh,es=np.array(v["e_h"]),np.array(v["e_s"]); hh=lambda R:np.interp(R,Rk,np.maximum(h,.02),left=max(h[0],.02),right=max(h[-1],.02)); F=K.fields(q,hh,foots=FT); NR+=ok.sum()
        g=K.make_grid(q); comp=K.components(q,g,K.Q8.Dep(g),hh); cum=np.concatenate([[0],2*comp["M"].sum(1).cumsum()]); Mb=lambda r:np.interp(r,g.rf,cum)
        for f in FT:
            a=K.A.a0_kpc(K.FOOT[f]); M=dict(action=F[f])
            for c,kw in CASE.items(): k=KN.cloud(Mb,a,G,.01*Rk[0]+1e-3,100*Rk[-1],**kw); M[c]=lambda R,z,k=k:F["newton"](R,z)+np.where(np.asarray(z)<0,-1,1)*k(R,z)[1]
            line=f" {n} {f:9s}"
            for rd,su in (("S0",s),("S_int",np.minimum(s,v["s_low"])),("S_ext",np.minimum(s,8.))):
                o=[]
                for x,k in M.items(): c,hp=K.chi2_model(k,Rk[ok],h[ok],su[ok],eh[ok],es[ok],0.); tot[f,rd,x]=tot.get((f,rd,x),0)+c; o.append(f"{x} {c:.1f} ({np.median(np.log10(hp/h[ok])):+.2f})")
                line+=f" | {rd}: "+", ".join(o)
            P(line)
    P(f"sum over {NR} rings (r4_flare.out: action 42/46/56 can, 41/49/63 alt; settling rule 67/44/33, 59/42/36; best halo 63/44/28):")
    for f in FT:
        for rd in ("S0","S_int","S_ext"): P(f"  {f:9s} {rd:5s} "+", ".join(f"{x} {tot[f,rd,x]:.1f}" for x in ["action"]+list(CASE)))
if __name__=="__main__": k=sys.argv[1]; dict(dms=dms,flare=flare)[k](); open(os.path.join(H,f"r7_{k}.out"),"w").write("\n".join(LOG)+"\n")
