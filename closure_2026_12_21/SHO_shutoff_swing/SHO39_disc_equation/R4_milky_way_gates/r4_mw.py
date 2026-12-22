"""R4 part 1: the settling cloud (frozen 0.02) in the Milky Way, off the plane. Information only; nothing fitted. kappa = 1/2 FITTED; footings never pooled.
total = Newton + w (action's extra) + (1-w) (round cloud's extra), w = 1/(1+(t H0/.02)^2), t = 2 pi R/V, V = round relation on the mass model.
wc: w at the cylindrical radius (main reading). ws: w at the spherical radius (check).   python3 -B r4_mw.py [MUTATE]  (MUTATE: w -> 1-w)"""
import os,sys,json,math,importlib.util
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
sys.dont_write_bytecode=True
import numpy as np
from scipy.interpolate import RegularGridInterpolator as RGI
from scipy.stats import chi2 as CHI
H=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.abspath(os.path.join(H,"../../../..")); MUT="MUTATE" in sys.argv
sys.path[:0]=[os.path.join(ROOT,"closure_2026_12_10/HLZ1_helmholtz_curl_term"),os.path.join(ROOT,"closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations")]
import hlz1_core as C, psr1_field as PF
G=C.G; R0=8.122; H0=67.4e-3; TAU=.02; CONV=1/(2*math.pi*G)/1e6; FT=("canonical","alt"); LOG=[]; BAD=[]; OUT={}
def P(*a): s=" ".join(str(x) for x in a); print(s,flush=True); LOG.append(s)
def check(ok,m): P(("PASS " if ok else "FAIL ")+m); BAD.extend([] if ok else [m])
nu=C.nu
MU=(np.arange(200)+.5)/200; RS=np.geomspace(.3,400,260)
class Mod:
    """all laws for one mass model: fN, fA callables (R,z)->(pull inward, pull down)"""
    def __init__(s,fN,fA,a0,rs=RS):
        s.fN,s.fA,s.a0,s.rs=fN,fA,a0,rs
        s.Mb=np.array([x*x*np.mean((lambda a,b:a*np.sqrt(1-MU**2)+b*MU)(*fN(x*np.sqrt(1-MU**2),x*MU)))/G for x in rs])
        s.gp=np.maximum(fN(rs,0*rs)[0],1e-9); s.v=np.sqrt(rs*nu(s.gp/a0)*s.gp)
    def V(s,R): return np.interp(R,s.rs,s.v)
    def w(s,R):
        u=2*np.pi*R/s.V(R)*H0/TAU; w=1/(1+u*u); return 1-w if MUT else w
    def torb(s,R): return 2*np.pi*R/s.V(R)*977.8
    def sph(s,R,z,pull): r=np.hypot(R,z); p=pull(r); return p*R/r,p*z/r
    def cloud(s,r): g=G*np.interp(r,s.rs,s.Mb)/r**2; return (nu(g/s.a0)-1)*g            # RM-s
    def rmv(s,r): return (np.interp(r,s.rs,s.v)**2/r-G*np.interp(r,s.rs,s.Mb)/r**2)       # round relation made round (RM-v)
    def extra(s,law,R,z):
        R=np.atleast_1d(np.asarray(R,float)); z=np.zeros_like(R)+z
        if law=="round": return s.sph(R,z,s.rmv)
        if law=="cloud": return s.sph(R,z,s.cloud)
        N=s.fN(R,z); A=s.fA(R,z); e=(A[0]-N[0],A[1]-N[1])
        if law=="action": return e
        c=s.sph(R,z,s.cloud); w=float(law[3:]) if law.startswith("mix") else s.w(R if law=="rule" else np.hypot(R,z)); return tuple(w*a+(1-w)*b for a,b in zip(e,c))
    def tot(s,law,R,z): N=s.fN(np.atleast_1d(np.asarray(R,float)),np.zeros_like(np.atleast_1d(np.asarray(R,float)))+z); e=s.extra(law,R,z); return N[0]+e[0],N[1]+e[1]
MIX=("mix.3","mix.5","mix.7","mix.85")   # control: a constant share instead of the orbit-time share
LAWS=("action","rule","rule_sph","cloud","round")
def grid_field(g,ph):
    a,b=g.cell_grad(ph); mid=C.midplane_gR(g,ph,g.Rc); zc=np.concatenate([[0],g.zc]); A=np.column_stack([mid,a]); B=np.column_stack([0*mid,b]); fa,fb=[RGI((g.Rc,zc),x,bounds_error=False,fill_value=None) for x in (A,B)]
    def f(R,z): p=np.column_stack([np.maximum(np.atleast_1d(R),g.Rc[0]),np.zeros_like(np.atleast_1d(R))+z]); return fa(p),fb(p)
    return f
def main():
    g=C.Grid(dR=.1,R_u=20.,dz0=.01,fmax=3000.,growth=1.05,z_u=0.); hf,sel=PF.select_census(); ROWS=[(l if t!="mcm" else "mcm",t) for l,t in sel]; M={}
    P(f"R4 Milky Way {'MUTATE (w and 1-w swapped)' if MUT else ''}; 0.02 frozen, nothing fitted; not blind; moves no gate word")
    for lab,tag in ROWS:
        rho,_=PF.census_density(tag); Mc=g.cell_mass(rho); Mt=2*Mc.sum(); pN,_=C.solve_newton(g,Mc,C.phi_newton_point(Mt)); fN=grid_field(g,pN)
        for f in FT:
            a0=C.A0[f]; p0=C.solve_qumond(g,Mc,C.phi_newton_point(Mt),C.phi_law_point(Mt,a0),a0)[1]; pA,it,ch=C.solve_aqual(g,Mc,C.phi_law_point(Mt,a0),a0,p0,tol=1e-6,region=60); M[f,lab]=Mod(fN,grid_field(g,pA),a0); M[f,lab].Mt=Mt
    HF=[l for l,_ in ROWS if l!="mcm"]
    P("\n== 1. K_z/(2 pi G) at the Sun, 1.1 kpc up (Msun/pc^2), four halo-free baryon rows; w and orbit time in the plane")
    for f in FT:
        for l in HF+["mcm"]:
            m=M[f,l]; k={x:float(m.tot(x,R0,1.1)[1][0]*CONV) for x in LAWS}; OUT[f"K {f} {l}"]=dict(k,w=float(m.w(R0)),t=float(m.torb(R0)),Mb=m.Mt); P(f" {f:9s} {l:8s} Mb {m.Mt/1e10:.2f}e10, V {m.V(R0):.0f}, orbit {m.torb(R0):.0f} Myr, w {m.w(R0):.2f}: "+", ".join(f"{x} {k[x]:.1f}" for x in LAWS))
    ref=dict(low=72.37,middle1=70.84,middle2=84.32,high=84.92); check(all(abs(OUT[f"K canonical {l}"]["action"]/ref[l]-1)<.01 for l in ref),"action's column = HLZ1's four canonical values to 1 per cent")
    rk=dict(low=45.06,middle1=50.80,middle2=62.69,high=67.37); check(all(abs(OUT[f"K canonical {l}"]["round"]/rk[l]-1)<.02 for l in rk),"round relation made round = RKZ2's four values to 2 per cent")
    for nm,v,e in (("66.4 +- 2.2 (Bovy and Rix)",66.4,2.2),("66.0 +- 4.5 (DR4, Khoperskov, a surface density used as a pull)",66.,4.5)):
        for f in FT: P(f" {f:9s} against {nm}: "+"; ".join(f"{x} "+" ".join(f"{(OUT[f'K {f} {l}'][x]-v)/e:+.1f}" for l in HF) for x in LAWS)+"   (errors, rows low to high)")
    P("\n== 1b. extra density in the plane layer: extra column inside 1.1 kpc over 2.2 kpc, Msun/pc^3 (published 0.0117 +- 0.0008, DR4)")
    zz=np.linspace(0,1.1,45)
    for f in FT:
        o={}
        for x in ("action","rule","cloud","round"):
            q=[]
            for l in HF:
                m=M[f,l]; h=.6; eR=lambda r:m.extra(x,np.full_like(zz,r),zz)[0]; d=((R0+h)*eR(R0+h)-(R0-h)*eR(R0-h))/(2*h*R0); q.append((m.extra(x,R0,1.1)[1][0]+np.trapezoid(d,zz) if hasattr(np,"trapezoid") else m.extra(x,R0,1.1)[1][0]+np.trapz(d,zz))/(4*np.pi*G)/1.1/1e9)
            o[x]=q; P(f" {f:9s} {x:7s} "+" ".join(f"{v:.4f}" for v in q)+"  errors "+" ".join(f"{(v-.0117)/.0008:+.1f}" for v in q))
        OUT[f"rho {f}"]=o
    P("\n== 2. speed in the plane: rule minus round relation, and action minus round relation, km/s")
    RR=np.array([5,6,7,8.122,10,11.5,12.5,13.5,14.5,15.6,17,20,25.])
    P("   R          "+" ".join(f"{r:6.1f}" for r in RR))
    for f in FT:
        for l in HF+["mcm"]:
            m=M[f,l]; vr=np.sqrt(RR*m.tot("round",RR,0)[0]); vv={x:np.sqrt(RR*m.tot(x,RR,0)[0])-vr for x in ("rule","action","cloud")}; OUT[f"V {f} {l}"]=dict(R=RR.tolist(),round=vr.tolist(),w=m.w(RR).tolist(),**{k:v.tolist() for k,v in vv.items()})
            P(f" {f:9s} {l:8s} rule "+" ".join(f"{x:+6.1f}" for x in vv["rule"])+"\n"+" "*20+"action"+" ".join(f"{x:+6.1f}" for x in vv["action"])+"\n"+" "*20+"cloud "+" ".join(f"{x:+6.1f}" for x in vv["cloud"])+"\n"+" "*20+"w     "+" ".join(f"{x:6.2f}" for x in m.w(RR)))
    ce=json.load(open(os.path.join(ROOT,"closure_2026_12_21/CEH1_high_outer_cepheids/ceh1.json")))["base"]; Rc=np.array([x["R"] for x in ce]); E={"canonical":15.356,"alt":8.790}
    P(" Cepheid excess over form B's sealed curve at 12-18 kpc (CEH1, s = 1) and what the rule leaves of it (shift from the same row, mean of the five outer bins; inner = three bins 8-11):")
    for f in FT:
        for l in HF+["mcm"]:
            m=M[f,l]; d=lambda x:np.sqrt(Rc*m.tot(x,Rc,0)[0])-np.sqrt(Rc*m.tot("round",Rc,0)[0]); a={x:d(x) for x in ("rule","action","cloud")}; OUT[f"cep {f} {l}"]={x:(float(v[4:].mean()),float(v[:3].mean())) for x,v in a.items()}
            P(f" {f:9s} {l:8s} "+"; ".join(f"{x}: shift outer {v[4:].mean():+.1f}, inner {v[:3].mean():+.1f}, excess left {E[f]-v[4:].mean():+.1f}" for x,v in a.items()))
    # G12: LFL1 with the frozen DR4 curve
    try:
        s=importlib.util.spec_from_file_location("lfl1",os.path.join(ROOT,"closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py")); L=importlib.util.module_from_spec(s); s.loader.exec_module(L); S=L.MW.Sealed(L.MW.load_sealed()); Ha=L.Halo(S)
        A=json.load(open(os.path.join(ROOT,"dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json"))); A=A[0] if isinstance(A,list) else A; old=S.curve; P("\n== 2b. gate G12: LFL1's own scorer on the frozen DR4 curve, form B's sealed curve moved by the shift")
        for f in FT:
            r=L.one(S,Ha,A,f,float(A["R0_kpc"]),lite=True); b=r["chi2_F"]; check(abs(b-dict(canonical=7.72,alt=7.01)[f])<.02,f"{f} unshifted chi2 {b:.2f} = record"); o={}
            for x in ("rule","action","cloud"):
                for l in HF+["mcm"]:
                    m=M[f,l]
                    S.curve=lambda model,foot,R,m=m,x=x:old(model,foot,R)+((np.sqrt(R*m.tot(x,R,0)[0])-np.sqrt(R*m.tot("round",R,0)[0]))[None,:] if model=="RMv" else 0)
                    q=L.one(S,Ha,A,f,float(A["R0_kpc"]),lite=True); o[x,l]=(q["chi2_F"],q["delta"],q["label"]); S.curve=old
            OUT[f"G12 {f}"]={f"{x} {l}":v for (x,l),v in o.items()}
            for x in ("rule","action","cloud"): P(f" {f:9s} form B {b:.2f}, halo {r['chi2_L_best']:.2f}; {x}: chi2 "+", ".join(f"{l} {o[x,l][0]:.2f}" for l in HF+["mcm"])+f"; words {sorted(set(o[x,l][2] for l in HF+['mcm']))}")
    except Exception as e: P("G12 rescoring failed:",repr(e)); BAD.append("G12")
    P("\n== 4. shape ratio s = (extra down / extra in) / (z/R) at 1.1 kpc: 1 = round. Range over the four rows")
    RQ=np.array([4,6,8.122,10,12,14,16,20,25.])
    P("   R                 "+" ".join(f"{r:11.1f}" for r in RQ))
    for f in FT:
        for x in ("action","rule","rule_sph"):
            q=np.array([(lambda e:e[1]/e[0]/(1.1/RQ))(M[f,l].extra(x,RQ,1.1)) for l in HF]); OUT[f"s {f} {x}"]=q.tolist(); P(f" {f:9s} {x:9s} "+" ".join(f"{a:5.2f}-{b:5.2f}" for a,b in zip(q.min(0),q.max(0))))
        q=np.array([M[f,l].w(RQ) for l in HF]); P(f" {f:9s} w         "+" ".join(f"{a:5.2f}-{b:5.2f}" for a,b in zip(q.min(0),q.max(0))))
    P(" pull K_z/(2 pi G) at 1.1 kpc, and the 3-error measurement needed: gap to the nearer rival / 3")
    for f in FT:
        for x in ("action","rule","cloud","round"):
            q=np.array([M[f,l].tot(x,RQ,1.1)[1]*CONV for l in HF]); OUT[f"Kz {f} {x}"]=q.tolist(); P(f" {f:9s} {x:7s} "+" ".join(f"{a:5.1f}-{b:5.1f}" for a,b in zip(q.min(0),q.max(0))))
        for l in HF:
            k={x:M[f,l].tot(x,RQ,1.1)[1]*CONV for x in ("action","rule","cloud","round")}; P(f"   {f:9s} {l:8s} action-rule "+" ".join(f"{v:5.1f}" for v in k["action"]-k["rule"])+" | rule-cloud "+" ".join(f"{v:5.1f}" for v in k["rule"]-k["cloud"])+" | rule-round "+" ".join(f"{v:5.1f}" for v in k["rule"]-k["round"]))
    P(" baryon-light statistic: D(R) = ln[K(1.1)]' : ratio K(8.1)/K(16) for each law")
    for f in FT: P(f" {f:9s} "+"; ".join(f"{x} "+" ".join(f"{(lambda k:k[0]/k[1])(M[f,l].tot(x,np.array([R0,16.]),1.1)[1]):.2f}" for l in HF) for x in ("action","rule","cloud","round")))
    P("\n== 5. is the rule a force field? work per unit mass round the loop R 6 to 12, z 0 to 2 kpc, over V^2 at the Sun; and the smallest extra density")
    for f in FT:
        for l in ("low","high"):
            m=M[f,l]; r=np.linspace(6,12,601); z=np.linspace(0,2,401); T=np.trapz; o={}
            for x in LAWS: o[x]=(T(m.tot(x,r,0)[0],r)+T(m.tot(x,np.full_like(z,12.),z)[1],z)-T(m.tot(x,r,2.)[0],r)-T(m.tot(x,np.full_like(z,6.),z)[1],z))/m.V(R0)**2
            OUT[f"loop {f} {l}"]=o; r=np.arange(3,30,.5); mn={}
            for zq in (.3,1.1,2.,4.):
                h=.1; e=lambda R,Z:m.extra("rule",R,Z); d=(((r+h)*e(r+h,zq)[0]-(r-h)*e(r-h,zq)[0])/(2*h*r)+(e(r,zq+h)[1]-e(r,zq-h)[1])/(2*h))/(4*np.pi*G)/1e9; mn[zq]=(float(d.min()),float(r[d.argmin()]))
            P(f" {f:9s} {l:5s} loop work/V^2: "+", ".join(f"{x} {v:+.4f}" for x,v in o.items())+" | smallest extra density (Msun/pc^3 at kpc) "+", ".join(f"z {k:g}: {v[0]:+.5f} at {v[1]:g}" for k,v in mn.items()))
    check(all(abs(OUT[f"loop {f} {l}"][x])<2e-3 for f in FT for l in ("low","high") for x in ("action","cloud","round")),"static laws do no net work round the loop (< 0.002 V^2)")
    P("\n== 6. far out: extra mass of the rule over the round relation's at 30 to 1000 kpc (lensing), and w")
    for f in FT:
        m=M[f,"high"]; r=np.array([30,50,80,100,200,300.]); P(f" {f:9s} "+", ".join(f"{a:g} kpc {b:.4f} (w {c:.3f})" for a,b,c in zip(r,m.tot("rule",r,0)[0]/m.tot("round",r,0)[0],m.w(r))))
    # 3. RKZ4's 43 rows with the settled census (RKZ3 tables)
    P("\n== 3. RKZ4: 43 rows of Bovy and Rix, nine baryon variants (H1 L shape + Lian bulge, H2 L + Valenti, H3 E + Valenti; local column -, 0, +)")
    av=sys.argv; sys.argv=["rkz4",ROOT,"stage1"]; s=importlib.util.spec_from_file_location("rkz4",os.path.join(ROOT,"closure_2026_12_08/RKZ4_vertical_force_radial_profile/rkz4.py")); K4=importlib.util.module_from_spec(s); s.loader.exec_module(K4); sys.argv=av
    d,K,e=K4.load(); R=R0-d; T={}
    def tf(name):
        t=K4.r3.tab(name); return lambda R,z:(lambda p:(-t["iR"](p)/C.ACC,-t["iz"](p)/C.ACC))(np.column_stack([np.clip(np.atleast_1d(R),t["R"][0],t["R"][-1]),np.clip(np.zeros_like(np.atleast_1d(R))+z,t["z"][0],t["z"][-1])]))
    rs=np.linspace(1,17,161)
    for f in FT:
        for v in K4.VARIANTS: m=Mod(tf("N__"+v),tf(f"L_{f}__{v}"),C.A0[f],rs); T[f,v]={x:m.tot(x,R,1.1)[1]*CONV for x in LAWS+MIX}; T[f,v]["w"]=m.w(R)
        q=max(np.abs(T[f,v]["action"]/K4.KR("EF",v,f,R)-1).max() for v in K4.VARIANTS); q2=max(np.abs(T[f,v]["round"]/K4.KR("RMv",v,f,R)-1).max() for v in K4.VARIANTS); check(q<1e-3 and q2<.01,f"{f}: action and round rows = RKZ4's own to {q:.1e}, {q2:.1e}")
    for lab,sg in K4.errsets(K,e).items():
        P(f" errors {lab}; excluded above {CHI.isf(.0027,len(K)):.1f} (43 rows, nothing fitted)")
        for f in FT:
            for x in LAWS+MIX:
                c={v:float((((T[f,v][x]-K)/sg)**2).sum()) for v in K4.VARIANTS}; b=min(c,key=c.get); A={v:float((T[f,v][x]*K/sg**2).sum()/(T[f,v][x]**2/sg**2).sum()) for v in ("H1_s0","H2_s0","H3_s0")}; h={v:K4.expfit(d,np.log(T[f,v][x]),(K/sg)**2)[2] for v in ("H1_s0","H2_s0","H3_s0")}; OUT[f"RKZ4 {lab} {f} {x}"]=dict(chi2=c,best=b,A=A,h=h)
                P(f"  {f:9s} {x:9s} best {c[b]:6.1f} at {b} | "+" ".join(f"{c[v]:.0f}" for v in K4.VARIANTS)+" | factor asked "+" ".join(f"{a:.2f}" for a in A.values())+" | scale length "+" ".join(f"{a:.2f}" for a in h.values()))
    P("  w at the rows: "+", ".join(f"{f} {T[f,'H3_s0']['w'].min():.2f}-{T[f,'H3_s0']['w'].max():.2f}" for f in FT))
    for f in FT: P(f"  {f} at the Sun, nine variants: "+"; ".join(f"{x} "+" ".join(f"{(lambda m:m.tot(x,R0,1.1)[1][0]*CONV)(Mod(tf('N__'+v),tf(f'L_{f}__{v}'),C.A0[f],rs)):.1f}" for v in ("H1_s0","H2_s0","H3_s0")) for x in LAWS))
    P(f"\n{'ALL PASS' if not BAD else 'FAILED: '+str(BAD)}"); t="_MUTATE" if MUT else ""; open(os.path.join(H,f"r4_mw{t}.out"),"w").write("\n".join(LOG)+"\n"); json.dump(OUT,open(os.path.join(H,f"r4_mw{t}.json"),"w"),indent=0,default=float); sys.exit(bool(BAD))
if __name__=="__main__": main()
