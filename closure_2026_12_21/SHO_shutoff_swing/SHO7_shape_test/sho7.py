"""SHO7 final numbers: T and sigma_T per footing, families, independent checks, shape-free bound.
Reads fit_raw.json and bootstrap_draws.npz (from sho7_fit.py). Usage: sho7.py [--mutate]"""
import sys, json, warnings
warnings.filterwarnings("ignore",message=".*encountered in matmul")  # known spurious flags of this BLAS; results are checked finite
from sho7_core import *
from scipy.optimize import least_squares
from multiprocessing import Pool
MUT="--mutate" in sys.argv; PEXP=0.5 if MUT else 1.5
R=json.load(open(os.path.join(HERE,"fit_raw.json"))); B=np.load(os.path.join(HERE,"bootstrap_draws.npz")); FT=("canonical","alt")
fails=0; out={}
def chk(n,ok):
    global fails; fails+=not ok; print("PASS" if ok else "FAIL",n)
hw=lambda x:0.5*(np.percentile(x,84.135)-np.percentile(x,15.865))
_kt={}
def lk(fam,p):
    """log10 kappa predicted by the offset reading, sqrt(8 pi/Delta)"""
    p=np.atleast_1d(p).astype(float)
    if fam=="F1": return 0.5*np.log10(30/np.pi**3)+PEXP*np.log10(p)
    if fam not in _kt:
        g=dict(F2=np.geomspace(.3,4,160),F3=np.geomspace(2.0005,6,160),F4=np.geomspace(1,300,160))[fam]
        _kt[fam]=(np.log(g),np.array([0.5*np.log10(8*np.pi/Delta(fam,q)) for q in g]))
    g,k=_kt[fam]; v=np.interp(np.log(p),g,k)
    return np.where(p<=2,-np.inf,v) if fam=="F3" else v
def Tof(fam,p,la0,foot): return np.asarray(la0)-np.log10(UNIT[foot])-lk(fam,p)
def word(T,s,sys_):
    w="R1-FAILS" if abs(T)>=3*s else ("R1-HOLDS" if abs(T)<2*s and s<=0.05 else "R1-UNDECIDED")
    return w,("R1-UNDECIDED" if sys_>0.05 else w)
def chk_mock(seed):
    """binned route on mocks made at the main fit"""
    gal,_=load(); P=Pack(gal); rng=np.random.default_rng([5,seed]); x=R["base"]["best"]; o=[]
    err=np.array(BINERR)
    for _ in range(25): o.append(binned(make_mock(P,x[0],10**x[1],x[2],rng,0.7),w0=err)[0])
    return np.array(o)

if __name__=="__main__":
    gal,info=load(); P=Pack(gal); out["data"]=info; print("data",info)
    print("kappa=1/2 gives a0 =",{k:float(f"{v/2:.4g}") for k,v in UNIT.items()})
    chk("footing densities",abs(UNIT["canonical"]/2-9.36e-11)<3e-14 and abs(UNIT["alt"]/2-1.131e-10)<3e-14)
    e=max(abs(0.5*np.log10(8*np.pi/Delta("F1",a))-lk("F1",a)[0]) for a in (0.3,0.637,1,1.5,2)); chk(f"R1 right side equals sqrt(8 pi/Delta) by integration (worst {e:.1e} dex)",e<1e-6)
    b=R["base"]; bb=B["base"]; d=R["base"]["direct_optimiser"]
    print(f"\nPRIMARY (mass-to-light 0.5, fitted floor f={b['best'][2]:.3f}): a = {b['best'][0]:.3f} +- {b['boot_sd'][0]:.3f} (stat), log a0 = {b['best'][1]:.4f} +- {b['boot_sd'][1]:.4f}, a0 = {10**b['best'][1]:.3e}; corr {b['corr']:+.2f}; edge {b['edge_frac']}")
    print(f"  naive curvature errors (points taken as independent): a {b['curvature_sd'][0]:.3f}, log a0 {b['curvature_sd'][1]:.4f}")
    chk("direct optimiser agrees with the grid",abs(d[0]-b["best"][0])<0.02 and abs(d[1]-b["best"][1])<0.003)
    for k in ("ml06","abs5","none","profile","flow","rin"): print(f"  {k:8s} a {R[k]['best'][0]:.3f} log a0 {R[k]['best'][1]:.4f}  -2lnL {R[k]['m2lnL']:.1f}")
    fam_out={}
    for fam,keys in dict(F1=("base","ml06","abs5","none"),F2=("F2","F2_ml06","F2_abs5","F2_none"),F3=("F3","F3_ml06","F3_abs5","F3_none"),F4=("F4","F4_ml06","F4_abs5","F4_none")).items():
        X=[R[k]["best"] for k in keys]; bo=B[keys[0]]; fo={}
        ps=[x[0] for x in X]; sp=[abs(ps[1]-ps[0]),max(abs(ps[2]-ps[0]),abs(ps[3]-ps[0]))]; sl=[abs(X[1][1]-X[0][1]),max(abs(X[2][1]-X[0][1]),abs(X[3][1]-X[0][1]))]
        fo.update(shape=ps[0],shape_stat=hw(bo[:,0]),shape_sys=float(np.hypot(*sp)),la0=X[0][1],la0_stat=hw(bo[:,1]),la0_sys=float(np.hypot(*sl)),shape_by_config=dict(zip(keys,ps)),m2lnL=R[keys[0]]["m2lnL"])
        print(f"\n{fam}: shape {ps[0]:.3f} +- {fo['shape_stat']:.3f} stat +- {fo['shape_sys']:.3f} sys (configs {np.round(ps,3)}); log a0 {X[0][1]:.4f} +- {fo['la0_stat']:.4f} +- {fo['la0_sys']:.4f}; a0 {10**X[0][1]:.3e}; -2lnL {fo['m2lnL']:.1f}")
        for ft in FT:
            T=[float(Tof(fam,x[0],x[1],ft)[0]) for x in X]; tb=Tof(fam,bo[:,0],bo[:,1],ft)
            if fam=="F3":
                s=np.hypot(fo["shape_stat"],fo["shape_sys"]); w="R1-FAILS" if (2-ps[0])>3*s else "R1-UNDECIDED"
                fo[ft]=dict(T="+inf",n_sigma_to_2=float((2-ps[0])/s),word=w,boot_frac_n_above_2=float((bo[:,0]>2).mean())); print(f"   {ft}: kappa predicted 0, T=+inf; n=2 is {(2-ps[0])/s:.1f} sigma above the fit; {w}"); continue
            ml=abs(T[1]-T[0]); fl=max(abs(T[2]-T[0]),abs(T[3]-T[0])); st=hw(tb); sy=float(np.hypot(ml,fl)); s=float(np.hypot(st,sy)); wf,wl=word(T[0],s,sy)
            if fam=="F4" and (bo[:,0]>290).mean()>0.00135: wl="R1-UNDECIDED"
            fo[ft]=dict(kappa_measured=float(10**X[0][1]/UNIT[ft]),kappa_from_shape=float(10**lk(fam,ps[0])[0]),T=T[0],stat=st,sys_ml=ml,sys_floor=fl,sys_floor_abs5_only=abs(T[2]-T[0]),sys=sy,sigma_T=s,ratio=abs(T[0])/s,T_configs=T,boot_pct=np.percentile(tb,[.135,2.5,16,50,84,97.5,99.865]).tolist(),boot_frac_positive=float((tb>0).mean()),word_frozen=wf,word=wl)
            print(f"   {ft}: kappa measured {fo[ft]['kappa_measured']:.3f}, from shape {fo[ft]['kappa_from_shape']:.3f}; T {T[0]:+.3f} stat {st:.3f} sys {sy:.3f} (M/L {ml:.3f}, floor {fl:.3f}; 5 km/s alone {abs(T[2]-T[0]):.3f}) sigma_T {s:.3f} ratio {abs(T[0])/s:.2f}; frozen rule {wf}; with the 0.05 restriction {wl}; T configs {np.round(T,3)}; boot T>0 {np.mean(tb>0):.4f}")
        fam_out[fam]=fo
    out["families"]=fam_out
    # variants
    print("\nVARIANTS (T canonical; subtract 0.082 for alt)"); v={}
    for n,x in dict(no_bulge=b["subsets"]["no_bulge"]["best"],bulge_only=b["subsets"]["bulge_only"]["best"],quality1=b["subsets"]["quality1"]["best"],flow_distances=R["flow"]["best"],R_above_1kpc=R["rin"]["best"],profile=R["profile"]["best"]).items():
        v[n]=dict(a=x[0],la0=x[1],T=float(Tof("F1",x[0],x[1],"canonical")[0])); print(f"  {n:15s} a {x[0]:.3f} log a0 {x[1]:.4f} T {v[n]['T']:+.3f}")
    print("  leave one galaxy out, five largest T shifts",[(n,round(t,3)) for n,t in b["leave_one_out"]]); out["variants"]=v
    y=R["ycen"]; yb=B["ycen"]; print(f"\nFREE MASS-TO-LIGHT CENTRE: a {y['best'][0]:.3f}+-{y['sd'][0]:.3f}, log a0 {y['best'][1]:.4f}+-{y['sd'][1]:.4f}, centre {y['best'][2]:.3f}+-{y['sd'][2]:.3f}; corr(a,log a0) {y['corr'][0][1]:+.2f}, corr(a,centre) {y['corr'][0][2]:+.2f}, corr(log a0,centre) {y['corr'][1][2]:+.2f}")
    fy={}
    for ft in FT:
        t=Tof("F1",yb[:,0],yb[:,1],ft); fy[ft]=[float(Tof("F1",y["best"][0],y["best"][1],ft)[0]),hw(t)]; print(f"   {ft}: T {fy[ft][0]:+.3f} +- {fy[ft][1]:.3f} (stat)")
    for r in y["by_centre"]: print(f"   centre {r[0]:.2f}: a {r[1]:.3f} log a0 {r[2]:.4f} d(-2lnL) {r[3]:.1f} T(can) {Tof('F1',max(r[1],.05),r[2],'canonical')[0]:+.3f}")
    out["free_centre"]=dict(best=y["best"],sd=y["sd"],corr=y["corr"],T=fy,by_centre=y["by_centre"])
    # per-galaxy likelihood difference between families
    f=b["best"][2]; l={k:Pack(gal).m2lnL(table(k,R[n]["best"][0]),R[n]["best"][1],P.sig("f",R[n]["best"][2])) for k,n in dict(F1="base",F2="F2",F3="F3",F4="F4").items()}
    print("\nFAMILY QUALITY, -2lnL minus F1, with the galaxy-to-galaxy error"); q={}
    for k in ("F2","F3","F4"): dd=l[k]-l["F1"]; q[k]=[float(dd.sum()),float(dd.std()*np.sqrt(len(dd)))]; print(f"  {k}: {q[k][0]:+.1f} +- {q[k][1]:.1f}")
    out["family_quality_vs_F1"]=q
    # check: nuisance minimum against scipy, Laplace against importance sampling
    rng=np.random.default_rng(3); w=0; lw=[]
    for c in range(40):
        i=rng.integers(P.N); a=rng.uniform(.4,1.8); la=rng.uniform(-10.2,-9.8); g=Pack([gal[i]]); s=g.sig("f",f); L=g.m2lnL(table("F1",a),la,s)[0]; c2,H=g.last
        fn=lambda t:np.concatenate([(g.V-g.pred(t[None],table("F1",a),la,False))/s,t]); w=max(w,float(c2[0]-min(2*least_squares(fn,x0).cost for x0 in (np.zeros(4),rng.standard_normal(4)))))
        if c<10:
            Ch=np.linalg.cholesky(np.linalg.inv(H[0])*1.3); z=rng.standard_normal((20000,4)); t=g.t[0]+z@Ch.T
            la_=np.array([(fn(x)**2).sum() for x in t]); lnw=-0.5*la_+0.5*(z**2).sum(1)+np.log(np.diag(Ch)).sum()
            m=lnw.max(); lw.append(float(L-(2*np.log(s)).sum()+2*(m+np.log(np.exp(lnw-m).mean()))))
    lw=np.array(lw); print(f"\nper-galaxy minimum minus scipy, worst {w:.3f}; Laplace minus sampled integral: mean {lw.mean():+.3f}, worst {np.abs(lw).max():.3f} (in -2lnL)")
    chk("nuisance minimum agrees with scipy within 0.1",w<0.1); chk("Laplace within 0.3 of the sampled integral",np.abs(lw).max()<0.3)
    ws=0
    for md in ("f","abs5","none"):
        sg=P.sig(md,f); tb=table("F1",b["best"][0]); P.t[:]=0; L0=P.m2lnL(tb,b["best"][1],sg); m=L0.copy()
        for _ in range(20): P.t=2*rng.standard_normal((P.N,4)); m=np.minimum(m,P.m2lnL(tb,b["best"][1],sg))
        ws=max(ws,float((L0-m).max())); print(f"   floor mode {md}: worst per-galaxy gain from 20 random starts {(L0-m).max():.3f}")
    chk("every galaxy at its lowest minimum in all three floor modes (0.1)",ws<0.1)
    chk("bootstrap draws finite",all(np.isfinite(B[k]).all() for k in B))
    # binned route
    x0,bd,BINERR=binned(P,np.random.default_rng(4),300)
    import builtins; globals()["BINERR"]=BINERR
    import multiprocessing as mp
    with mp.get_context("fork").Pool(4) as pool: m=np.concatenate(pool.map(chk_mock,range(4)))
    bias=m.mean(0)-np.array(b["best"][:2]); xc=x0-bias; sd=[hw(bd[:,0]),hw(bd[:,1])]
    print(f"BINNED ROUTE: raw a {x0[0]:.3f} log a0 {x0[1]:.4f}; bias on 100 mocks {bias.round(3)} (MC err {(m.std(0)/10).round(3)}); corrected a {xc[0]:.3f} +- {sd[0]:.3f}, log a0 {xc[1]:.4f} +- {sd[1]:.4f}; T(can) {Tof('F1',xc[0],xc[1],'canonical')[0]:+.3f}")
    chk("binned route agrees with the main fit within 2 combined sigma",abs(xc[0]-b["best"][0])<2*np.hypot(sd[0],b["boot_sd"][0]) and abs(xc[1]-b["best"][1])<2*np.hypot(sd[1],b["boot_sd"][1]))
    out["binned"]=dict(raw=x0.tolist(),bias=bias.tolist(),corrected=xc.tolist(),sd=sd)
    # shape-free bound
    print("\nSHAPE-FREE BOUND"); ed=np.arange(-12,-7.99,0.2); rng=np.random.default_rng(6); N=P.N; W=np.vstack([np.ones(N),[np.bincount(rng.integers(0,N,N),minlength=N) for _ in range(2000)]])
    def prof(Yc):
        gN=P.g+Yc*P.d+1.4*Yc*P.b; go=P.V**2/P.R*ACC; k=np.digitize(np.log10(go),ed); S=np.zeros((N,len(ed)+1)); c=S.copy()
        np.add.at(S,(P.id,k),1-gN/go); np.add.at(c,(P.id,k),1); has=c>0; S=np.where(has,S/np.maximum(c,1),0); return (W@S)/np.maximum(W@has,1e-9),has.sum(0)
    u5,n5=prof(.5); u6,_=prof(.6); sel=[]; rows=[]
    for k in range(1,len(ed)):
        if n5[k]==0: continue
        m0,s0,sh=u5[0,k],u5[1:,k].std(),abs(u6[0,k]-u5[0,k]); s=np.hypot(s0,sh); ok=n5[k]>=5 and m0>2*s; rows.append((k,ok)); lo,hi=10**ed[k-1],10**ed[k]
        print(f"  g_obs {lo:.2e}-{hi:.2e} (x to {hi/10**b['best'][1]:.2f}): 1-mu {m0:+.3f} +- {s0:.3f} stat, {sh:.3f} M/L; galaxies {n5[k]}; {'constrained' if ok else 'not constrained'}")
    ks=[k for k,ok in rows if ok]; run=[ks[0]]
    for k in ks[1:]:
        if k==run[-1]+1: run.append(k)
        else: break
    wk=np.array([(10**(2*ed[k])-10**(2*ed[k-1])) for k in run]); a0=10**b["best"][1]; res={}
    for n,u in (("0.5",u5),("0.6",u6)):
        D=(u[:,run]*wk).sum(1)/a0**2; K=np.sqrt(8*np.pi/D); res[n]=dict(x_max=float(10**ed[run[-1]]/a0),Delta=float(D[0]),kappa_max=float(K[0]),kappa_max_95=float(np.percentile(K[1:],95)))
        print(f"  centre {n}: x_max {res[n]['x_max']:.2f}, Delta(x<x_max) {D[0]:.2f} +- {D[1:].std():.2f}, kappa <= {K[0]:.2f} (95 per cent: {res[n]['kappa_max_95']:.2f})")
    out["shape_free_bound"]=res
    if not MUT: json.dump(dict(out,mocks=json.load(open(os.path.join(HERE,"mocks.json"))),config_fits=R),open(os.path.join(HERE,"sho7_results.json"),"w"),indent=1)
    print("failures:",fails); sys.exit(fails>0)
