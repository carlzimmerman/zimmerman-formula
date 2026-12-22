"""SHO41 step 6: simulated samples on the real galaxies' shapes, so that the test's strength is known before it is run. No real speed enters.
python3 -I p41_power.py run TRUTHS COPIES PROCS GROUP TAG [VARIANT] | show TAG
truth = law or law:size (size of its difference from the round relation). VARIANT: the galaxies are drawn with another mass model (p41_field.py) and fitted with the main one."""
import os,sys,json,pickle,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); sys.dont_write_bytecode=True; import p41_fit as F; P=F.P; LAWS=P.LAWS
OTHER=dict(press10=dict(press=10.),press20=dict(press=20.),mls=dict(relation="mls"),see12=dict(fwhm=1.2),see30=dict(fwhm=3.),dust5=dict(dust=.05))       # dust5: speeds lowered by 5 per cent at the centre at 70 degrees, times tan(tilt), falling with the disc length. The others: gas pressure support of 10 and 20 km/s; another curve of the relation; other sharpness of the slit spectra
def sample(truth,seed,group,la=np.log(1.0e-10),variant=None,spread=1.,press=0.,relation="simple",fwhm=None,dust=0.):
    """speeds drawn from a law, with the noise of the fit and errors of the mass models: common and own slope of mass-to-light, star scale, gas, ripples, tilt and distance"""
    r=np.random.default_rng(seed); law,_,A=truth.partition(":"); A=float(A) if A else (0. if law=="round" else 1.); C=pickle.load(open(os.path.join(HERE,"cache","curves.pkl"),"rb")); G=dict(la=la,c=r.normal()*F.PRI["c"]*spread,lf=r.normal()*F.PRI["lf"]*spread,q=r.normal()*F.PRI["q"]*spread,A=A,b=0.)
    fd=os.path.join(HERE,"cache","fields"+("_"+variant if variant and variant!="disc" else "")); V={}; S=[]; G["b"]=(np.random.default_rng(seed+5000).normal()*F.PRI["b"]*spread if variant not in ("ball","sphere","disc") else -F.B0); G["h"]=np.random.default_rng(seed+7000).normal()*F.PRI["h"]*spread*(variant is None or variant in ("thick","gaswide","gastight","flat03")); G["d"]=np.random.default_rng(seed+6000).normal()*F.PRI["d"]*spread*(variant!="flat03")
    for g in P.load(None if group=="all" else group,fd=fd):
        c=C[g.n]; top=.95*np.sqrt(max((g.pulls(("round",))["round"]*g.R)[5:35])); n=len(c["x"]); V[g.n]=np.full(n,top); o=F.One(g,dict(c,V=V[g.n]),zone="all",see=9.,fwhm=fwhm)
        if o.ok: S.append(o)
    M=F.Many(S,relation,press); t=r.normal(size=(M.n,4)); m=M.model(law,t,G); nu=F.NOISE["nu"]
    for i,o in enumerate(S): k=len(o.V); V[o.n][o.k]=(1-dust*np.exp(-o.x)*np.tan(np.radians(o.g.x["inc"]))/np.tan(np.radians(70)))*np.maximum(o.L@(m[i,:k]+r.normal(size=k)*np.sqrt(nu/r.chisquare(nu))),1.)
    return V,G
def sizes(M,la=None,both=True,**k):
    """the two sizes: A of the action's own disc field, B of the settling rule, each alone, and together"""
    o={}
    for nm,l in (("A","action"),("B","settling")): z=F.solve(M,l,A=None,la=la,**k); o[nm]=[z["G"]["A"],z["err"]["A"],float(np.exp(z["G"]["la"])*1e10),1+z["G"]["c"],float(np.exp(z["G"]["lf"])),F.Q0+z["G"]["q"],z["F"],z["curv"]["A"]]
    if both: z=F.solve(M,"action",A=None,la=la,both=True,**k); o["AB"]=[z["G"]["A"],z["err"]["A"],z["G"]["B"],z["err"]["B"],z["F"]]
    return o
def judge(M,la=None,laws=LAWS,size=True,**k):
    R={l:F.solve(M,l,A=0 if l=="round" else 1,la=la,**k) for l in laws}; o=dict(n=M.n,pts=int(M.nb.sum()))
    for l in laws: G=R[l]["G"]; o[l]=dict(F=R[l]["F"],a0=float(np.exp(G["la"])*1e10),s=float(1+G["c"]),gas=float(np.exp(G["lf"])),q=float(F.Q0+G["q"]),over={m:F.gain(R[m],R[l]) for m in laws if m!=l})
    if size: o.update(sizes(M,la,**k))
    return o
def job(a):
    truth,seed,group,tag,var=a; f=os.path.join(HERE,"parts",f"mock_{tag}_{truth.replace(':','_')}_{var or 'main'}_{seed}.json")
    if os.path.exists(f): return truth,seed
    V,G=sample(truth,seed,group,**(OTHER[var] if var in OTHER else dict(variant=var))); M=F.build(group,Vs=V); o=judge(M,laws=("round","action","settling","rd1","kpc2")) if var is None else dict(sizes(M,both=False),n=M.n,pts=int(M.nb.sum())); o.update(truth=truth,seed=seed,variant=var,true={k:float(v) for k,v in G.items()}); json.dump(o,open(f,"w")); return truth,seed
def shift(tag):
    """how far a wrong mass model moves the two sizes: same galaxies, same noise, other truth"""
    import glob; D={}; R=[]
    for f in glob.glob(os.path.join(HERE,"parts",f"mock_{tag}_*.json")): o=json.load(open(f)); D[o["truth"],o["variant"] or "main",o["seed"]]=o
    for v in sorted({k[1] for k in D}-{"main"}):
        for t in sorted({k[0] for k in D if k[1]==v}):
            S=[k[2] for k in D if k[:2]==(t,v) and (t,"main",k[2]) in D]; d=np.array([[D[t,v,s]["A"][0]-D[t,"main",s]["A"][0],D[t,v,s]["B"][0]-D[t,"main",s]["B"][0],D[t,v,s]["B"][2]-D[t,"main",s]["B"][2],D[t,v,s]["B"][3]-D[t,"main",s]["B"][3]] for s in S]); m=d.mean(0); e=d.std(0,ddof=1)/np.sqrt(len(S)); R.append((v,t,m,e)); print(f"{v:9s} truth {t:9s} {len(S)} copies: A {m[0]:+.2f} +- {e[0]:.2f}   B {m[1]:+.2f} +- {e[1]:.2f}   a0 {m[2]:+.3f}   slope {m[3]:+.2f}")
    return R
def show(tag):
    import glob; D={}
    for f in sorted(glob.glob(os.path.join(HERE,"parts",f"mock_{tag}_*.json"))): o=json.load(open(f)); D.setdefault((o["truth"],o["variant"] or "main"),[]).append(o)
    for (t,v),O in D.items():
        if v!="main": continue
        q=lambda f:np.array([f(o) for o in O]); w=lambda v:f"{v.mean():+6.1f} ({v.min():+.0f} to {v.max():+.0f})"; z=lambda x:f"{x.mean():+.2f} spread {x.std(ddof=1) if len(x)>1 else 0:.2f}"
        print(f"truth {t:12s} mass model {v:8s} {len(O)} copies, {O[0]['n']} galaxies, {O[0]['pts']} bins\n   size of the action's disc field A {z(q(lambda o:o['A'][0]))}, own error {q(lambda o:o['A'][1]).mean():.2f} | size of the settling rule B {z(q(lambda o:o['B'][0]))}, own error {q(lambda o:o['B'][1]).mean():.2f} | together A {z(q(lambda o:o['AB'][0]))}, B {z(q(lambda o:o['AB'][2]))}\n   settling over round {w(q(lambda o:o['settling']['over']['round']['gain']))} = {q(lambda o:o['settling']['over']['round']['z']).mean():+.1f} errors, spread {q(lambda o:o['settling']['over']['round']['z']).std():.1f}; over action {w(q(lambda o:o['settling']['over']['action']['gain']))}; over rd1 {w(q(lambda o:o['settling']['over']['rd1']['gain']))}; over kpc2 {w(q(lambda o:o['settling']['over']['kpc2']['gain']))} | a0 {z(q(lambda o:o['settling']['a0']))} slope {q(lambda o:o['settling']['s']).mean():.2f} against true {1+q(lambda o:o['true']['c']).mean():.2f}")
if __name__=="__main__":
    if sys.argv[1]=="show": show(sys.argv[2]); shift(sys.argv[2]); sys.exit()
    from multiprocessing import get_context
    T,n,pr,group,tag=sys.argv[2].split(","),int(sys.argv[3]),int(sys.argv[4]),sys.argv[5],sys.argv[6]; var=sys.argv[7] if len(sys.argv)>7 else None; t0=time.time(); J=[(t,900+k,group,tag,var) for k in range(n) for t in T]
    with get_context("fork").Pool(pr) as p:
        for i,(t,k) in enumerate(p.imap_unordered(job,J)): print(i+1,"of",len(J),t,k,f"{time.time()-t0:.0f} s",flush=True)
