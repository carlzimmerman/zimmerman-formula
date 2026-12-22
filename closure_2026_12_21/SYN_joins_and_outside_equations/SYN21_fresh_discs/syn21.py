"""SYN21: the disc pull of SYN20's law on SHO41's 616 discs outside SPARC. Sample, matter, fit, noise and priors are SHO41's; only the law's table T is this law's.
python3 -B syn21.py build                      -> $SYN21_SCRATCH/fields/*.npz (matter only, no speed read) and syn21_shape.out
python3 -B syn21.py mock <truth> <seed>        -> parts/mock_<truth>_<seed>.json (truth: peaks, round, action; simulated speeds)
python3 -B syn21.py real <version>             -> parts/real_<version>.json (needs the committed rules) ; python3 -B syn21.py show -> syn21.out
Information only; kappa = 1/2 FITTED; footings never pooled."""
import os,sys,json,pickle,time,subprocess
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v,"1")
sys.dont_write_bytecode=True; import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); REPO=os.path.abspath(os.path.join(HERE,*[".."]*3)); S41=REPO+"/closure_2026_12_21/SHO_shutoff_swing/SHO41_probes"; SC=os.environ["SYN21_SCRATCH"]; FD=SC+"/fields"; arg=sys.argv[1:]; sys.argv=sys.argv[:1]; os.makedirs(HERE+"/parts",exist_ok=True)
sys.path[:0]=[HERE+"/../SYN20_peaks",S41]
if arg[0]=="build":
    import p41_field as M41,p41_laws as P; from syn20_discs import disc,sgrid,pull,ratio; os.makedirs(FD,exist_ok=True); Y=pickle.load(open(M41.SAM,"rb")); t0=time.time(); A=[]; B=[]; C=[]
    from syn20_discs import ball
    part,parts=(int(arg[1]),int(arg[2])) if len(arg)>2 else (0,1); [os.makedirs(FD+v,exist_ok=True) for v in ("_ball","_sphere")]
    for x in Y[part::parts]:
        nm=x["n"].replace("/","_")+".npz"
        if all(os.path.exists(FD+v+"/"+nm) for v in ("","_ball","_sphere")): z=np.load(FD+"/"+nm); A.append(50*z["T"][1,1]); B.append(50*np.load(M41.path(x["n"]))["T"][1,1]); C.append(50*(np.load(FD+"_ball/"+nm)["T"]-z["T"])[1,1]); continue
        rd=float(np.load(M41.path(x["n"]))["rd"]); R=M41.XE*rd; s=sgrid(R); r=x["r"]; b,_=M41.stars(x); lr=r[-1]; lI=np.log(b); base=lambda q:np.exp(np.where(q<=lr,np.interp(q,r,lI),lI[-1]-(q-lr)/rd))*1e6; f,RH=M41.ring(x["lHI"]); gas=disc(lambda q:f(q)*1e6,[],4*RH,"sech2",.3,s); st=lambda S:disc(S,r,lr+8*rd,"exp",.196*rd**.633,s)
        u=np.linspace(.8*rd,3.5*rd,100); sl,b0=np.polyfit(u,np.interp(u,r,lI),1); flat=lambda q:np.where(q<1.5*rd,np.minimum(np.exp(b0+sl*q)*1e6,base(q)),base(q)); e=np.linspace(0,1.5*rd,400); m=np.concatenate([[0],np.cumsum(2*np.pi*((base(e)-flat(e))*e)[1:]*np.diff(e))]); bl=ball(e[1:],np.diff(m)/(4/3*np.pi*np.diff(e**3)),s); fl=st(flat)      # the central light above the disc's line as a round ball, as in p41_field.Model
        for v,stars in (("",st(base)),("_ball",fl+bl),("_sphere",fl+1.4*bl)):
            z=dict(np.load(M41.path(x["n"],v[1:] or None))); E=np.full((3,4,60),np.nan)
            for i,U in enumerate(M41.UN):
                gN=z["gg"]+U*z["gs"]
                for j,a in enumerate(M41.AN): e_,ok=ratio(gN,pull(np.array([stars,gas]),[U,1.],R,s,P.G,a/P.ACC,1),a/P.ACC); E[i,j]=np.where(ok,e_*P.LN,np.nan)
            np.savez(FD+v+"/"+nm,**dict(z,T=E))
        z=np.load(FD+"/"+nm); A.append(50*z["T"][1,1]); B.append(50*np.load(M41.path(x["n"]))["T"][1,1]); C.append(50*(np.load(FD+"_ball/"+nm)["T"]-z["T"])[1,1])
    if parts>1: print("part",part,f"{time.time()-t0:.0f} s"); sys.exit()
    k=[2,4,6,9,14,19,24,29,39,59]; O=open(HERE+"/syn21_shape.out","w")
    for t in (f"{len(Y)} galaxies, matter only. Median of ln(speed / round relation) in per cent at a0 0.9e-10, star scale 0.5; R/Rd "+" ".join(f"{M41.XE[i]:.1f}" for i in k),"   this law            "+" ".join(f"{v:+.1f}" for v in np.nanmedian(A,0)[k]),"   the action's field  "+" ".join(f"{v:+.1f}" for v in np.nanmedian(B,0)[k]),"   this law, change when the central light is a ball "+" ".join(f"{v:+.1f}" for v in np.nanmedian(C,0)[k]),f"   galaxies with a missing value: this law {sum(~np.isfinite(a).all() for a in A)}, the action {sum(~np.isfinite(a).all() for a in B)}"): print(t); print(t,file=O)
    print(f"{time.time()-t0:.0f} s"); sys.exit()
import p41_fit as F; P=F.P; load0=P.load; NOW=[None]; P.load=lambda group=None,fd=None,**k:load0(group,fd=NOW[0] or fd); import p41_power as W
_many=F.Many.__init__
def many(s,S,*a,**k):
    """SHO41's fit also needs the change of the law's table when the central light is a ball, or a heavier one: this law's own, not the action's"""
    _many(s,S,*a,**k)
    if NOW[0]: T=[np.array([np.load(FD+v+"/"+o.n.replace("/","_")+".npz")["T"] for o in S]) for v in ("","_ball","_sphere")]; assert np.array_equal(T[0],s.T,equal_nan=True); s.dT=T[1]-T[0]; s.hT=T[2]-T[1]
F.Many.__init__=many
def rules(): q=lambda *a:subprocess.run(["git","-C",HERE,*a],capture_output=True,text=True).stdout.strip(); f="../FROZEN_CRITERIA_SYN21.md"; return bool(q("log","-1","--format=%h","--",f)) and not q("status","--porcelain","--",f)
SECOND=dict(side=.04,tie=.3,smooth=.07,reach=3.,nu=4.); STAR=dict(free=F.FREE+("lu",),pri=dict(lu=.1*F.LN)); VER=dict(V1=({},{}),V2=({},STAR),canonical=({},dict(STAR,la=P.L0)),alt=({},dict(STAR,la=P.LALT)),noise2=(dict(noise=SECOND),{}))
def grade(Vs,ver,exact=False,action=True):
    b,s=VER[ver]; NOW[0]=FD; M=F.build("locked",Vs=Vs,**b); r=F.solve(M,"round",A=0,**s); f=F.solve(M,"action",A=1,**s); p=F.solve(M,"action",A=None,exact=exact,**s); g=F.gain(r,f); o=dict(n=M.n,bins=int(M.nb.sum()),P=p["G"]["A"],err=p["err"]["A"],curv=p["curv"]["A"],G=g,a0={k:float(np.exp(q["G"]["la"])*1e10) for k,q in (("round",r),("this",f))},star={k:.5*float(np.exp(q["G"].get("lu",0.))) for k,q in (("round",r),("this",f))})
    if action: NOW[0]=None; M=F.build("locked",Vs=Vs,**b); a=F.solve(M,"action",A=1,**s); assert a["n"]==f["n"]; o["H"]=F.gain(a,f)
    return o
if arg[0]=="mock":
    t,seed=arg[1],int(arg[2]); t0=time.time(); NOW[0]=FD if t=="peaks" else None; V,_=W.sample("round" if t=="round" else "action",seed,"locked"); o=grade(V,"V1",action=False); o["s"]=time.time()-t0; json.dump(o,open(HERE+f"/parts/mock_{t}_{seed}.json","w"),default=float); print(t,seed,round(o["P"],2),round(o["err"],2),round(o["G"]["gain"],1),f"{o['s']:.0f} s")
if arg[0]=="real":
    if not rules(): sys.exit("refused: the rules are not committed")
    json.dump(grade(None,arg[1],exact=True),open(HERE+f"/parts/real_{arg[1]}.json","w"),default=float)
if arg[0]=="show" and __name__=="__main__":
    import glob; O=open(HERE+"/syn21.out","w"); w=lambda t:(print(t),print(t,file=O)); J=lambda f:json.load(open(f)); w("SYN21. The peaks law on 616 discs outside SPARC. P: size of its disc effect left free (0 round relation, 1 this law); G, H: gain over the round relation, over the action's own field, 2 ln L (errors)")
    def word(o): z0,z1=o["P"]/o["err"],(o["P"]-1)/o["err"]; return "REPEATS" if z0>=2 and abs(z1)<=2 else "AGAINST IT" if z1<=-2 and o["G"]["z"]<=-2 else "CANNOT TELL"
    for t in ("peaks","round","action"):
        D=[J(f) for f in sorted(glob.glob(HERE+f"/parts/mock_{t}_*.json"))]
        if D: p=np.array([d["P"] for d in D]); g=np.array([d["G"]["gain"] for d in D]); ws=[word(d) for d in D]; w(f"   simulated, true law {t:6s} {len(D)} copies: P {p.mean():+.2f} (spread {p.std(ddof=1):.2f}, own error {np.mean([d['err'] for d in D]):.2f}); G {g.mean():+.1f} ({g.min():+.0f} to {g.max():+.0f}); "+", ".join(f"{x} {ws.count(x)}" for x in ("REPEATS","CANNOT TELL","AGAINST IT")))
    for v in VER:
        f=HERE+f"/parts/real_{v}.json"
        if os.path.exists(f): o=J(f); w(f"   REAL {v:9s} {o['n']} galaxies, {o['bins']} bins: P {o['P']:+.2f} +- {o['err']:.2f} (curvature {o['curv']:.2f}); G {o['G']['gain']:+.1f} = {o['G']['z']:+.1f} errors, {o['G']['up']} galaxies gain; H {o['H']['gain']:+.1f} = {o['H']['z']:+.1f} errors; a0 {o['a0']['round']:.2f} round, {o['a0']['this']:.2f} this law; star scale {o['star']['round']:.2f}, {o['star']['this']:.2f} -> {word(o)}")
