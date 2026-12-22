"""SYN21, after the one run, decides nothing: attacks on the size P of the peaks law's disc effect in SHO41's 616 galaxies.
python3 -B syn21_after.py version <number> | halves | mock <truth> <seed> -> parts/after_*.json ; list -> job lines ; show -> syn21_after.out
version: SHO41's own list of versions and splits. halves: stars and gas get their own common numbers in weak-pull and strong-pull galaxies (SHO41's known trouble). mock: samples whose stars differ between those halves the way the round relation's fits say, fitted with one set: does the round relation then fake this law?
Information only; kappa = 1/2 FITTED; footings never pooled."""
import os,sys,json
sys.dont_write_bytecode=True; HERE=os.path.dirname(os.path.abspath(__file__)); A=sys.argv[1:]; sys.argv=["syn21.py","none"]; sys.path.insert(0,HERE)
import numpy as np, syn21 as M; F,P,FD,NOW=M.F,M.P,M.FD,M.NOW
import p41_run as R, s41_after as Q
VS=[(k,v) for k,v in list(R.VAR.items())[4:]+list(R.MORE.items()) if "variant" not in v[0]]; HV=((0,1.45),(1.45,99))
def three(b,s,exact=True):
    NOW[0]=FD; m=F.build("locked",**b); r=F.solve(m,"round",A=0,**s); f=F.solve(m,"action",A=1,**s); p=F.solve(m,"action",A=None,exact=exact,**s); g=F.gain(r,f); return dict(n=m.n,P=p["G"]["A"],err=p["err"]["A"],gain=g["gain"],z=g["z"],GR=r["G"],GP=f["G"],FR=r["F"],each=(np.array(r["each"])-np.array(f["each"])).tolist())
if A[0]=="list": print("\n".join([f"version {i}" for i in range(len(VS))]+["halves"]+[f"mock {t} {700+k}" for k in range(8) for t in ("round","peaks")]))
if A[0]=="version": i=int(A[1]); o=three(*VS[i][1]); o["name"]=VS[i][0]; o.pop("each"); json.dump(o,open(HERE+f"/parts/after_v{i:02d}.json","w"),default=float)
if A[0]=="halves": o=[three(dict(pick=Q.within(*h)),{}) for h in HV]; json.dump(o,open(HERE+"/parts/after_halves.json","w"),default=float)
if A[0]=="mock":
    t,seed=A[1],int(A[2]); NOW[0]=FD; V={}
    for k,h in enumerate(HV): g=F.solve(F.build("locked",pick=Q.within(*h)),"round" if t=="round" else "action",A=0 if t=="round" else 1)["G"]; V.update(Q.split("round" if t=="round" else "action",seed+100*k,Q.within(*h),{a:b for a,b in g.items() if a!="A"}))
    o=three(dict(Vs=V),{},exact=False); o.pop("each"); json.dump(o,open(HERE+f"/parts/after_mock_{t}_{seed}.json","w"),default=float); print(t,seed,round(o["P"],2),round(o["gain"],1))
if A[0]=="show":
    import glob; O=open(HERE+"/syn21_after.out","w"); w=lambda t:(print(t),print(t,file=O)); J=lambda f:json.load(open(f)); w("SYN21, after the one run, decides nothing. P: size of the peaks law's disc effect (0 round relation, 1 this law); gain over the round relation in 2 ln L (errors)")
    for f in sorted(glob.glob(HERE+"/parts/after_v*.json")): o=J(f); w(f"   {o['name']:48s} {o['n']:4d} galaxies: P {o['P']:+.2f} +- {o['err']:.2f}; gain {o['gain']:+6.1f} = {o['z']:+.1f}; a0 {np.exp(o['GR']['la'])*1e10:.2f} round, {np.exp(o['GP']['la'])*1e10:.2f} this law")
    if os.path.exists(HERE+"/parts/after_halves.json"):
        h=J(HERE+"/parts/after_halves.json"); W=np.array([1/o["err"]**2 for o in h]); e=np.concatenate([o["each"] for o in h]); g=sum(o["gain"] for o in h); w("   own common numbers for weak and strong pull: "+"; ".join(f"{n} {o['n']} galaxies P {o['P']:+.2f} +- {o['err']:.2f}, gain {o['gain']:+.1f}" for n,o in zip(("weak","strong"),h))+f"; mean P {sum(o['P']*x for o,x in zip(h,W))/W.sum():+.2f} +- {W.sum()**-.5:.2f}; gain together {g:+.1f} = {g/e.std()/len(e)**.5:+.1f}")
    for t in ("round","peaks"):
        D=[J(f) for f in sorted(glob.glob(HERE+f"/parts/after_mock_{t}_*.json"))]
        if len(D)>1: p=np.array([d["P"] for d in D]); z=np.array([d["P"]/d["err"] for d in D]); w(f"   simulated, stars differ between the halves, true law {t}: {len(D)} copies, one-set fit gives P {p.mean():+.2f} (spread {p.std(ddof=1):.2f}; {p.min():+.2f} to {p.max():+.2f}); P above 2 errors in {(z>=2).sum()}; gain {np.mean([d['gain'] for d in D]):+.1f}")
