"""SYN20 in SPARC, looked at after the frozen rows, decides nothing: the peaks law's disc pull split into its average shape over the galaxies (at equal R/Rd) and each galaxy's own departure from it, under SHO39's judge.
python3 -B syn20_own.py run <k> ; python3 -B syn20_own.py list ; python3 -B syn20_own.py show -> syn20_own.out ($SYN20_SCRATCH/like.npz from syn20_discs.py build). shuffle: own parts dealt to the wrong galaxies.
Information only; kappa = 1/2 FITTED; footings never pooled."""
import os,sys,json,numpy as np
from syn20_lib import HERE,REPO
SC=os.environ["SYN20_SCRATCH"]; arg=sys.argv[1:]; sys.argv=sys.argv[:1]; H=REPO+"/closure_2026_12_21/SHO_shutoff_swing/SHO39_disc_equation"; sys.path.insert(0,H)
V=[("AB","clean",None),("A","clean",None),("B","clean",None),("AB","all",None),("AB","beyond",None)]+[("AB","clean",i) for i in range(12)]; nm=lambda k:SC+f"/own_{k:02d}.json"; X=np.log(np.geomspace(.1,12,60))
if arg[0]=="list": print("\n".join(f"run {k}" for k in range(len(V))))
if arg[0]=="run":
    import s39_cand as K, s39_fit as F; k=int(arg[1]); st,z,sh=V[k]; Z=np.load(SC+"/like.npz"); g=[n for n in F.names(st) if n+"|1" in Z.files]
    def raw(n): x=F.NM[n]; E=Z[n+"|1"]; return np.where(np.isfinite(E),E*np.log(10),x["T"])
    def grid(n,out): x=F.NM[n]; l=np.log(x["R"]/x["Rd"]); i=np.argsort(l); t=raw(n); return np.array([[np.interp(X,l[i],t[a,b][i],left=out,right=out) for b in range(5)] for a in range(5)]) if out is not None else np.array([[np.interp(X,l[i],t[a,b][i]) for b in range(5)] for a in range(5)])
    N=[n for n in F.names("AB") if n+"|1" in Z.files]; Q=np.array([grid(n,np.nan) for n in N]); m=np.nanmean(Q,0); w=np.exp(-.5*((X[:,None]-X)/.12)**2); ok=np.isfinite(m[0,0]); m=(m[:,:,ok]@w[:,ok].T)/w[:,ok].sum(1)
    at=lambda t,x:np.array([[np.interp(np.log(x["R"]/x["Rd"]),X,t[a,b]) for b in range(5)] for a in range(5)]); mean=lambda x:at(m,x); own=lambda x:raw(x["n"])-mean(x)
    if sh is not None: to=dict(zip(g,np.random.default_rng(sh).permutation(g))); own=lambda x:at(np.nan_to_num(grid(to[x["n"]],None)-m),x)          # a missing table value counts as no departure
    S=F.build(g,tabs=[mean,own,K.O.ordfix("10")],cut=K.ZON[z],gam=.03); f=lambda A:F.fit(S,A=A,q=None,la=None); v=lambda w,n:[w["val"][w["keys"].index(n)],w["err"][w["keys"].index(n)]]; b=f([None,None,1.]); o=dict(mean=v(b,"A0"),own=v(b,"A1"))
    if sh is None:
        r,a,c=f([0.,0.,1.]),f([1.,0.,1.]),f([1.,1.,1.]); G=lambda p,q:(lambda e:[p["f"]-q["f"],float(e.sum()/(e.std()*np.sqrt(len(e)))),int((e>0).sum()),len(e)])(np.array(p["each"])-np.array(q["each"])); o.update(mean_over_round=G(r,a),law_over_mean=G(a,c),law_over_round=G(r,c))
    json.dump(o,open(nm(k),"w"),default=float); print(k,o)
if arg[0]=="show":
    O=open(HERE+"/syn20_own.out","w"); w=lambda t:(print(t),print(t,file=O)); w(__doc__.split("\n")[0]); D=[]
    for k,(st,z,sh) in enumerate(V):
        if not os.path.exists(nm(k)): continue
        o=json.load(open(nm(k)))
        if sh is not None: D.append((o["own"][0],o["mean"][0])); continue
        e=lambda q:f"{q[0]:+.1f} = {q[1]:+.1f} errors ({q[2]}/{q[3]} galaxies)"; w(f"   {st:2s} {z:7s} free together: average part {o['mean'][0]:+.2f} +- {o['mean'][1]:.2f}, own part {o['own'][0]:+.2f} +- {o['own'][1]:.2f}; average shape over round {e(o['mean_over_round'])}; full law over average shape {e(o['law_over_mean'])}; full law over round {e(o['law_over_round'])}")
    if len(D)>1: D=np.array(D); w(f"   AB clean, own parts dealt to the wrong galaxies, {len(D)} deals: own part {D[:,0].mean():+.2f} (spread {D[:,0].std(ddof=1):.2f}; {D[:,0].min():+.2f} to {D[:,0].max():+.2f}), average part {D[:,1].mean():+.2f}")
