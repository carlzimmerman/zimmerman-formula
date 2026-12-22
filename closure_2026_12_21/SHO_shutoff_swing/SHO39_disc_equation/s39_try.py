"""SHO39: the one scoring tool of the equation search (set A only). A candidate is a function eq(grid, M, a0) -> potential, or a function x -> table (5,5,n) of ln(g / g_round) on SHO23's nodes.
Every equation gets the same freedom: a0, the ripple factor q and four nuisances per galaxy are refitted for the round relation, for the action's own field and for the candidate.
The two ordinary effects (thick gas layer, random motion of the gas, 10 km/s, s39_ord.py) are in the prediction for all of them, at fixed size.
  tables(name, eq, procs=2)   solve eq in SHO23's mass model of each galaxy on the 25 nodes and store it (cache/eq_NAME_GALAXY.npz)
  score(name, tab, family, constants, log)   prints one block and appends one row to parts/trials_LOG.tsv
Sets B and X stay closed: one() refuses their galaxies unless ADDENDUM_A13.md is committed. tables() reads mass models only, no speeds, so it may be run for any galaxy."""
import os,sys,json,time,numpy as np, s39_fit as F, s39_vars as W, s39_ord as O
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,"..","SHO23_disc_field_kappa")); C=F.C; T=W.T
SAM={"clean":O.CLEAN,"clean inside":O.SAM["clean inside"],"beyond":F.OUT,"all":None}; COLS=["when","name","family","constants","sample","n_gal","n_pts","gain_over_round","gain_over_action","action_over_round","size_if_free","size_err","leftover_T","leftover_err","a0_e-10","q","q_err"]
_models=None
def model(n):
    """SHO23's mass model of galaxy n: m.g grid, m.Mg, m.Md, m.Mb masses per cell (stars per unit mass-to-light), m.gc Newton pulls in the plane at m.R"""
    global _models
    import sho23_field as SF
    if _models is None: _models={x["name"]:x for x in SF.used(SF.rows())}
    return SF.Model(_models[n]) if n in _models else None
def solve(n,eq):
    """ln(g_eq / g_round) at the galaxy's radii on the 5 x 5 nodes; eq(grid, M, a0) with a0 in (km/s)^2/kpc returns the potential on the grid (or a dict: pull=array at m.R)"""
    import sho23_solver as S, sho23_field as SF
    m=model(n)
    if m is None: return None
    o=np.full((5,5,len(m.R)),np.nan)
    for i,U in enumerate(SF.UN):
        M=m.Mg+U*m.Md+1.4*U*m.Mb; gN=m.gc[0]+U*m.gc[1]+1.4*U*m.gc[2]
        for j,a in enumerate(SF.AN):
            a0=a/S.ACC; P=eq(m.g,M,a0); gx=P["pull"] if isinstance(P,dict) else m.g.gplane(P,m.R); ok=(gx>0)&(gN>0); o[i,j]=np.where(ok,np.log(np.where(ok,gx,1)/np.where(ok,S.nu_s(np.maximum(gN,1e-9)/a0)*gN,1)),np.nan)
    return o
_eq=None
def _one(z):
    name,n=z; eq=_eq; f=os.path.join(H,"cache",f"eq_{name}_{n}.npz")
    if not os.path.exists(f):
        t=solve(n,eq)
        if t is not None: np.savez(f+f".{os.getpid()}.npz",t=t); os.replace(f+f".{os.getpid()}.npz",f)
def tables(name,eq,gal=None,procs=2):
    from multiprocessing import get_context
    global _eq; _eq=eq; J=[(name,n) for n in (gal or F.names("A"))]; t0=time.time()
    if procs>1:
        with get_context("fork").Pool(procs) as p: list(p.imap_unordered(_one,J,chunksize=1))
    else: [_one(j) for j in J]
    print(f"{name}: tables for {len(J)} galaxies, {time.time()-t0:.0f} s"); return load(name)
def load(name):
    """x -> table; galaxies or radii without a solution fall back to the action's own T (reported by score)"""
    def f(x):
        p=os.path.join(H,"cache",f"eq_{name}_{x['n']}.npz"); t=np.array(np.load(p)["t"]) if os.path.exists(p) else np.full_like(x["T"],np.nan); bad=~np.isfinite(t).all((0,1)); t[:,:,bad]=x["T"][:,:,bad]; f.bad[x["n"]]=int((bad&C.used(x)).sum()); return t
    f.bad={}; return f
def _try(S,A,k):
    try: return F.fit(S,A=A,**k)
    except np.linalg.LinAlgError: return dict(keys=[])          # a candidate without any effect has no size to fit
def one(z,tab,ordinary=1.,gal=None,q=None,la=None,nb=600,**bk):
    """bk goes to F.build: gam (mass-to-light gradient, dex per disc length), blur, cls"""
    if gal and set(gal)-set(F.names("A")):
        import s39_final as Z
        if not Z.frozen(): raise SystemExit("refused: galaxies outside set A, and ADDENDUM_A13.md is not committed")
    S=F.build(gal or F.names("A"),tabs=[T,tab,O.ord_("10")],cut=SAM[z],**bk); k=dict(q=q,la=la,nb=nb); o=ordinary
    r=F.fit(S,A=[0.,0.,o],**k); a=F.fit(S,A=[1.,0.,o],**k); c=F.fit(S,A=[0.,1.,o],**k); s=_try(S,[0.,None,o],k); t=_try(S,[None,1.,o],k); v=lambda w,key:(w["val"][w["keys"].index(key)],w["err"][w["keys"].index(key)]) if key in w["keys"] else (np.nan,np.nan)
    return dict(n=r["n"],pts=r["pts"],gain=r["f"]-c["f"],over_action=a["f"]-c["f"],action=r["f"]-a["f"],size=v(s,"A1"),left=v(t,"A0"),a0=float(np.exp(c["p"]["la"])*1e10),q=v(c,"q0"),each=dict(zip(r["names"],np.array(r["each"])-np.array(c["each"]))))
def score(name,tab,family,constants="none",log="main",samples=("clean","clean inside","beyond","all"),procs=1,**kw):
    if procs>1:
        from multiprocessing import get_context
        global _job
        _job=lambda z:one(z,tab,**kw)
        with get_context("fork").Pool(procs) as p: R=p.map(_run,samples)
    else: R=[one(z,tab,**kw) for z in samples]
    f=os.path.join(H,"parts",f"trials_{log}.tsv"); new=not os.path.exists(f); print(f"== {name} [{family}] constants: {constants}")
    with open(f,"a") as h:
        if new: h.write("\t".join(COLS)+"\n")
        for z,r in zip(samples,R):
            h.write("\t".join(str(v) for v in [time.strftime("%Y-%m-%d %H:%M"),name,family,constants,z,r["n"],r["pts"],round(r["gain"],1),round(r["over_action"],1),round(r["action"],1)]+[round(float(v),3) for v in (*r["size"],*r["left"],r["a0"],*r["q"])])+"\n")
            print(f"   {z:13s} {r['n']} gal {r['pts']} pts | better than round by {r['gain']:+.1f}, than the action's field by {r['over_action']:+.1f} (action over round {r['action']:+.1f}) | size if free {r['size'][0]:+.2f} +- {r['size'][1]:.2f} | leftover T {r['left'][0]:+.2f} +- {r['left'][1]:.2f} | a0 {r['a0']:.2f} q {r['q'][0]:.2f} +- {r['q'][1]:.2f}")
    b=getattr(tab,"bad",None)
    if b and sum(b.values()): print("   radii without a solution, filled with T:",{k:v for k,v in b.items() if v})
    return dict(zip(samples,R))
def _run(z): return _job(z)
if __name__=="__main__":
    zero=lambda x:np.zeros_like(x["T"]); t0=time.time(); score("round relation itself",zero,"control",log="control",procs=4); score("action's own field",T,"control",log="control",procs=4); print(f"{time.time()-t0:.0f} s")
    import sho23_solver as S
    ql=lambda g,M,a0:g.qumond(M,a0); tab=tables("quasilinear",ql,gal=F.names("A")[:6],procs=3); x=F.NM[F.names("A")[0]]; k=C.used(x); print("own quasi-linear table against the action's T, first galaxy, per cent in ln g:",np.round(100*(tab(x)-x["T"])[2,2][k],1)[:8],np.round(100*x["T"][2,2][k],1)[:8])
