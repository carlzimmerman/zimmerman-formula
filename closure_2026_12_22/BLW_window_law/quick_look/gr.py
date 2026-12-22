from winlib import *
import spd1 as SP, glob
D=sys.argv[1] if len(sys.argv)>1 else "parts"
G=Q8.load_sparc(); n=len(G); Z=[np.load(f"{D}/{i:03d}.npz") for i in range(n)]
nt=np.concatenate([z["nt"].ravel() for z in Z]); print("Newton via windows / exact: median %.3f, 5-95%%: %.3f %.3f"%(np.nanmedian(nt),*np.nanpercentile(nt,[5,95])))
for f,a0 in FOOT.items():
    T=[z[f] for z in Z]; r=SP.grade_set(G,T,a0,range(n),False,np.random.default_rng(SP.SEED)); print(f,{k:v for k,v in r.items() if k in("S_ex","S_alg","t_ex","t_alg","sd_ex")})
    TA=[np.load(os.path.join(Q8.PARTS,f,f"{i:03d}.npz"))["T"] for i in range(n)]; r=SP.grade_set(G,TA,a0,range(n),False,np.random.default_rng(SP.SEED)); print("  AQUAL",r["S_ex"],r["t_ex"])
    a=np.concatenate([t[2] for t in T]); print("  T at U .6: percentiles 5,25,50,75,95",np.round(np.percentile(a,[5,25,50,75,95]),3))
