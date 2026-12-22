"""SYN20 in SPARC, after the frozen rows, decides nothing: this law and SHO39's settling rule (one fitted number, no action) side by side in SHO39's judge. Which one is left when both sizes are free?
python3 -B syn20_rival.py <A|B|AB> <clean|beyond|clean inside> -> prints one line ($SYN20_SCRATCH/like.npz). Information only; kappa = 1/2 FITTED; footings never pooled."""
import os,sys,numpy as np
from syn20_lib import HERE,REPO
SC=os.environ["SYN20_SCRATCH"]; st,z=sys.argv[1:3]; sys.argv=sys.argv[:1]; H=REPO+"/closure_2026_12_21/SHO_shutoff_swing/SHO39_disc_equation"; sys.path.insert(0,H)
import s39_cand as K, s39_fit as F
Z=np.load(SC+"/like.npz"); g=[n for n in F.names(st) if n+"|1" in Z.files]; peaks=lambda x:(lambda E:np.where(np.isfinite(E),E*np.log(10),x["T"]))(Z[x["n"]+"|1"]); M={}
def settle(x): return M.setdefault(x["n"],K.FIN["settling cloud"](x))
S=F.build(g,tabs=[peaks,settle,K.O.ordfix("10")],cut=K.ZON[z],gam=.03); f=lambda A:F.fit(S,A=A,q=None,la=None); v=lambda w,n:"%+.2f +- %.2f"%(w["val"][w["keys"].index(n)],w["err"][w["keys"].index(n)])
r,p,s,b=f([0.,0.,1.]),f([1.,0.,1.]),f([0.,1.,1.]),f([None,None,1.]); c=[np.corrcoef(peaks(x)[2,2],settle(x)[2,2])[0,1] for x in (F.NM[n] for n in g) if np.isfinite(peaks(x)[2,2]).all() and np.isfinite(settle(x)[2,2]).all() and len(x["R"])>5]
print(f"{st:2s} {z:12s} {r['n']} galaxies: gain over the round relation: this law {r['f']-p['f']:+.1f}, settling rule {r['f']-s['f']:+.1f}, both sizes free {r['f']-b['f']:+.1f}; sizes together: this law {v(b,'A0')}, settling rule {v(b,'A1')}; the two pulls' shapes agree within a galaxy: median correlation {np.median(c):+.2f}",flush=True)
