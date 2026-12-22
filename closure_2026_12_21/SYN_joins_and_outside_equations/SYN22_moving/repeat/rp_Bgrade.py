"""Items (iv), (v) with less noise: averages over the first and last looks, where the lumps are, and a direct count of close clumps."""
from rp_B2 import *
import json
out=open(HERE+"/rp_Bgrade.out","w")
def say(*a): print(*a,flush=True); print(*a,file=out,flush=True)
for n in ("200k","50k"):
    r={}
    for k in ("live","twin"):
        J=[json.loads(l) for l in open(f"{HERE}/rp_B2_{k}_{n}.jsonl")][1:]; q=np.array([j["thick2"] for j in J]); e=q[-15:]; r[k]=e.mean(0)-q[0]; z=q[-15:].std(0)/np.sqrt(5)
        say(f"{k} {n}: thickness at 2 lengths, rms {q[0,0]:.4f} -> {e[:,0].mean():.4f} +- {z[0]:.4f} (single look at the end {q[-1,0]:.4f}); median {q[0,1]:.4f} -> {e[:,1].mean():.4f} +- {z[1]:.4f}; random speed at 2 lengths {J[0]['sR2']:.2f} -> {np.mean([j['sR2'] for j in J[-15:]]):.2f}; lumps by time {[round(j['lump'],4) for j in J[::10]]}")
        z=np.load(f"{os.environ['SCR']}/B_{k}_{n}.npz"); x=z["x"]-centre(z["x"]); m=np.full(len(x),MT/len(x)); R=np.hypot(x[:,0],x[:,1])
        nb=141; e_=(np.arange(nb+1)-nb/2)*.15; H=np.histogram2d(x[:,0],x[:,1],bins=[e_,e_])[0]; S=gaussian_filter(H,2); c=(e_[1:]+e_[:-1])/2; rr=np.hypot(*np.meshgrid(c,c,indexing="ij")); b=(rr/.3).astype(int); mean=np.bincount(b.ravel(),S.ravel())/np.bincount(b.ravel()); L=(S>3*mean[b])&(rr>RD)
        say(f"     end: lump share by distance (lengths 1-2,2-3,3-4,4-5,5-6,6+): {[round(float(H[L&(rr>a*RD)&(rr<=q*RD)].sum()/len(x)),5) for a,q in ((1,2),(2,3),(3,4),(4,5),(5,6),(6,9))]}; share of all stars beyond 5 lengths {float((R>5*RD).mean()):.4f}")
    say(f"   thickness growth live over twin, {n}: rms {r['live'][0]/r['twin'][0]:.2f}, median {r['live'][1]/r['twin'][1]:.2f} (limit 1.5)")
