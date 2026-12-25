# after the reading: which hosts carry b, and what mass steps say one by one
import sys; from b_core import *
ft=sys.argv[1]; L=leftovers(ft); T,P,o=sky(L); X=design(T,P); h=P["h"]; s0=width(T["mb"][h],P["R"],ft); z=zscore(T["d"],T["s"]); r=fit(P["dv"],s0,z[h],X,T["d"][h],800.,full=True); print(ft,"b %.3f"%r["b"])
act=np.unique(h); rng=np.random.default_rng(3); J=[]
for a in np.array_split(rng.permutation(act),60): w=np.where(np.isin(h,a),1e-9,1.); J.append(fit(P["dv"],s0,z[h],X,T["d"][h],800.,w=w,start=r["t"]))
J=np.array(J); print("60 blocks of hosts left out: error %.3f, b ranges %.3f to %.3f"%(np.sqrt(59/60*((J-J.mean())**2).sum()),J.min(),J.max()))
S,H,C_=errors(T,P,ft,800.,X,True,100,5); print("half 68 per cent range: shuffles %.3f hosts %.3f cubes %.3f"%tuple((np.percentile(a,84.13)-np.percentile(a,15.87))/2 for a in (S,H,C_)),"middle",np.median(H).round(3),np.median(C_).round(3))
for lo,hi in ((9,9.6),(9.6,10.2),(10.2,10.7),(10.7,11.5)):
    k=(T["mb"][h]>=lo)&(T["mb"][h]<hi); Y={a:(b[k] if isinstance(b,np.ndarray) else b) for a,b in X.items()}; q=fit(P["dv"][k],s0[k],z[h][k],Y,T["d"][h][k],800.,full=True); print("  mass %.1f to %.1f: b %+.2f +- %.2f (fit's own), n %d"%(lo,hi,q["b"],q["eb"],k.sum()))
k=T["mb"][h]>=9.6; Y={a:(b[k] if isinstance(b,np.ndarray) else b) for a,b in X.items()}; q=fit(P["dv"][k],s0[k],z[h][k],Y,T["d"][h][k],800.,full=True); print("  above 9.6: b %+.3f +- %.3f"%(q["b"],q["eb"]))
# parts of the leftover: only high-weight hosts; only signs
for nm,zz in (("sign only x 0.045",np.sign(T["d"])*.045),("d clipped at 2 s",zscore(np.clip(T["d"],-2*T["s"],2*T["s"]),T["s"]))): q=fit(P["dv"],s0,zz[h],X,T["d"][h],800.,full=True); print("  ",nm,"b %+.3f +- %.3f"%(q["b"],q["eb"]))
