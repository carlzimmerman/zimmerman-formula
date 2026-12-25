# comparison at the end: RFS1's own leftover e x sp in place of mine
import sys; from b_core import *
ft=sys.argv[1]; L=leftovers(ft); Q=load("sets_%s_W20_3.pkl"%ft); L2=[]
import pandas as pd
o={k:[] for k in L}
for q in Q:
    t=q["d"]; o["tag"].append(np.full(len(t),q["tag"])); o["ra"].append(t.ra.values); o["dec"].append(t.dec.values); o["cz"].append(t.cz.values.astype(float)); o["D"].append(t.D.values); o["inc"].append(t.inc.values.astype(float)); o["snr"].append(t.snr.values.astype(float)); o["ms"].append(t.lms.values.astype(float)); o["mb"].append(t.mb.values.astype(float)); o["x"].append(t.x.values.astype(float)); o["d"].append(q["e"]*q["sp"]); o["s"].append(q["sp"]); o["use"].append(np.abs(q["e"])<3)
M={k:np.concatenate(v) for k,v in o.items()}
_,i=cKDTree(unit(L["ra"],L["dec"])).query(unit(M["ra"],M["dec"])); k=L["use"][i]&M["use"]; print(ft,"discs in both",k.sum(),"corr of the two leftovers %.3f"%np.corrcoef(L["d"][i][k],M["d"][k])[0,1],"slope",np.polyfit(M["d"][k],L["d"][i][k],1).round(3),"corr of z %.3f"%np.corrcoef(zscore(L["d"],L["s"])[i][k],zscore(M["d"],M["s"])[k])[0,1],"s ratio pct",np.percentile((L["s"][i]/M["s"])[k],[5,50,95]).round(2),"z spread mine %.4f lib %.4f"%(zscore(L["d"],L["s"])[i][k].std(),zscore(M["d"],M["s"])[k].std()))
T,P,_=sky(M); X=design(T,P); h=P["h"]; s0=width(T["mb"][h],P["R"],ft); z=zscore(T["d"],T["s"]); r=fit(P["dv"],s0,z[h],X,T["d"][h],800.,full=True); E=errors(T,P,ft,800.,X,True,100,2); print("  RFS1's leftover in my reading: b %+.3f +- %.3f"%(r["b"],max(a.std(ddof=1) for a in E)),[round(a.std(ddof=1),3) for a in E],"n",len(h),"hosts",len(np.unique(h)),"lone",len(T["d"]))
# my d with their weights and the other way round
