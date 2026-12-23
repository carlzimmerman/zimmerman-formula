from core import *
gal=[q for q in S0 if use(q,"main")]
c=[window(q,"main")[0] for q in gal]
print("one inside ring:",sum(k.sum()==1 for k in c),"first ring among them:",sum(k[0] for k in c),"inside = first ring only:",sum(k[0] and k.sum()==1 for k in c),"of",len(gal),"rings<=4:",sum(len(q["R"])<=4 for q in gal))
rin=np.array([np.median(q["R"][k]) for q,k in zip(gal,c)]); print("inside radius below half a beam (15 arcsec):",(rin<15).sum())
sp=sparc_names(); g=viz(BASE+"input/apf1_apertif/galaxies.tsv")
print("SPARC names in the 568:",[(x["AName1"],x["AName2"]) for x in g if {norm(x["AName1"]),norm(x["AName2"])}&sp])
import collections; T=json.load(open("all.json")); print(all(np.isfinite(v["slope"]) and np.isfinite(v["err"]) for v in T.values()),len(T))
t=list(table(gal,"law_canonical")); m,x=t[0],t[1]; b=np.floor((m-9)/.5).astype(int); print("bins",collections.Counter(b.tolist()))
for k in sorted(set(b)): print(9+.5*k, "n",(b==k).sum(),"mean x %.2f sd %.2f"%(x[b==k].mean(),x[b==k].std()))
for d in ("law_canonical","law_alt"):
    z=np.array(list(table(gal,d))[2]); print(d,"median edge miss",np.median(z).round(3),"median inside",np.median(list(table(gal,d))[3]).round(3))
