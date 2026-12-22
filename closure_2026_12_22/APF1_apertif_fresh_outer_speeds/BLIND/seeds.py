"""how often would 60 made-up samples give another word; gas treatment x tilt choice; mean-of-both gas"""
from sample import *
s=build(); LC=("law",A0["canonical"]); LA=("law",A0["alt"]); CO=("counted",); TU=("tuned",)
rng=np.random.default_rng(77); out={}
for n,k in (("law_canonical",LC),("law_alt",LA),("counted",CO),("tuned",TU)):
    f=grade(k,s); M=np.array([[g["A"],g["B"]] for g in (grade(k,fake(k,s,f["s"],rng)) for _ in range(1500))]); w=[]
    for _ in range(4000):
        q=M[rng.integers(0,len(M),60)]; z=max(abs((f["A"]-q[:,0].mean())/q[:,0].std(ddof=1)),abs((f["B"]-q[:,1].mean())/q[:,1].std(ddof=1))); w.append("HOLDS" if z<=2 else "BREAKS" if z>3 else "STRAINED")
    out[n]={t:round(w.count(t)/len(w),3) for t in ("HOLDS","STRAINED","BREAKS")}; print(n,"zA %+.2f zB %+.2f"%((f["A"]-M[:,0].mean())/M[:,0].std(),(f["B"]-M[:,1].mean())/M[:,1].std()),"words from 60 at a time:",out[n])
io=np.rad2deg(np.arccos(np.sqrt(np.clip((s.ba**2-.04)/.96,0,1)))); both=(io>=40)&(io<=80)
nrm,tail=build(normgas=True),build(taper="tail"); half=build(); half.ug=.5*(nrm.ug+tail.ug)
for t,o in (("as listed",s),("raised everywhere",nrm),("beyond last ring",tail),("half and half",half)):
    for u,m in (("all",np.ones(len(io),bool)),("both tilts 40-80",both),("tilt>=50",s.incm>=50)):
        o2=sub(o,m); a,b,c,d=(grade(k,o2) for k in (LC,LA,CO,TU)); print("gas %-18s %-17s n %d LC A%+.3f B%+.3f LA A%+.3f | CO-LC %+.1f CO-LA %+.1f TU-LC %+.1f"%(t,u,len(o2.r),a["A"],a["B"],b["A"],c["L0"]-a["L0"],c["L0"]-b["L0"],d["L0"]-a["L0"])); out["gas %s | %s"%(t,u)]=dict(n=len(o2.r),law_canonical_A=a["A"],law_canonical_B=a["B"],law_alt_A=b["A"],gap_counted_canonical=c["L0"]-a["L0"],gap_counted_alt=c["L0"]-b["L0"],gap_tuned_canonical=d["L0"]-a["L0"])
json.dump(out,open(WORK+"res_seeds.json","w"),indent=1)
