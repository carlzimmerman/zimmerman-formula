"""R5 after the test, deciding nothing: where the power sits, star masses against the catalogue, share settled. r5_after.py"""
import json,os,numpy as np, r5_fit as T, r5_sample as R5
X=T.sample(); smp={x["n"]:x["smp"] for x in X}
for l in ("round","action","settling"):
    G=[]; 
    for s in range(6):
        q=json.load(open(os.path.join(T.PA,f"mock_{l}_{s}.json")))["clean"]; e=np.array(q["settling over round"]["each"]); k=np.array([smp[n] for n in q["names"]]); G.append([e.sum()]+[e[k==z].sum() for z in ("dwarf","things","phangs")])
    G=np.array(G); print(f"truth {l:9s} settling over round: all {G[:,0].mean():+.1f}, scatter of the six {G[:,0].std(ddof=1):.1f}; dwarfs {G[:,1].mean():+.1f}, THINGS {G[:,2].mean():+.1f}, PHANGS {G[:,3].mean():+.1f}")
LE={r["Name"]:r for r in R5.tsv("leroy2021_galaxies.tsv")}; d=[]
for x in X:
    if x["smp"]!="phangs": continue
    r=np.linspace(0,30*x["Rd"],20001)[1:]; m=.5*np.sum(2*np.pi*r*np.maximum(0,np.interp(r,x["R"],x["sb"],right=0)))*(r[1]-r[0])*1e6+.7*x["bb"][-1]*x["R"][-1]/T.S.G; n=x["n"]; L=LE.get(n) or LE.get(n[:3]+n[3:].zfill(4)); d.append(np.log10(m)-float(L["logMstar"]))
print(f"PHANGS star mass inside the last point minus the catalogue's total: median {np.nanmedian(d):+.2f} dex, 16 to 84 per cent {np.nanpercentile(d,16):+.2f} to {np.nanpercentile(d,84):+.2f}, extremes {min(d):+.2f} {max(d):+.2f}")
for z in ("dwarf","things","phangs"):
    w=[];y=[];e=[];c=[]
    for x in X:
        if x["smp"]!=z: continue
        k=x["dat"]; r=T.rnd(x["z"])[2,2]; t=2*np.pi*np.sqrt(x["R"]/r)*T.H0/1e3; w+=list((1/(1+(t/T.TAU)**2))[k]); y+=list((x["z"]["gN"][2,2]/T.AA[0,2,0])[k]); e+=list(abs(T.settle(x)[2,2]/2)[k]); c+=list(abs(x["T"][2,2]/2)[k])
    print(f"{z}: share settled median {np.nanmedian(w):.2f} ({np.nanpercentile(w,16):.2f} to {np.nanpercentile(w,84):.2f}); pull/a0 median {np.nanmedian(y):.2f}; settling differs from the round relation by a median {100*np.nanmedian(e):.1f} per cent in speed, action by {100*np.nanmedian(c):.1f}")
