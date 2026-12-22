"""SHO38: judges the sealed samples (A11, Controls): every kind named right and mean A within 0.15 of the truth, for the whole sample and each zone, both estimators. Input: lines written by s38_mocks.py open."""
import sys,json,glob,numpy as np
mut="MUTATE" in sys.argv; src="allblur" if "allblur" in sys.argv else "beams"; R=[json.loads(l) for f in sorted(glob.glob(f"parts/sealed_{src}{'_mut' if mut else ''}_[0-9]*.txt")) for l in open(f) if l[0]=="{"]; R.sort(key=lambda r:r["mock"]); k=np.array([r["kind"] for r in R]); bad=0; print(len(R),"samples,",int(k.sum()),"field,",int((1-k).sum()),"round","(MUTATED: analysed as if no beam existed)" if mut else "")
for z in R[0]["A"]:
    for i,e in enumerate(("lead's estimator","SHO37's estimator")):
        a=np.array([r["A"][z][i] for r in R]); right=((a>.5)==(k==1)).sum(); m1,m0=a[k==1].mean(),a[k==0].mean(); s1,s0=a[k==1].std(ddof=1)/max((k==1).sum(),1)**.5,a[k==0].std(ddof=1)/max((k==0).sum(),1)**.5; ok=right==len(R) and abs(m1-1)<.15 and abs(m0)<.15
        if z!="U alone": bad+=not ok
        print(f"{'PASS' if ok else 'FAIL'} {z:8s} {e:18s} right {right}/{len(R)}, mean A: field {m1:+.2f} +- {s1:.2f}, round {m0:+.2f} +- {s0:.2f}, scatter {a[k==1].std(ddof=1):.2f} / {a[k==0].std(ddof=1):.2f}"+("" if z!="U alone" else "  (information)"))
print("failures",bad); sys.exit(bad>0)
