"""made-up galaxies obeying each forecast, on the real inputs; no real speed is used (own scatter 0.05 assumed)"""
from sample import *
s=build(); n=len(s.r); print("n",n); rng=np.random.default_rng(11)
KS=dict(lawc=("law",A0["canonical"]),lawa=("law",A0["alt"]),counted=("counted",),tuned=("tuned",))
print("noise-free: ",end="")
for a,k in KS.items():
    o=S();o.__dict__.update(s.__dict__); o.V=10**forecast(k,s)[0]; y=ingredients(k,o)[0]; print(a,abs(y).max(),end="  ")
print()
lm=np.log10(s.Ms+s.Mg); print("mass pct",np.percentile(lm,[0,5,25,50,75,95,100])); print("gas frac",np.percentile(s.Mg/(s.Ms+s.Mg),[5,50,95]))
print("Mprof/Mg",np.percentile(s.Mprof/s.Mg,[0,5,25,50,75,95,100])); print("sD",np.percentile(s.sD,[5,50,95])); print("r/Rd",np.percentile(s.r/s.Rd,[5,50,95]))
print("eV",np.percentile(s.eV,[5,50,95]),"accel log", np.percentile(np.log10((s.ug+s.us)/s.r/a0_kms(9.36e-11)),[5,50,95]))
for t in KS:
    R={g:[] for g in KS}
    for i in range(60):
        o=fake(KS[t],s,0.05,rng)
        for g in KS: f=grade(KS[g],o); R[g].append((f["A"],f["B"],f["eA"],f["eB"],f["s"],f["L0"]))
    R={g:np.array(v) for g,v in R.items()}
    print("truth",t)
    for g in KS: print("   graded %-8s A %+.3f sd %.3f (listed %.3f)  B %+.3f sd %.3f (listed %.3f) s %.3f"%(g,R[g][:,0].mean(),R[g][:,0].std(),R[g][:,2].mean(),R[g][:,1].mean(),R[g][:,1].std(),R[g][:,3].mean(),R[g][:,4].mean()))
    for l in ("lawc","lawa"):
        for h in ("counted","tuned"): gp=R[h][:,5]-R[l][:,5]; print("   gap %s-%s: %.1f  [%.1f %.1f]"%(h,l,gp.mean(),*np.percentile(gp,[2.5,97.5])))
