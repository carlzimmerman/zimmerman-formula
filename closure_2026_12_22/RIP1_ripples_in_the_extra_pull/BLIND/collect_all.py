import json,glob,os,numpy as np
L=lambda f:json.load(open(f)) if os.path.exists(f) else None
R=dict(lane="RIP1 blind second reader",saw_first_run_numbers=False,note_silent_choices=[
 "used points: r >= 0.5 Rdisk (gives 144 galaxies, 2766 points)","shared noise: exponential in the distance in ln r, sizes and length fitted, length capped at 5 (it runs to the cap; at 50 same t); Matern 3/2 shape rerun because it fits 357 better in -2lnL",
 "star and gas masses: linear response, normal priors, one star mass for disc and bulge; own scale of each galaxy: Student t 7 by numerical integration, acts on all noise but not on the mass priors",
 "error of t: sandwich over galaxies with q and the noise numbers free","v4: cubic both for the free curve and the smooth cloud (v4b: free curve only)",
 "says most for t>0: largest gain in -2lnL from t=0 to best","K1: donor ripples placed by fraction of the ln r range, noise held","moved rule unseen: a variant contradicts if its word is on the other side"])
for f in ("canonical","alt"):
    a=L("real_%s.json"%f); R[f]=dict(main=a["main"],lead_law_over_cloud_m2lnL=a["lead_law_over_cloud_m2lnL"],q_at_t1=a["q_at_t1"],q_at_t0=a["q_at_t0"],t0_worse_than_best=a["m2lnL_t0_minus_best"],t1_worse_than_best=a["m2lnL_t1_minus_best"],
        variants={k:v for k,v in a.items() if k.startswith("v")},say_most_for=a["say_most_for"],say_most_against=a["say_most_against"],influence=a["top_influence"],K1=L("k1_%s.json"%f),same_with_matern_noise=L("real_m32_%s.json"%f))
R["mocks_by_design"]=L("mock_summary_canonical.json")
m={}
for kn in ("exp","m32"):
    o=[r for g in sorted(glob.glob("mock2_%s_*.json"%kn)) for r in json.load(open(g))]; ob={"exp":.338,"m32":.42}[kn]
    for t in (1.,0.):
        a=np.array([r["tf"] for r in o if r["t"]==t]); w=[r["word"] for r in o if r["t"]==t]
        m["%s_truth%d"%(kn,t)]=dict(n=len(a),median=float(np.median(a)),p16_84=[float(v) for v in np.quantile(a,[.16,.84])],share_below_observed=float((a<ob).mean()),words={k:w.count(k) for k in set(w)})
R["mocks_with_the_real_noise"]=m
R["attack_noise_models"]={**L("noise_a.json"),**L("noise_b.json")}
for p in ("drop","points","ref","split"): R["attack_"+p]=L("att1_%s_canonical.json"%p)
for p in ("read","split","halo","stream"):
    for k in ("exp","m32"): R["attack3_%s_%s"%(p,k)]=L("att3_%s_%s_canonical.json"%(p,k))
R["attack4_own_dampings_mocks"]={k:L("att4_%s.json"%k) for k in ("exp","m32")}
R["attack3_split_exp_alt"]=L("att3_split_exp_alt.json")
json.dump(R,open("blind_result.json","w"),indent=1,default=float); print(json.dumps(m,indent=0)); print(json.dumps({f:R[f]["K1"] for f in ("canonical","alt")}))
print({k:(round(v["t"],2),round(v["q"],2)) for k,v in R["attack3_read_m32"].items()})
for f in ("canonical","alt"): print(f,[ (k,v["word"]) for k,v in R[f]["variants"].items() if v["word"]!="NOT DECIDED"])
