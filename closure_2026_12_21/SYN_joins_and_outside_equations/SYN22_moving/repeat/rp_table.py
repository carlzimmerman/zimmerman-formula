import json,glob,os,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); out=open(H+"/rp_D.out","w")
def say(*a): print(*a); print(*a,file=out)
P={}
for f in glob.glob(H+"/parts/*.json"): j=json.load(open(f)); P[j["ft"],j["case"]]=j
pu=lambda l,b:np.array([np.cos(np.radians(b))*np.cos(np.radians(l)),np.cos(np.radians(b))*np.sin(np.radians(l)),np.sin(np.radians(b))])
vec=lambda q:q[0]*pu(q[1],q[2])
for ft in ("can","alt"):
    g=lambda c,k:P[ft,c][k][0]; m=P[ft,"main"]; say(f"\n===== {ft} =====")
    for kd,nm in (("3d","whole velocity"),("sun","line of sight from the Sun"),("gc","line of sight from the centre")):
        parts={}
        for a,b,t in (("cloud+","cloud-","Clouds 25%"),("mw+","mw-","Milky Way 10%"),("v+","v-","speed 24")):
            if (ft,b) in P: parts[t]=abs(g(a,f"frozen_{kd}_40_120")-g(b,f"frozen_{kd}_40_120"))/2
        parts["star noise"]=m["star_noise"]; e=np.sqrt(sum(x*x for x in parts.values())); v=g("main",f"frozen_{kd}_40_120")
        say(f"{nm}: 40-120 kpc {m[f'frozen_{kd}_40_120']}, error {e:.2f} "+str({k:round(x,2) for k,x in parts.items()})+f"; z against 32+-4 {(32-v)/np.hypot(4,e):.2f}, against 24.0+-3.8 {(24-v)/np.hypot(3.8,e):.2f}")
        say("   bins "+"  ".join(f"{b}: {m[f'frozen_{kd}_{b}']}" for b in ("40_50","50_60","60_80","80_120","50_120"))); 
        if kd=="3d": E=e
    say(f"{'case':11s} far kpc, Myr      bound (l,b)            disc gained  40-120 whole (l,b)      sun    centre  wide start  z32   z24  | stars rms before, after; mass ratio")
    for c in ["main","cloud+","cloud-","mw+","mw-","v+","v-","lmc_only","stream","rcmass","beta05","turn2","half","bary","hot15","cold05","dens3","dens5","wide_cloud","hot","heavy","fine","null","control","control_c","control_n"]:
        if (ft,c) not in P or "settled_check_40_120" not in P[ft,c]: continue
        j=P[ft,c]; v=j["frozen_3d_40_120"]; s=j["settled_check_40_120"]
        say(f"{c:11s} {j['far'][0]:6.1f} {j['far'][1]:7.0f}{'*' if j['capped'] else ' '} {j['bound'][0]:6.2f} ({j['bound'][1]:.0f},{j['bound'][2]:.0f})  {j['disc_velocity_gained'][0]:6.2f}  {v[0]:6.2f}+-{j['star_noise']:.2f} ({v[1]:.0f},{v[2]:.0f})  {j['frozen_sun_40_120'][0]:6.2f} {j['frozen_gc_40_120'][0]:6.2f} {j['wide_3d_40_120'][0]:6.2f}  {(32-v[0])/np.hypot(4,E):5.2f} {(24-v[0])/np.hypot(3.8,E):5.2f} | {s[1]:.1f} {s[3]:.1f}; {s[2]/s[0]:.3f}")
    say("Other measurements against the same range (whole velocity, main):")
    for nm,mv,me,b in (("Yaaqib 40-50",23,7,"40_50"),("Yaaqib 50+",40,7,"50_120"),("Li 50-60",18.1,3.6,"50_60"),("Li 60-80",20,4.4,"60_80"),("Li 80-120",44,5.4,"80_120"),("Li 50-120",24,3.8,"50_120"),("Bystrom >50",34,10.6,"50_120"),("Chandra 100",37,9,"80_120"),("Brooks (provisional)",26.4,4.95,"40_120")):
        v=m[f"frozen_3d_{b}"][0]; w=m[f"frozen_sun_{b}"][0]; say(f"   {nm}: {mv}+-{me}, here {v} (sun {w}); z {(mv-v)/np.hypot(me,E):.2f} ({(mv-w)/np.hypot(me,E):.2f})")
    S={"PP21":(32,56,-34),"Yaaqib":(40,38,-37),"Chandra":(37,-80,-59),"Bystrom":(34,-72.7,-52.9),"Li":(24,-34.8,-37.8)}; W=np.array([vec(q) for q in S.values()]); mu=W.mean(0); C=np.cov(W.T); f=vec(m["frozen_3d_40_120"]); d=mu-f
    say(f"   five surveys as vectors: mean {mu.round(1)}, scatter {np.sqrt(np.diag(C)).round(1)}; here {f.round(1)}; toward b=-90 only: {(-mu[2]):.1f} scatter {np.sqrt(C[2,2]):.1f} vs {-f[2]:.1f}: z {(-mu[2]+f[2])/np.hypot(np.sqrt(C[2,2]),E):.2f} with the scatter as the error of one survey")
    u=pu(56,-34); say(f"   forecast along the published direction (56,-34): {f@u:.1f}; angle {np.degrees(np.arccos(f@u/np.linalg.norm(f))):.0f} deg; angle to Li {np.degrees(np.arccos(f@pu(-34.8,-37.8)/np.linalg.norm(f))):.0f}, Chandra {np.degrees(np.arccos(f@pu(-80,-59)/np.linalg.norm(f))):.0f}")
