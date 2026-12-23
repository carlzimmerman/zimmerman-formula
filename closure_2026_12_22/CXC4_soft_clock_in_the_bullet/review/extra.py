"""review: small remaining counts. Run from the repository root, after check.py's formulas."""
import json,glob,math,numpy as np,os
B="_external_data/cxc4/";D={}
for f in glob.glob(B+"cases/*.json")+glob.glob(B+"wide/cases/*.json"): o=json.load(open(f));D[o["name"]]=o
print("mass kept worse than 0.4 per cent:",sorted({n for n,o in D.items() for r in o["reads"] if abs(r["kept"]-1)>.004}))
print("theta 0.8 or 0.95 cases:",sorted(n for n in D if "th0.8" in n or "th0.95" in n))
print("head on cases:",sorted(n for n in D if "_b0" in n))
for n,o in D.items():
  for r in o["reads"]:
    z=r["score"]["main"]
    if z and z["word"]=="WINDOW" and o["set"]["kind"]=="soft" and (r["maps"]["50"]["npeaks"]!=2 or r["npeaks_gas"]!=2): print("WINDOW without two lens and two gas peaks:",n,r["v"],r["maps"]["50"]["npeaks"],r["npeaks_gas"])
p=sorted((r["v_pass"],n) for n,o in D.items() for r in o["reads"] if o["set"]["kind"]=="soft");print("slowest passages",p[:4])
print("edges by theta:",{(mu,ft):[(t,round(float(np.load(B+f"halo_mu{mu}_th{t}_{ft}_0_g0.17_m1.npz")["R"]),3)) for t in(.25,.4,.5,.8,.95) if os.path.exists(B+f"halo_mu{mu}_th{t}_{ft}_0_g0.17_m1.npz")] for mu in(5,6.3) for ft in("canonical","alt")})
print("redshift factor at 0.14, 0.16, 0.18:",[round((1.296/(1+z))**1.5,3) for z in(.14,.16,.18)])
G=.430091;a0=2.888307771
ex=lambda m,r:np.sqrt((G*m/r**2)**2/4+G*m/r**2*a0)-G*m/r**2/2
z=[np.load(B+f"halo_mu8_th0.5_canonical_{i}_g0.17_m1.npz") for i in(0,1)];b=[float(x["Mg"]) for x in z];M=sum(float(x["Mc"]+x["Mg"]) for x in z);r=np.geomspace(2.0224,10,20001)
f=lambda e:1e3*math.sqrt(2*G*M*(1/r[0]-.1)+float(((e[1:]+e[:-1])*np.diff(r)).sum()))
print("fall at 8 per Mpc canonical: twice the gas as one point %.0f, the two pulls summed %.0f; ratio of pulls at 2 and 10 Mpc %.4f %.4f"%(f(ex(2*sum(b),r)),f(ex(b[0],r)+ex(b[1],r)),*[(ex(b[0],q)+ex(b[1],q))/ex(2*sum(b),q) for q in(2.02,10.)]))
j=[json.loads(l) for l in open("closure_2026_12_22/CXC4B_blind_soft_clock/runs.jsonl")]
print("blind, plain rows only, readings by setting (offset, word, chi2):");S={}
for q in j+[json.loads(l) for l in open("closure_2026_12_22/CXC4B_blind_soft_clock/runs_side.jsonl")]:
  if q.get("scene") and q["counts"] and q["mode"]=="soft" and (q["gas"],q["lens"],q["res"],q["dx"],q["mg"])==(.17,1.,1.,.032,1.5): S.setdefault((q["ft"],q["th"],q["mu"],"side" if q.get("side") else "above"),[]).append((q["b"],q["read"]["map50"]["word"],round(q["read"]["map50"]["chi2"],1),round(q["read"]["map50"].get("mass",-1),1)))
for k in sorted(S): print("  ",k,S[k])
