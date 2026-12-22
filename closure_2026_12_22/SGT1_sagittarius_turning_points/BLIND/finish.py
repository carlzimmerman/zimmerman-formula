import sys; sys.argv=["x"]
from fit2 import *
f=WORK+"blind_result.json"; o=json.load(open(f)); D=DATA["mine"][0]; E=[math.hypot(a,b) for a,b in zip(DATA["mine"][1],ACC)]
w=lambda c: "PASSES" if pval(c)>=0.05 else "LEANS AGAINST" if pval(c)>=0.0027 else "FAILS"
def P(fj):
    pp=json.load(open(WORK+fj))['params']; return [pp[k] for k in ("d","vr","pma","pmd","vsun")]
for k,v in o["direct_sum"].items():
    r=json.load(open(WORK+k)); fj=k[3:].rsplit('_',1)[0]+".json"; p=P(fj); c=chi2(np.array(r['rep']['gc']),p,D,E); v.update(chi2=round(c,2),p=round(pval(c),3),word=w(c),half20=r['rep']['half20'],sky_way_cut_at_185=r['rep']['sky185'])
r=json.load(open(WORK+"direct_fit_B_canonical_main_mine_1_1_21.json"))['now']; c=chi2(np.array(r['gc']),P("fit_B_canonical_main_mine_1.json"),D,E); o["direct_sum"]["canonical_main_no_start_correction_seed21"]=dict(numbers=r['gc'],miss_kpc=r['miss'],miss_kms=r['missv'],bound_now=r['bound'],chi2=round(c,2),word=w(c))
o["shape_light_dwarf_direct"]=json.load(open(WORK+"shape_light.json")); k=o["shape_light_dwarf_direct"]; 
o["sky_way_minus_centre_way"]={}
for F_ in ("B_canonical","B_alt"):
    A=np.load(WORK+"skyfit_%s_main_mine_1.npy"%F_); q=np.isfinite(A[:,13])&np.isfinite(A[:,19])&(A[:,14]<30); d=A[q,11:14]-A[q,17:20]; o["sky_way_minus_centre_way"][F_]=dict(median=np.round(np.median(d,0),1).tolist(),p16_84=np.round(np.percentile(d,[16,84],axis=0),1).tolist(),n=int(q.sum()))
o["remnant_today_heavy_best"]=dict(canonical=dict(bound=3.67e9,sigma_los_within_1kpc=38.7),note="shell program, one draw; the real dwarf (from memory, not looked up): about 4e8 Msun and 11-15 km/s")
o["known_answers"]=dict(energy_drift_6Gyr=6.3e-5,point_mass_apo_to_apo_deg=359.989,flat_curve_apo_to_apo_deg=[240.6186,240.6188],dwarf_alone_dE_over_E=dict(shells=6e-4,direct=0.0))
o["set_aside"]=["direct_fit_B_canonical_main_mine_1_1_1/2, direct_fit_B_alt_main_mine_1_1_1/2: my first start correction mixed a time shift with an orbit shift and put the dwarf on a wrong orbit; redone with direct2.py (d2_ files)"]
o["not_done"]=["second light-dwarf direct run for alt","direct sum for the rival NFW2 and for the best streams of the sky-way fits","rival against the other readings of the sky","variants v5, v6b, v7, v8, mutations, KA1 and KA3 (not asked)"]
json.dump(o,open(f,"w"),indent=1); print(o["direct_sum"].keys())
for k,v in o["direct_sum"].items(): print(k,v['numbers'],v['chi2'],v['word'],v.get('half20'),v.get('sky_way_cut_at_185'))
