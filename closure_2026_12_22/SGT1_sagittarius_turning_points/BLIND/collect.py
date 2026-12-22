import json,glob,os
W="work/"
def J(f): return json.load(open(W+f)) if os.path.exists(W+f) else None
def short(r):
    if r is None: return None
    return dict(chi2=round(r['chi2'],2),p=round(r['p'],4),word=r['word'],r_L=round(r['numbers'][0],1),r_T=round(r['numbers'][1],1),psi=round(r['numbers'][2],1),draw_sd=[round(x,1) for x in r['draw_sd']],dwarf_mass_Msun=float('%.3g'%10**r['params']['lgM']),dwarf_size_kpc=round(r['params']['a'],2),age_Gyr=round(r['params']['T'],2),cloud_mass_Msun=float('%.3g'%(r['params']['ML']*1e11)),other={k:round(v,3) for k,v in r['params'].items() if k not in('lgM','a','T','ML')},distance_scale=round(r['scale'],3) if 'scale' in r else None,streams=r['streams'],terms_rL_rT_psi_d_s_vr_pma_pmd_vsun=r.get('terms'),**({'M_in_5kpc_today':float('%.3g'%r['M5'])} if 'M5' in r else {}),**({'sigma_los_today':round(r['sig'],1)} if 'sig' in r else {}))
out=dict(lane="SGT1 blind repeat",written_by="blind agent, own programs, no number of the first run seen",
 sky=dict(r_L=47.38,r_T=101.13,psi=106.96,bootstrap_sd=[0.15,0.80,2.69],bootstrap_psi_16_50_84=[100.8,103.9,106.7],resamplings=1000,resamplings_without_a_trailing_top=336,psi_if_bins_start_1_to_4_deg_later=[99.1,99.9],psi_if_4_star_edge_bin_is_used=[94.0,95.6],r_T_other_bins=[98.7,100.1],scale_error="3 per cent of r, shared",program_accuracy=[1.5,5.5,3.0],differs_from_published="psi by 8 deg (Hernitschek converted 99.0) and 14 deg (Belokurov 93.2): over the 6 deg line; explained by the survey edge at longitude 185 and the place of the bin edges"),
 fits_frozen_measure={}, same_measure_as_sky={}, remnant_as_light_as_today={}, start_mass_max_1e9={}, other_readings_of_the_sky={}, direct_sum={}, shape=J("shape.json"))
for F in ("B_canonical","B_alt","NFW2"):
    d={}
    for v in ("main","v1","v2"):
        r=J("fit_%s_%s_mine_1.json"%(F,v)); d[v]=short(r)
    out["fits_frozen_measure"][F]=d; out["same_measure_as_sky"][F]=short(J("fit4_%s_main_mine_1.json"%F)); out["remnant_as_light_as_today"][F]=short(J("fit3_%s_today_mine_1.json"%F)); out["start_mass_max_1e9"][F]=short(J("fit_%s_m1e9_mine_1.json"%F)); a=J("alts_%s.json"%F); out["other_readings_of_the_sky"][F]={k:dict(chi2=round(x['chi2'],2),p=round(x['p'],3),word=x['word'],numbers=[round(y,1) for y in x['numbers']],data=x['data']) for k,x in a.items()} if a else None
for f in sorted(glob.glob(W+"d2_*.json")):
    r=json.load(open(f)); out["direct_sum"][os.path.basename(f)]=dict(numbers=[round(x,1) for x in r['rep']['gc']],median=[round(x,1) for x in r['rep']['median']],sky_way=[round(x,1) for x in r['rep']['sky']],miss_kpc=round(r['miss'],1),miss_kms=round(r['missv'],1),at_Myr=r['t'],bound_now=float('%.3g'%r['bound']),stars_per_bin_leading=dict(zip([int(x) for x in r['rep']['binsL'][0]],r['rep']['binsL'][3])),stars_per_bin_trailing=dict(zip([int(x) for x in r['rep']['binsT'][0]],r['rep']['binsT'][3])),arms_minus_sky_kpc=r['arms'])
json.dump(out,open(W+"blind_result.json","w"),indent=1)
for k in ("fits_frozen_measure","same_measure_as_sky","remnant_as_light_as_today","start_mass_max_1e9"):
    print("##",k)
    for F,v in out[k].items():
        for n,r in (v.items() if k=="fits_frozen_measure" else [("",v)]): print("  ",F,n,None if r is None else (r['chi2'],r['p'],r['word'],(r['r_L'],r['r_T'],r['psi']),"M %.2g a %.2f T %.2f ML %.2g"%(r['dwarf_mass_Msun'],r['dwarf_size_kpc'],r['age_Gyr'],r['cloud_mass_Msun']),r.get('M_in_5kpc_today'),r.get('sigma_los_today'),{a:b for a,b in r['other'].items() if a in('lgM200','c','d')}))
print("## other readings"); [print("  ",F,k,x) for F,v in out["other_readings_of_the_sky"].items() if v for k,x in v.items()]
