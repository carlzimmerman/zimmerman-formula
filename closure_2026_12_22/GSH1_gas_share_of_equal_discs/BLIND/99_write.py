import json,pickle
R=pickle.load(open('main.pkl','rb')); V=json.load(open('variants.json')); V.update(json.load(open('variants_x16.json'))); K=json.load(open('skies.json'))
f=lambda x:round(float(x),4)
main={}
for (ft,mo),r in R.items():
    d={k:(f(v) if k!='sy' and k!='word' else v) for k,v in r.items() if k!='sy'}; d['parts']={k:f(v) for k,v in r['sy'].items()}
    if mo!='law':
        g=r['z']**2-R[ft,'law']['z']**2; d['z2_minus_law']=f(g); d['beside_law']='NEARER THAN THE LAW' if g<-9 else 'FARTHER' if g>9 else 'LEVEL'
    main.setdefault(ft,{})[mo]=d
for ft in main:
    zl=K['law %s, same discs'%ft][2]
    for s in('simba','universemachine'):
        b,e,z=K[s]; g=z*z-zl*zl; main[ft][s+' (above 10^9.5)']=dict(beta=f(b),err=f(e),z=f(z),word='HOLDS' if abs(z)<=2 else 'STRAINED' if abs(z)<=3 else 'BREAKS',z2_minus_law=f(g),beside_law='NEARER THAN THE LAW' if g<-9 else 'FARTHER' if g>9 else 'LEVEL')
    for k in main[ft]: print(ft,k,{a:b for a,b in main[ft][k].items() if a!='parts'})
out=dict(lane='GSH1 blind repeat',n_discs=8564,information_only=True,lane_word={ft:'GAS SHARE MATTERS, THE LAW BREAKS [FRAGILE]' for ft in main},models=main,
 median_miss_thirds={'canonical':[-.0119,-.0351,-.0674],'alt':[-.0289,-.0530,-.0857],'mean_x':[-.324,.052,.358]},
 resolved=dict(n=190,n_sparc=115,n_apertif=75,canonical=dict(beta=-.008,chance=.026,err=.031),alt=dict(beta=-.010,chance=.026,err=.031),joint_errors_from_new_sample=1.7,contested=False,wider_tilts=dict(n=291,canonical=[-.032,.024],alt=[-.034,.024]),sparc_only=[-.033,.021],apertif77_only=[.012,.040]),
 variants={k:{ft:dict(beta=f(o[0]),chance=f(o[1]),err=f(o[2]),z=f(o[3]),word=o[4]) for ft,o in v.items()} for k,v in V.items()},
 planted={'0':-.0001,'-0.1':-.0985,'0 with true star error 0.20 and 0.12 allowed':.0200,'-0.1 likewise':-.0712,'0 without allowance':.0094,'0 with hydrogen selection':.0020},
 attack=dict(own_width_rule_lean=dict(gas_tilt_all=[-.0042,.0044],used_list=[-.0023,.0063],atlas_tilt=[-.0150,.0098],tilts_agree_atlas=[-.0217,.0076],beta_with_own_rule={'canonical':-.0528,'alt':-.0550}),
  distance=dict(miss_per_factor_ten=-.073,beta_own_level_per_distance_step={'canonical':-.0516,'alt':-.0537},alfalfa_same=-.0764,alfalfa_plain=-.0813),
  star_scale_all=dict(zero_needs_dex=.52,holds_needs_dex=.19),star_mass_tilt_with_gas_share=dict(zero_needs=-.42,holds_needs=-.13,below_three_needs=-.02,taylor_minus_ours_alfalfa=-.082,mcgaugh_minus_ours_alfalfa=.014),beta_with_tilt_minus_0_08={'canonical':-.0544,'alt':-.0566},
  all_three={'canonical':-.0124,'alt':-.0145},molecular={'x1':-.0680,'x1 following atomic gas':-.0729,'x2':-.0635,'x3':-.0594,'x5':-.0524,'x10':-.0367,'x1 opposite to atomic gas':-.0491},
  helium_1p40=-.0760,widths_over_1pz=-.0788,k_corrected_light=-.0749,outliers_in_gas_share_cut=-.0854,beta_by_colour={'below 0.5':-.0710,'0.5-0.7':-.0500,'above 0.7':-.0117},beta_by_star_density_thirds=[-.0848,-.0562,-.0271]))
json.dump(out,open('blind_result.json','w'),indent=1)
