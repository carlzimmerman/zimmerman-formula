import json,os
r=lambda f:json.load(open(f)) if os.path.exists(f) else None
o=dict(lane='DSC1 blind second reading',date='2026-12-22',note='independent program; nothing of the first run opened. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing',
 samples=dict(S=115,P=75,A=18,speed_picked_v3=12,P_v1=176,P_v10=106,note='v3 has 12 galaxies, not the 13 of the criteria, once UGC02885 (already in S) is left out; NGC5533 is also in S'),
 choices=dict(halo_mean='arithmetic mean of M200 at given star mass',tilt_error='5 deg on S and P, 4 on A',behroozi='published virial mass used as M200c, not converted',ladders=40,L='least over shared scales and own scatters, priors included',cf4_scale_v11='74.6/67.4'),
 frozen=r('base.json'),variants_frozen=r('variants_frozen.json'),
 broken_light=dict(galaxy='UGC1750 = AHCJ021623.5+320013',row_g=21.95,row_r=24.45,tractor_g=15.05,tractor_r=14.55,log_star_mass_used=4.13,log_star_mass_repaired=10.35),
 variants_without_UGC1750=r('variants_clean.json'),by_rung=r('decomp.json'),attack_errors_scatter=r('attack1.json'),attack_halo_freedom=r('attack2_canonical.json'),attack_robust_mass_a0_sparc=r('attack3.json'),attack_trends_radius_giants=r('attack4.json'),attack_fair_words=r('attack5.json'),both_readings_of_mean_halo_mass=r('readings.json'),attack_power_law_halo=r('attack6.json'),
 lane_word={'canonical':'LAW LEADS, FRAGILE (v8)','alt':'LAW LEADS, FRAGILE (v8)'},
 lane_word_without_UGC1750={'canonical':'LAW LEADS, FRAGILE (v1, v8)','alt':'LAW LEADS, FRAGILE (v1, v8)'},after_the_fact='UGC1750 was dropped after its miss was seen; all attacks were tried after the frozen run')
json.dump(o,open('blind_result.json','w'),indent=1); print('missing',[k for k,v in o.items() if v is None], os.path.getsize('blind_result.json'))
