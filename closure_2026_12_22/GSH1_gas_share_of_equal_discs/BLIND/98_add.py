import json
o=json.load(open('blind_result.json')); r=json.load(open('resolved_again.json'))
o['addendum_after_handback_2026_12_22']=dict(galaxy='AHCJ021623.5+320013 = UGC 1750',fault='isophotal g 21.95, r 24.45 against total light 15.05, 14.55; atlas match itself is right',belongs_in_fit=False,log_star_mass_used=4.13,log_star_mass_total_light=10.35,replaces='resolved',resolved=r,contested=False,lane_word_changes=False,
 own_width_rule_lean_without_it=dict(all=[-.0020,.0059],listed_ids=[-.0023,.0059]),
 main_sample=dict(discs_with_broken_light=27,of_them_beyond_1p5_dex=3,beyond_0p8_dex=256,beyond_0p8_with_broken_star_light=8,beta_all={'canonical':-.0729,'alt':-.0751},beta_without_broken_light={'canonical':-.0749,'alt':-.0771}))
json.dump(o,open('blind_result.json','w'),indent=1)
