import json
W="BLIND_FOLDER/work/"
L=lambda f: json.load(open(W+f))
m=L("res_main.json"); v=L("res_variants.json"); a=L("res_attack_a.json"); a.update(L("res_attack_b.json")); sd=L("res_seeds.json")
main=m["main"]; base=main["lane"]; opp={"FORECAST REPEATS":"FORECAST BREAKS","FORECAST BREAKS":"FORECAST REPEATS","NOT DECIDED":None}
ch={f:{k:r["lane"][f] for k,r in v.items() if r["lane"][f]!=base[f] and (not k.split()[0] in ("v7","v11","v12") or r["lane"][f]==opp[base[f]])} for f in ("canonical","alt")}
ch2={f:{k:r["lane"][f] for k,r in v.items() if r["lane"][f]!=base[f] and k not in ch[f]} for f in ("canonical","alt")}
out=dict(lane="APF1 blind second reader",n=main["n"],lane_word=base,fragile={f:bool(ch[f]) for f in ch},variants_that_change_the_word=ch,variants_different_but_not_counted=ch2,
 main_1000_made_up=main,main_60_made_up=m["main60"],variants=v,attacks=a,seed_and_gas_checks=sd,
 text_outputs={f:open(W+f).read().splitlines() for f in ("attack1.out","attack2.out","attack3.out","attack5.out","tiltsel.out")},
 funnel={"all":568,"not interacting":552,"tilt 40-80":384,"three rings":384,"one distance":383,"in atlas by position":189,"redshift":184,"g and r light":176},
 choices=["one ring step of linear taper beyond the last gas ring, flat inside the first","ordinary mass = stars + 1.33 x listed MHI; gas pull from the listed profile as it stands","selection on median tilt IncKin, error from the tilt of the last ring","atlas object without a redshift or with >600 km/s is not used","likelihood: Gaussian, shared scales marginalised with their priors, own scatter free and refitted for each forecast; A and B by generalised least squares; gap with A=B=0","made-up samples: catalogue values taken as truth, observed values scattered; own scatter = that fitted with A and B free; expected value and error = mean and sd of the made-up A and B","tilt from starlight with thickness 0.2","words from 1000 made-up samples, 60 also given"],
 adopts="nothing; information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
json.dump(out,open(W+"blind_result.json","w"),indent=1)
print(base,ch,ch2)
for k,g in main["gaps"].items(): print(k,round(g["gap"],1),g["word"],"P(halo true gives >=)",g["p_halo_ge"],"P(law true gives <=)",g["p_law_le"])
for k,r in a.items(): print(k,"|",r["n"],r["lane"],[round(r["forecasts"]["law_"+f]["zA"],1) for f in ("canonical","alt")],[round(r["forecasts"]["law_"+f]["zB"],1) for f in ("canonical","alt")])
