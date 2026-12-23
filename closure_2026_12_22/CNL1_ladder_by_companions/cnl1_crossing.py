#!/usr/bin/env python3
"""CNL1 after the words, NOT frozen: the speed the law gives on the matter each rung is seen to hold, beside the virial speed (10 G M H)^(1/3) of the simulated halos of that rung. python3 -B cnl1_crossing.py -> cnl1_crossing.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
import json,math
import os; HC = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HC, "..", "..", "")
W=json.load(open(D+"closure_2026_12_22/CNL1_ladder_by_companions/cnl1_words.json")); G=6.674e-11; MS=1.98847e30; H=67.4*math.sqrt(.3153*1.12**3+.6847)/3.0857e19
for foot,a0 in (("canonical",9.3603e-11),("alt",1.1312e-10)):
    for i in (1,2):
        h=json.load(open(D+f"_external_data/cnl1/world_{i}_cat_halos.json")); s=json.load(open(D+"_external_data/cnl1/sky.json"))["cat"][str(i)]; g=W[f"{foot} cat"]["g"][str(i)]
        for n,HH in zip(g["n"],g["H"]):
            M=10**h[n]["M"]; mb=HH*10**s[n]["lm"]; print(foot,i,n,"held %.2e halo %.2e ratio %.0f"%(mb,M,M/mb),"law speed %.0f virial speed %.0f"%((G*mb*MS*a0)**.25/1e3,(10*G*M*MS*H)**(1/3)/1e3),"seen share of cosmic %.2f"%(mb*6.41/M))
