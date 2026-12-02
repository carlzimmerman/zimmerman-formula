"""Measure distinct first contacts and sample ordering of the incoming exterior flow."""
import json
from math import pi
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

import gas
from arrival import AI, HERE, KD, MATCHED, L


def measure(prev,n,trace,zslow):
    shell=gas.solve_ivp
    agrid=np.linspace(AI,1.,721)
    qgoal=prev["exact_target_Msun"]/10**prev["log10_Mb"]
    s=json.loads(KD.read_text())["footings"]["canonical"]["setting"]
    cos=L.Cosmo(s["h"],s["omega_d"],s["omega_b"])
    radii=np.full((n,len(agrid)),np.nan)
    results=[]
    weight=1.12/n
    for i in range(n):
        q=(i+.5)*weight*qgoal
        X=(3*q*10**prev["log10_Mb"]/(4*pi*cos.nbar0))**(1/3)
        def monitor(*args,**kwargs):
            res=shell(*args,**kwargs,dense_output=True)
            keep=(agrid>=res.t[0])&(agrid<=res.t[-1])
            radii[i,keep]=agrid[keep]*res.sol(agrid[keep])[0]*X
            return res
        with patch.object(gas,"solve_ivp",monitor):
            row=trace(q,False,True)
        row.pop("terminal_gap")
        row["initial_rank_over_target"]=(i+.5)*weight
        results.append(row)
    counts={k:sum(r["status"]==k for r in results) for k in ("reached","outside","regularity guard")}
    slow_contacts=sum(r["status"]=="reached" and r["z"]<=zslow for r in results)
    gaps=np.diff(radii,axis=0)
    unordered=np.argwhere(gaps<=0)
    yet_inside=0
    for j,a in enumerate(agrid):
        missing=[i for i,r in enumerate(results) if r["status"]=="reached" and r["a"]<a]
        active=[i for i in range(n) if np.isfinite(radii[i,j])]
        if missing and active and max(missing)>min(active):
            yet_inside+=1
    return dict(n=n,label_weight_over_final_demand=weight,counts=counts,first_contact_mass_over_target=counts["reached"]*weight,
                slow_epoch_first_contact_mass_over_target=slow_contacts*weight,adjacent_exterior_inversions_at_sampled_times=len(unordered),
                min_sampled_exterior_spacing_kpc=float(np.nanmin(gaps)),
                time_samples_with_outer_contact_but_inner_rank_still_in_flight=yet_inside,first_contacts=results)


if __name__=="__main__":
    prev=next(r for r in json.loads((HERE/"run/result.json").read_text())
              if r["footing"]=="canonical" and r["log10_Mb"]==10.45)
    trace=gas.tracer(prev,"canonical",257)
    zslow=json.loads(MATCHED.read_text())["canonical_M10.45"]["z_slow_below"]
    output=dict(z_slow_below=zslow,runs=[measure(prev,n,trace,zslow) for n in (128,256)])
    Path(sys.argv[1]).write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")
