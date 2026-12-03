"""Check whether a color-selected sample changes the evolved lensing comparison."""
import json
from pathlib import Path
import sys

import numpy as np
from compare import EDGES, HERE, area_mean, load_data, matched, official, quadratic, table


def subset(lens,sums,t):
    mask = lens["typ"]==t
    ls = {k:v[mask] for k,v in lens.items()}
    ss = {k:sums[k][mask] for k in ("WG","WX","WW","NN")}
    ss["gbar_edges"] = sums["gbar_edges"]
    return ls,ss


def run(names):
    lens,sums = load_data()
    samples = [("all",lens,sums)]
    samples.extend((color,*subset(lens,sums,t)) for t,color in enumerate(["blue","red"]))
    release = official(lens)
    bins = np.digitize(lens["logM"],[8.5,10.3,10.6,10.8,11.])
    means = [np.log10(np.mean(10**lens['corrected'][bins==i])) for i in range(1,5)]
    output = dict(mean_log_corrected=means,snapshots={})
    print("snapshot compact_Msun Q_compact Q_blue Q_red M30_Msun Q_30 Q30_blue Q30_red")
    for name in names:
        snap = np.load(HERE.parent/name/"snapshots.npz")
        ind = [i for i,key in enumerate(snap["name"])
               if name=="repeat" or (name=="infall" and "_s-100_" in key and "_t2" in key)
               or (name in ("strict","capture") and "_s1_" in key and snap["z"][i]==.3)]
        models = table(snap["r"],snap["mex"][ind]+snap["mfield"][ind])
        matter = table(snap["r"],snap["mex"][ind])
        for j,i in enumerate(ind):
            key = str(snap["name"][i])
            compact = snap["compact"][i]
            if compact<=0:
                continue
            profile = dict(full=models[j],material=matter[j])
            cols = []
            release_model = area_mean(models[j],EDGES[3:-1],EDGES[4:])
            scores = [quadratic(v["data"]-release_model,v["cov"]) for v in release]
            outputs = dict(root=name,official_q_by_bin=scores)
            mass30 = np.interp(30.,snap["r"],snap["mb"][i])
            for label,mass in [("compact",compact),("inner30",mass30)]:
                corrected_bin = 1 + np.argmin(abs(np.array(means)-np.log10(mass)))
                outputs[label] = dict(mass=mass,corrected_bin=int(corrected_bin))
                cols.append(mass)
                for color,ls,ss in samples:
                    value = matched(ls,ss,np.log10(mass),snap["z"][i],profile,"central")
                    outputs[label][color] = value
                    cols.append(value.get("full",{}).get("q"))
            output["snapshots"][key] = outputs
            print(key,*(format(v,".5g") if v is not None else "NA" for v in cols))
    return output


if __name__=="__main__":
    results = run(sys.argv[2:])
    with Path(sys.argv[1]).open("x") as out:
        json.dump(results,out,default=lambda v:v.tolist(),allow_nan=False)
