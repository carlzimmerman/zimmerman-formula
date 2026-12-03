"""Same-redshift lensing with physical annuli extending to 3 Mpc."""
import json
from pathlib import Path
import sys

import numpy as np
from compare import DATA, EDGES, HERE, SLS1, SI_TO_ESD, area_mean, official, quadratic, table

source = np.load(HERE/"stage/stacks.npz")
ids = source["index"]
stage = source["sums"].astype(float)
lens = dict(np.load(DATA/"lr_lenses.npz"))
patch = np.load(DATA/"cfg96_stack.npz")["patch"][ids]
free = np.isin(ids,np.load(SLS1/"sls1_nb.npz")["I"])
typ = lens["typ"][ids]
mass = np.log10(lens["Mgal"][ids])
corrected = mass+.095+.15*typ
release = official(lens)
assert np.all(abs(lens["z"][ids]-.30)<=.05)

def observe(use):
    p = patch[use]
    v = stage[use].transpose(1,2,0)
    def collect(q):
        return np.stack([np.bincount(p,weights=a,minlength=50) for a in q],axis=1)
    w = collect(v[2])
    if (w>0).sum(0).min()<2:
        return None
    den = w.sum(0)
    def summary(q):
        cells = collect(q)*SI_TO_ESD
        total = cells.sum(0)
        leave = (total-cells)/(den-w)
        r = leave-leave.mean(0)
        return total/den, .98 * (r.T @ r)
    y,C = summary(v[0])
    b,B = summary(v[1])
    return dict(n=len(p),data=y,cov=C,cross=b,cross_err=np.sqrt(B.diagonal()),
                cross_q=quadratic(b,B),red_fraction=np.mean(typ[use]))

def score(y,C,p):
    delta = y-p
    return dict(full=quadratic(delta,C),inner=quadratic(delta[:4],C[:4,:4]),
                outer=quadratic(delta[-3:],C[-3:,-3:]),
                last_z=delta[-1]/np.sqrt(C[-1,-1]))

def run(suites):
    output = dict(stacks={},snapshots={},release_check=[])
    bins = np.digitize(lens["logM"][ids],[8.5,10.3,10.6,10.8,11.])
    for i,p in enumerate(release):
        x = observe(bins==i+1)
        w = np.linalg.solve(p["cov"],p["data"])
        x["relative_amplitude"] = x["data"] @ w/(p["data"] @ w)
        output["release_check"].append(x)
    print("name matched_N Q12 Qinner Qouter z_last crossQ Q30 field_off_Q12")
    for suite in suites:
        snap = np.load(HERE.parent/suite/"snapshots.npz")
        select = [i for i,k in enumerate(snap["name"]) if snap["z"][i]==.30 and
                  (suite!="infall" or ("_t2" in k and "_s-100_" in k))]
        r = snap["r"]
        m = snap["mex"][select]
        full = m + snap["mfield"][select]
        cut = r<=4500.
        profiles = dict(material=table(r,m),full=table(r,full),short=table(r[cut],full[:,cut]))
        for j,i in enumerate(select):
            key = str(snap["name"][i])
            pred = {label:area_mean(v[j],EDGES[3:-1],EDGES[4:]) for label,v in profiles.items()}
            m30 = np.interp(30.,r,snap["mb"][i])
            compact = snap["compact"][i]
            families = {}
            rows = dict(compact=compact,m30=m30,prediction=pred,cases=families,
                        official_q=[score(p["data"],p["cov"],pred["full"]) for p in release])
            output["snapshots"][key] = rows
            for mode in ["central","catalog","blue","red","host_free","m30","m30_blue"]:
                low = m30 if mode.startswith("m30") else compact
                lm = mass if mode=="catalog" else corrected
                use = abs(lm-np.log10(low))<=.05
                if mode.endswith("blue"):
                    use &= typ==0
                elif mode=="red":
                    use &= typ==1
                elif mode=="host_free":
                    use &= free
                tag = f"{mode}/{low:.15g}"
                if tag not in output["stacks"]:
                    output["stacks"][tag] = observe(use)
                st = output["stacks"][tag]
                if st is None:
                    continue
                sc = {k:score(st["data"],st["cov"],p) for k,p in pred.items()}
                families[mode] = dict(stack=tag,scores=sc)
            if "central" in families and "m30" in families:
                case = families["central"]
                st = output["stacks"][case["stack"]]
                values = list(case["scores"]["full"].values())
                values += [st["cross_q"],families["m30"]["scores"]["full"]["full"],
                           case["scores"]["material"]["full"]]
                print(key,st["n"],*(format(x,".4g") if x is not None else "NA" for x in values))
    return output

if __name__=="__main__":
    report = run(sys.argv[2:])
    with Path(sys.argv[1]).open("x") as out:
        json.dump(report,out,default=lambda x:x.tolist(),allow_nan=False)
