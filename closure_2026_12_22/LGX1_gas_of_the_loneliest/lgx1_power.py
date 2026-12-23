#!/usr/bin/env python3
"""LGX1 step 2: counts and power, no photon of a host is read. Empty places play the hosts, with gas planted on top. python3 -W ignore -B lgx1_power.py -> lgx1_power.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from lgx1_core import *; O = []
def P(s=""): print(s, flush=True); O.append(s)
if __name__ == "__main__":
    P(__doc__.split("python3")[0]); d = Data(); NB_ = [f"{a:.1f}-{b:.1f}" for a, b in zip(EB4[:-1], EB4[1:])]; bb = bins_(d)
    for nm, g in (("loneliest", d.lone), ("with company", d.comp_)): P(f"{nm}: usable hosts per bin of log star mass {', '.join(NB_)}: " + ", ".join(f"{(g & d.good & b).sum():,}" for b in bb) + f"; together {(g & d.good).sum():,}; median redshift {np.median(d.z[g & d.good]):.3f}")
    w = matchw(d, d.lone, d.comp_); P(f"loneliest kept when matched to company in star mass and redshift: {((w > 0) & d.lone & d.good).sum():,}; company hosts used {((w > 0) & d.comp_ & d.good).sum():,}, worth {w[d.comp_ & d.good].sum() ** 2 / (w[d.comp_ & d.good] ** 2).sum():.0f} equal ones")
    e2, _ = model(d); sg = d.T[:, :IN, None] / d.NP[:, :IN, None]; n9 = (e2 * .81 * sg).sum((1, 2)); bg = (d.bE[:, None, :] * d.T[:, :IN, None]).sum((1, 2)); P("photons per host inside 300 kpc, per bin: background " + ", ".join(f"{bg[d.lone & d.good & b].mean():.1f}" for b in bb) + "; gas of 0.9 star masses " + ", ".join(f"{n9[d.lone & d.good & b].mean():.3f}" for b in bb))
    for lab, kw in (("two parts (gas, central point), two colours", {}), ("all light to gas, two colours", dict(point_=False)), ("two parts, one ring set 60 to 300 kpc", dict(rings=range(2, IN))), ("two parts, law zero from own ring", dict(zero="own"))):
        P(f"\n{lab}")
        for f in (0., .2, .9):
            R = []; al = []
            for v in range(0, 30, 2):
                p = d.play(v); m = measure(p, d.lone, add=plant(p, f, 1., v), **kw); R.append([m["all"]["a"], m["all"]["ej"], m["all"]["epoisson"]] + [x["a"] for x in m["bin"]] + [x["ej"] for x in m["bin"]]); al.append(add_bright(m))
            R, al = np.array(R), np.array(al); P(f"   planted {f}: gas squared {R[:, 0].mean():+.3f}, scatter between skies {R[:, 0].std(ddof=1):.3f}, quoted {np.median(R[:, 1]):.3f} (tiles left out), {np.median(R[:, 2]):.3f} (counting only); per bin {np.round(R[:, 3:7].mean(0), 2).tolist()} +- {np.round(R[:, 3:7].std(0, ddof=1), 2).tolist()}; f with bright places {np.median(al[:, 0]):.2f}, 2-sigma ends {np.median(al[:, 1]):.2f} to {np.median(al[:, 2]):.2f}")
    open(os.path.join(HERE, "lgx1_power.out"), "w").write("\n".join(O) + "\n")
