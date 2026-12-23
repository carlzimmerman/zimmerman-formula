#!/usr/bin/env python3
"""CNL1 step 5: the two worlds, measured as the sky will be: ordinary halos (UniverseMachine as it is) and the law planted. Both arms: fresh faint companions, and the catalogue's own companions with the one whose speed is used left out of the count. python3 -W ignore -B cnl1_worlds.py <class> <arm> <world: halos | canonical | alt> <gas for six cells> -> _external_data/cnl1/world_<class>_<arm>_<world>.json. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
from cnl1_plant import *
if __name__ == "__main__":
    i, arm, wd = int(sys.argv[1]), sys.argv[2], sys.argv[3]; gas = [float(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else [.5, 1.2, 1.2, 2., 2.5, 3.]; S = boxset(i, arm=arm) if wd == "halos" else plantset(i, wd, gas, arm=arm); o = ladder(S, foot=FT if wd == "halos" else (wd,), nb=12)
    if "npf" in S: print(f"{wd} class {i} {arm}: profile of bound companions {S[chr(110) + chr(112) + chr(102)]}", flush=True)
    for n, r in o.items(): print(f"{wd} class {i} {arm} {n}: pairs {r['pairs']}, width {r['kms']:.0f}, need " + " / ".join(f"{np.exp(x):.2f}" for x in r["q"].values()) + f" (+- {r['eq']:.2f})" + (f", held {r['held']:.2f}, ratio {np.exp(list(r['q'].values())[0]) / r['held']:.2f}, bound {r['sat']:.2f}" if "held" in r else "") + f", companions' stars {r['sN']:.2f}, lm {r['lm']:.2f}", flush=True)
    json.dump(o, open(os.path.join(XC, f"world_{i}_{arm}_{wd}.json"), "w"))
