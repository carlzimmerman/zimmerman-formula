#!/usr/bin/env python3
"""NWT31R step 3: the two arms over s and concentration for every edge and surroundings of step3lib.py. Li et al.'s lenses are
read at their own effective distance, z 0.19 (the lane used 0.3), KiDS at 0.3.
    nice -n 10 python3 -B step3.py PART [scat]   PART 0 law canonical, 1 law alt, 2 no law (neighbours canonical), 3 no law (alt) -> cache/step3_PART[s].json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, time
from step3lib import *
import rhot as Hc
SS = (.6, .7, .8, .9, 1., 1.1, 1.2, 1.4); CF = (.67, .8, 1.)
FAM = [("cut", "none"), ("long", "none"), ("soft", "none"), ("soft", "dk"), ("soft", "mock"), ("soft", "mock3"), ("soft", "all"), ("soft", "nb"), ("cut", "nb")]
if __name__ == "__main__":
    p = int(sys.argv[1]); scat = sys.argv[2:3] == ["scat"]; arm, f = (("max", "canonical"), ("max", "alt"), ("bc", "canonical"), ("bc", "alt"))[p]; R = {}; t = time.time()
    G5 = {(s, cf): (sparc(arm, f, s=s, cf=cf), Hc.xcop(arm, f, s=s, cf=cf), Hc.groups(arm, f, s=s, cf=cf)[0]) for s in SS for cf in CF}
    for e, v in FAM:
        T = [(s, cf, G5[s, cf][0], krr(arm, f, e, v, s, cf, scat=scat), li(arm, f, e, v, s, cf, scat=scat, z=.19) if v != "nb" else float("nan"), *G5[s, cf][1:]) for cf in CF for s in SS]
        R[f"{e}|{v}"] = T; print(arm, f, e, v, scat, "least KRR %.0f, least Li %.1f [%.0f s]" % (min(x[3] for x in T), min(x[4] for x in T), time.time() - t), flush=True)
        json.dump(R, open(os.path.join(HERE, "cache", f"step3_{p}{'s' if scat else ''}.json"), "w"))
