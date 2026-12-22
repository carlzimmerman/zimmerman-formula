#!/usr/bin/env python3
"""NWT31R step 3, dependence on the lens masses (all lenses moved by dlg dex, baryons and counted lump together). Best KRR and Li et al. over the settings that pass discs, X-COP and groups (from cache/step3_*.json).
nice -n 10 python3 -B step3_mass.py 0|2|1 [scat] -> cache/mass_P[s].json ; report -> step3_mass.out. Information only; adopts nothing; footings never pooled."""
import sys
from step3lib import *
FAM = [("cut", "none"), ("long", "none"), ("soft", "none"), ("soft", "mock"), ("soft", "mock3"), ("soft", "nb")]; DL = (-.2, -.1, 0., .1)
if sys.argv[1] != "report":
    p = int(sys.argv[1]); sc = sys.argv[2:3] == ["scat"]; arm, f = (("max", "canonical"), ("max", "alt"), ("bc", "canonical"))[p]; T = json.load(open(os.path.join(HERE, "cache", f"step3_{p}.json")))["cut|none"]; ST = [(t[0], t[1]) for t in T if t[2] <= .066 and abs(t[5]) <= .05 and abs(t[6]) <= .107]; R = {}
    for e, v in FAM:
        for d in DL:
            k = [(krr(arm, f, e, v, s, c, scat=sc, dlg=d), s, c) for s, c in ST]; l = [(li(arm, f, e, v, s, c, scat=sc, dlg=d, z=.19), s, c) for s, c in ST] if v != "nb" else [(float("nan"), 0, 0)]; both = [a[0] for a, b in zip(k, l) if b[0] <= 30.58]
            R[f"{e}|{v}|{d}"] = (min(k), min(l), min(both) if both else None, len(both), len(ST))
        print(arm, f, sc, e, v, " ".join(f"{d:+.1f}: KRR {R[f'{e}|{v}|{d}'][0][0]:.0f} Li {R[f'{e}|{v}|{d}'][1][0]:.1f}" for d in DL), flush=True)
    json.dump(R, open(os.path.join(HERE, "cache", f"mass_{p}{'s' if sc else ''}.json"), "w"))
else:
    O = []
    for sc in ("", "s"):
        O.append(f"\n{'scatter as in the mock' if sc else 'no scatter'}: KRR (line 73.68) and Li et al. (30.58), lens masses moved by -0.2, -0.1, 0, +0.1 dex; best of the settings that pass discs, X-COP and groups")
        R = {p: json.load(open(os.path.join(HERE, "cache", f"mass_{p}{sc}.json"))) for p in (0, 1, 2)}
        for e, v in FAM:
            for p, n in ((2, "no law"), (0, "canonical"), (1, "alt")): O.append(f"{e:4s} {v:5s} {n:9s} KRR " + " ".join(f"{R[p][f'{e}|{v}|{d}'][0][0]:4.0f}" for d in DL) + ("   Li " + " ".join(f"{R[p][f'{e}|{v}|{d}'][1][0]:5.1f}" for d in DL) if v != "nb" else ""))
    print("\n".join(O)); open(os.path.join(HERE, "step3_mass.out"), "w").write("\n".join(O) + "\n")
