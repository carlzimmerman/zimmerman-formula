#!/usr/bin/env python3
"""NWT31R step 3, checks of the mock surroundings: size against linear theory, box halves, and the key lines (scatter on, soft edge) with the matter outside resolved halos left out, or Li et al. at z 0.3.
nice -n 10 python3 -B step3_checks.py -> step3_checks.out. Information only; adopts nothing; footings never pooled."""
import step3lib as q3
from step3lib import *
np.set_printoptions(linewidth=200, suppress=True); O = []
def P(s): print(s, flush=True); O.append(s)
R = (.35, .56, .89, 1.41, 2.23, 3.54); at = lambda x: np.round(lin(x, np.array(R)), 2)
P(f"bias-weighted share of matter in hosts above 1e10 Msun/h {float(B['fb']):.3f}; weight of the light hosts {KAP:.1f}\nexcess surface density (Msun/pc^2) at {R} Mpc")
for n, s, w in (("Li's rule, Li's masses", "li", WLI), ("no isolation, Li's masses", "all", WLI), *((f"KiDS rule, bin {b + 1}", "kids", WKI[b]) for b in range(4))):
    P(f"{n:26s} {at(env2(s, w))} +- {np.round(abs(at(env2(s, w, half=0)) - at(env2(s, w, half=1))) / 2, 2)}; resolved hosts alone {at(env2(s, w, 1.))}")
P(f"linear theory, bias 1, z 0.19 {np.round(np.interp(np.log(R), np.log(L.R), B['li_0.0']), 2)}")
ST = [(.9, 1.), (1., .8), (1.1, .67)]
for lab, k in (("full weight", KAP), ("resolved hosts alone", 1.)):
    q3.SLI["mock"] = lin(env2("li", WLI, k), L.R); q3.SKI["mock"] = np.concatenate([lin(env2("kids", w, k), RK) for w in WKI])
    for sc in (False, True):
        for arm, f in (("bc", "canonical"), ("max", "canonical"), ("max", "alt")): P(f"{lab:22s} scatter {int(sc)} {'no law' if arm == 'bc' else f:9s}: least KRR {min(krr(arm, f, 'soft', 'mock', s, c, scat=sc) for s, c in ST):.0f}, least Li {min(li(arm, f, 'soft', 'mock', s, c, scat=sc, z=.19) for s, c in ST):.1f} (z 0.3: {min(li(arm, f, 'soft', 'mock', s, c, scat=sc) for s, c in ST):.1f})")
open(os.path.join(HERE, "step3_checks.out"), "w").write("\n".join(O) + "\n")
