#!/usr/bin/env python3
"""DR4OF1 information re-run of variant a_M (DEPARTURES D-OF1-03): of1_fit.py started a_M at exactly 0, where Nelder-Mead's
initial simplex is too small to move. Same fit, start aM = -0.05 and +0.05. POST HOC, information only.
kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import of1_fit as F
F.STEP["aM"] = 0.01; F.BOUNDS["aM"] = (-0.5, 0.5); F.START["aM"] = 0.0
for s in ("U", "S"):
    F.D[s] = F.prep(s); F.setup_sample(F.D[s])
out = []
for st in (-0.05, 0.05):
    for nm, smp in (("J", [F.D["U"], F.D["S"]]), ("U", [F.D["U"]]), ("S", [F.D["S"]])):
        r = F.fit(["a", "aM"], smp, start={"a": 0.09, "aM": st})
        out.append(f"start aM {st:+.2f} {nm}: a {r['th']['a']:+.4f} +- {r['err']['a']:.4f}, aM {r['th']['aM']:+.4f} +- {r['err']['aM']:.4f}, chi2 {r['chi2']:.1f}")
        print(out[-1], flush=True)
open(os.path.join(F.C.HERE, "of1_aM_rerun.out"), "w").write("\n".join(out) + "\n")
