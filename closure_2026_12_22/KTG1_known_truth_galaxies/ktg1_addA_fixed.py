"""KTG1 addendum A, after the fact: the all-round false step of old and young stars in h277 for three ways of taking the density slope. Carries no frozen word.   python3 -B ktg1_addA_fixed.py DATA        kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing."""
import json, sys, warnings
import numpy as np
import ktg1_core as C
warnings.simplefilter("ignore"); D = sys.argv[1]; T = json.load(open("ktg1_truth.json")); true = lambda R: np.interp(R, T["R"], T["V"]); F = np.arange(7, 18.01, 1.); TH = range(0, 360, 30); L, O = [], {}; S = C.load(D, "h277"); m0 = C.mlpar
for kind, nm in (("young", "young"), ("red", "old")):
    P = C.pick(S, kind); W = [C.take(P, C.near(P, t, 30)) for t in TH]
    for lab, f in (("slope from the stars (frozen)", m0), ("fixed length 3 kpc", lambda *a, **k: (-1 / 3., 0.)), ("fixed length 2.5 kpc", lambda *a, **k: (-1 / 2.5, 0.))):
        C.mlpar = f; a = float(C.step(P, true)); s = np.array([C.step(q, true) for q in W]); O[f"{nm}, {lab}"] = dict(all_round=a, steps=s.tolist()); L.append(f"{nm:<6}{lab:<32} all-round false step {a:+.1f} km/s; twelve directions rms {np.sqrt(np.mean(s ** 2)):.1f}, about their mean {s.std():.1f}"); print(L[-1], flush=True)
json.dump(O, open("ktg1_addA_fixed.json", "w"), indent=1); open("ktg1_addA_fixed.out", "w").write("\n".join(L) + "\n")
