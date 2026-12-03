#!/usr/bin/env python3
"""DR4SC1 information addendum (D-SC1-02, written after the analysis): does the fit's normalisation itself scatter between the data's
subsets beyond Newton and companion mocks?  chi2 of data k_fit against each truth's mock mean and SD, per family and footing.
  python3 -I -B sc1_kfit_info.py <parts_dir>
POST HOC, information only. kappa = 1/2 FITTED (the fit's normalisation is a different quantity); footings never pooled; adopts nothing.
No line here says data confirm, support or rule out a theory."""
import sys, os, glob, json
import numpy as np
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(HERE, "sc1_data_fits.json")))
parts = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(sys.argv[1], "k*.json")))]
FAM = {"D": ["D_0_125", "D_125_190", "D_190_250", "D_250_310", "D_310_375", "D_375_440", "D_440_500"], "G": ["G_0", "G_1", "G_2"]}
L, R = [], {}
for f in ("canonical", "alt"):
    for X in ("H0", "C", "HI"):
        for F, ns in FAM.items():
            z = []
            for sn in ns:
                k = np.array([p[X][sn][f]["F"][2] for p in parts])
                z.append((D["fits"][sn][f]["F"][2] - k.mean()) / k.std(ddof=1))
            z = np.array(z); c2 = float(np.sum(z ** 2)); c2c = float(np.sum((z - z.mean()) ** 2))
            R[f"{f}|{X}|{F}"] = dict(z=z.tolist(), chi2=c2, p=float(stats.chi2.sf(c2, len(z))), chi2_centred=c2c,
                                     p_centred=float(stats.chi2.sf(c2c, len(z) - 1)))
            L.append(f"{f:9s} {X:3s} {F}: z of data k_fit vs mock mean/SD " + " ".join(f"{v:+.1f}" for v in z) +
                     f" | chi2 {c2:.1f}/{len(z)} (p {R[f'{f}|{X}|{F}']['p']:.1e}); about the family mean {c2c:.1f}/{len(z) - 1} (p {R[f'{f}|{X}|{F}']['p_centred']:.1e})")
print("\n".join(L))
open(os.path.join(HERE, "sc1_kfit_info.out"), "w").write("\n".join(L) + "\nkappa = 1/2 FITTED; footings never pooled; adopts nothing.\n")
json.dump(R, open(os.path.join(HERE, "sc1_kfit_info.json"), "w"), indent=1)
