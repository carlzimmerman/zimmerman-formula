#!/usr/bin/env python3
"""CAG3 part 2 (read only): X-COP's hydrostatic gas fractions and masses (the record's X-COP files) next to ESH1's eRASS1 clusters'
catalogue gas fractions (MGAS500 / M500cat, M500cat calibrated on weak lensing). Form B ties the cluster's lensing (= dynamical, no slip)
mass to the gas, so the per-cluster level offset should track log10(f_gas,X-COP / f_gas). Writes cag3_xcop.json / cag3_xcop.out.
    python3 -I cag3_xcop.py
kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed."""
import os, json, math, numpy as np
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); XD = os.path.join(REPO, "real_research", "data", "xcop")
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)
R = json.load(open(os.path.join(XD, "xcop_r500_ettori2019.json"))); XC = []
for n, v in sorted(R.items()):
    p = os.path.join(XD, n, f"{n}_fgas_profile.fits")
    if not os.path.exists(p): continue
    with fits.open(p) as h: g = h[1].data; rg = h[1].header["R500"]
    mg = float(np.interp(v["R500"] * 1e3, g["RADIUS"] * rg, g["MGAS"])); XC.append(dict(name=n, z=v["z"], M500=v["M500"] * 1e14, Mg500=mg, fgas=mg / (v["M500"] * 1e14)))
D = json.load(open(os.path.join(HERE, "cag3_diag.json")))["rows"]
CL = {c["name"]: c for c in json.load(open(os.path.join(os.path.dirname(HERE), "ESH1_erass1_independent_shear_outer", "esh1_clusters.json")))["clusters"]}
fx = np.array([c["fgas"] for c in XC]); mx = np.array([c["M500"] for c in XC])
P(f"X-COP ({len(XC)} clusters, hydrostatic M500): f_gas500 median {np.median(fx):.3f} [{fx.min():.3f}, {fx.max():.3f}]; M500 median {np.median(mx):.2e} [{mx.min():.2e}, {mx.max():.2e}]")
for sub, lab in ((None, "all 62"), (True, "41 M3-range")):
    rows = [d for d in D if sub is None or d["M3like"] == sub]; fe = np.array([d["fgas_cat"] for d in rows]); me = np.array([d["M500cat"] for d in rows])
    off = np.array([math.log10(d["formB_over_lcdm"][1]) for d in rows])
    P(f"ESH1 {lab}: f_gas500 (catalogue) median {np.median(fe):.3f} [16-84 {np.percentile(fe, 16):.3f}, {np.percentile(fe, 84):.3f}]; M500cat median {np.median(me):.2e} [{me.min():.2e}, {me.max():.2e}]")
    P(f"   log10(f_gas,X-COP median / f_gas) median {np.median(np.log10(np.median(fx) / fe)):+.3f}; form B / LCDM-cat 3D mass at 1 Mpc median {np.median(off):+.3f} dex")
    cc = np.corrcoef(np.log10(fe), off)[0, 1]; sl = np.polyfit(np.log10(fe), off, 1)
    P(f"   per cluster: log10(form B / LCDM-cat at 1 Mpc) vs log10 f_gas: corr {cc:+.2f}, slope {sl[0]:+.2f}; offset at X-COP's median f_gas {np.polyval(sl, math.log10(np.median(fx))):+.3f} dex")
    hi = [d for d in rows if d["M500cat"] >= mx.min()]
    if hi: P(f"   at X-COP masses (M500cat >= {mx.min():.2e}, {len(hi)} clusters): f_gas median {np.median([d['fgas_cat'] for d in hi]):.3f}; form B / LCDM at 1 Mpc median {np.median([math.log10(d['formB_over_lcdm'][1]) for d in hi]):+.3f} dex")
json.dump(dict(xcop=XC), open(os.path.join(HERE, "cag3_xcop.json"), "w"), indent=1)
open(os.path.join(HERE, "cag3_xcop.out"), "w").write("\n".join(LOG) + "\n")
