#!/usr/bin/env python3
"""GPC1 step 1 (catalogue only; no deep gas, no model): characterise ESH1's 63 eRASS1 x HSC association clusters against the
32 bright clusters (CAG2 D1: 15 LoCuSS + 17 CCCP matches, 30 unique) on which eRASS1 MGAS500 was cross-checked.
Columns from eRASS1 primary v3.2: CTS500 (0.2-2.3 keV counts in R500), EXP (s), EXT_LIKE, M500 (1e13), BEST_Z, MGAS500 (1e11), FGAS500, KT.
    python3 -I gpc1_characterise.py      -> gpc1_characterise.json, gpc1_characterise.out
kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed."""
import os, json
import numpy as np
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP)
E = fits.open(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"))[1].data
IDX = {str(s).strip(): k for k, s in enumerate(E["NAME"])}
CL = json.load(open(os.path.join(UP, "ESH1_erass1_independent_shear_outer", "esh1_clusters.json")))["clusters"]
D1 = json.load(open(os.path.join(UP, "CAG2_per_cluster_lensing_amplitude", "cag2_d1.json")))["D1"]
LOG = []
def P(s=""): print(s, flush=True); LOG.append(s)
COLS = ("CTS500", "EXP", "EXT_LIKE", "M500", "BEST_Z", "MGAS500", "FGAS500", "KT")
def rows_for(keys):
    return {c: np.array([float(E[c][k]) for k in keys]) for c in COLS}
esh = [IDX["1eRASS " + c["name"]] for c in CL if c["flag"] == "assoc" and c.get("in_primary")]
bright = sorted({IDX[r["erass"]] for s in ("S1", "S2") for r in D1[s]["rows"]})
OUT = {}
for lab, keys in (("ESH1_63", esh), ("bright_xcheck", bright)):
    R = rows_for(keys); o = {}
    for c in COLS:
        v = R[c][np.isfinite(R[c]) & (R[c] > 0)]
        o[c] = dict(n=int(len(v)), p16=float(np.percentile(v, 16)), med=float(np.median(v)), p84=float(np.percentile(v, 84)), min=float(v.min()), max=float(v.max()))
    OUT[lab] = o
    P(f"{lab} (n {len(keys)})")
    for c in COLS: P(f"   {c:9s} median {o[c]['med']:10.3f}  16-84 {o[c]['p16']:9.3f} - {o[c]['p84']:9.3f}  range {o[c]['min']:9.3f} - {o[c]['max']:9.3f}  (n {o[c]['n']})")
# overlap of the ESH1 sample with the bright set's count range
cmin = OUT["bright_xcheck"]["CTS500"]["min"]; R = rows_for(esh)
OUT["ESH1_frac_below_bright_min_counts"] = float(np.mean(R["CTS500"] < cmin))
OUT["ESH1_frac_below_bright_p16_counts"] = float(np.mean(R["CTS500"] < OUT["bright_xcheck"]["CTS500"]["p16"]))
P(f"ESH1 clusters with CTS500 below the bright set's minimum ({cmin:.0f}): {OUT['ESH1_frac_below_bright_min_counts']:.2f}; below its 16th pct: {OUT['ESH1_frac_below_bright_p16_counts']:.2f}")
# M500 overlap
mb = OUT["bright_xcheck"]["M500"]["min"]; P(f"ESH1 clusters with catalogue M500 below the bright set's minimum ({mb:.1f}e13): {np.mean(R['M500'] < mb):.2f}")
OUT["ESH1_frac_below_bright_min_M500"] = float(np.mean(R["M500"] < mb))
# kT constrained? (catalogue gives a value; count how many have finite KT_L and KT_H both > 0)
kl, kh = np.array([float(E["KT_L"][k]) for k in esh]), np.array([float(E["KT_H"][k]) for k in esh])
OUT["ESH1_kT_two_sided"] = int(np.sum((kl > 0) & (kh > 0)))
P(f"ESH1 clusters with a two-sided kT interval in the catalogue: {OUT['ESH1_kT_two_sided']} of {len(esh)}")
json.dump(OUT, open(os.path.join(HERE, "gpc1_characterise.json"), "w"), indent=1)
open(os.path.join(HERE, "gpc1_characterise.out"), "w").write("\n".join(LOG) + "\n")
