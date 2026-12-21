#!/usr/bin/env python3
"""OCR1C diagnostic (post hoc, information): what are the stars of the 8-9 kpc bin that the CLEAN cut removes?
  python3 -B ocr1c_who.py CEP.csv BIAS.csv      no velocity enters the cut. Adopts nothing.
"""
import sys, numpy as np
import ocr1c as X
O = X.O; C, z = X.load(*sys.argv[1:3]); i, d = X.gate_arrays(C); w = C["parallax"][i] - z[i]
pull = np.abs(w - 1 / d) / np.sqrt(C["parallax_error"][i] ** 2 + (0.06 / d) ** 2); bad = np.isfinite(pull) & (pull > 5); good = np.isfinite(pull) & (pull <= 5)
import inspect
ra, dec = np.radians(C["ra"][i]), np.radians(C["dec"][i])
def sep(r0, d0): r0, d0 = np.radians(r0), np.radians(d0); return np.degrees(np.arccos(np.clip(np.sin(dec) * np.sin(d0) + np.cos(dec) * np.cos(d0) * np.cos(ra - r0), -1, 1)))
lmc, smc = sep(80.9, -69.8) < 12, sep(13.2, -72.8) < 6
pm = np.hypot(C["pmra"][i], C["pmdec"][i])
O.say(f"all period-selected: {len(i)}; finite pull {int(np.isfinite(pull).sum())}; dropped {int(bad.sum())}")
for nm, s in (("kept", good), ("dropped", bad), ("dropped, photometric distance too small", bad & (w < 1 / d)), ("dropped, photometric distance too large", bad & (w > 1 / d))):
    q = lambda a: "/".join(f"{x:.2f}" for x in np.nanpercentile(a[s], [16, 50, 84]))
    O.say(f"  {nm}: N {int(s.sum())}; LMC field {int((s & lmc).sum())}, SMC field {int((s & smc).sum())}; d_phot {q(d)} kpc; corrected parallax {q(w)} mas; G {q(C['g'][i])}; BP-RP {q(C['bp'][i] - C['rp'][i])}; total pm {q(pm)} mas/yr; ruwe {q(C['ruwe'][i])}")
