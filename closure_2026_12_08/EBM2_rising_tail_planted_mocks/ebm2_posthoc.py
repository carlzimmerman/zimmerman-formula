#!/usr/bin/env python3
"""EBM2 post hoc reading (written after the graded numbers were seen; information only, no word).
Where does the excess sit in his in-domain pairs: the per-bin median of v~ on DLC1's D1 rows, with and without the
fast pairs, beside his published Tier 1 core medians and his Newtonian model medians.
python3 -I -B ebm2_posthoc.py > ebm2_posthoc.out"""
import sys
sys.dont_write_bytecode = True
import csv, importlib.util
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("ebm2", HERE / "ebm2.py"); M = importlib.util.module_from_spec(sp); sp.loader.exec_module(M)
E = M.load_ebm1(); P = E.pipe()
d = list(csv.DictReader(open(M.D1_CSV, newline="")))
s = np.array([float(r["sep_kAU"]) for r in d]) * 1e3
m = np.array([float(r["M1_msun"]) + float(r["M2_msun"]) for r in d])
v = np.array([float(r["v_perp_kms"]) for r in d]) * 1e3 / np.sqrt(P.G * m * P.MSUN / (s * P.AU))
tab = [r for r in csv.DictReader(open(E.HIS_BINS, newline="")) if r["tier"] == "Tier1_DR4_NSS_AltNSS"]
print("bin_AU  N_D1  N(1.5<=v~<3)  N(v~>=3)  median_all  median(v~<1.5)  boot_err | Tier1 core median  his model median  his C")
rng = np.random.default_rng(20261208)
for i in range(5, 10):
    lo, hi = E.EDGES_AU[i], E.EDGES_AU[i + 1]
    b = (s >= lo) & (s < hi); c = v[b & (v < 1.5)]
    be = np.std([np.median(c[rng.integers(0, len(c), len(c))]) for _ in range(400)], ddof=1)
    t = tab[i]
    print(f"{int(lo):5d}-{int(hi):5d}  {int(b.sum()):4d}  {int((b & (v >= 1.5) & (v < 3)).sum()):3d}  {int((b & (v >= 3)).sum()):2d}  "
          f"{np.median(v[b]):.4f}  {np.median(c):.4f}  {be:.4f} | {float(t['med_vt_obs_1p5']):.4f}  {float(t['med_vt_mc_newt_1p5']):.4f}  {float(t['gamma_eff_cal_1p5']):.4f}")
inner = (s >= 2000) & (s < 8000) & (v < 1.5); outer = (s >= 14000) & (s < 30000) & (v < 1.5)
mi, mo = np.median(v[inner]), np.median(v[outer])
bi = np.std([np.median(v[inner][rng.integers(0, inner.sum(), inner.sum())]) for _ in range(400)], ddof=1)
bo = np.std([np.median(v[outer][rng.integers(0, outer.sum(), outer.sum())]) for _ in range(400)], ddof=1)
print(f"D1 core median 2-8 kAU {mi:.4f} +- {bi:.4f} (N {int(inner.sum())}); 14-30 kAU {mo:.4f} +- {bo:.4f} (N {int(outer.sum())}); ratio {mo/mi:.4f} +- {mo/mi*np.hypot(bi/mi, bo/mo):.4f}")
