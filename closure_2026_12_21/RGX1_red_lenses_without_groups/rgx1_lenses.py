#!/usr/bin/env python3
"""RGX1 step 1 (FROZEN_CRITERIA.md, 2c57798e7b): rebuild GAP1's lens list with positions, by running GAP1's own selection lines, and the member catalogue for the crowding count. No shear is read. -> _external_data/rgx1/ (outside git), rgx1_lenses.out"""
import os, sys, time; sys.dont_write_bytecode = True; os.environ["OPENBLAS_NUM_THREADS"] = "2"
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); GP = os.path.join(REPO, "closure_2026_12_21", "GAP1_flip_in_the_speed_gap"); OUT = os.path.join(REPO, "_external_data", "rgx1"); os.makedirs(OUT, exist_ok=True)
src = open(os.path.join(GP, "gap1_stage_wide.py")).read(); a, b, c, d = (src.index(t) for t in ("# ---- sources, both skies", "# ---- lenses", "# ---- planted profiles", "LRg = "))
sys.argv = ["x", "filled"]; g = {"__file__": os.path.join(GP, "gap1_stage_wide.py")}; exec(compile(src[:a] + src[b:c], "gap1_select", "exec"), g)          # definitions, then the lens selection; the shear part between them is left out
import numpy as np; from astropy.io import fits
S, z, ur, mid, ra, de, Mr, un = (g[k] for k in ("S", "z", "ur", "mid", "ra", "de", "Mr", "un")); Z = np.load(os.path.join(REPO, "_external_data", "gap1", "gap1_sums_filled.npz")); L = []
def P(s): print(s, flush=True); L.append(s)
ok = len(S) == len(Z["mid"]) and all(np.array_equal(x, y) for x, y in ((mid[S], Z["mid"]), (z[S], Z["z"]), (ur[S], Z["ur"]))); P(f"KA1 rebuilt lens list equals GAP1's in mid, z and u - r, exactly: {ok} (n {len(S):,})")
np.savez(os.path.join(OUT, "lens.npz"), ra=ra[S], dec=de[S], z=z[S], mid=mid[S], ur=ur[S], Mr=Mr[S], idx=S)
r = np.array(g["A"]["MAG_AUTO_CALIB"], "f8"); q = np.isfinite(z) & (z > .02) & (z < .7) & (r < 20) & un; np.save(os.path.join(OUT, "mem_bright.npy"), np.array([ra[q], de[q], z[q], r[q], np.flatnonzero(q)])); P(f"bright members r < 20, unmasked: {q.sum():,}")
f = fits.open(os.path.join(REPO, "real_research", "data", "lensing_rar", "KiDS_DR4.1_SOM_gold_WL_cat.fits"), memmap=True)[1].data; keep = []
for i in range(0, len(f), 2_000_000):
    t = f[i:i + 2_000_000]; m = np.array(t["MAG_AUTO"], "f4"); zb = np.array(t["Z_B"], "f4"); k = (m >= 20) & (m < 22.6) & (zb > .02) & (zb < .75); keep.append(np.array([np.array(t[n], "f8")[k] for n in ("RAJ2000", "DECJ2000", "Z_B", "MAG_AUTO")]))
x = np.concatenate(keep, 1); np.save(os.path.join(OUT, "mem_gold.npy"), x); P(f"gold members 20 <= r < 22.6, z_B < 0.75: {x.shape[1]:,}")
open(os.path.join(HERE, "rgx1_lenses.out"), "w").write("\n".join(L) + "\n"); sys.exit(0 if ok else 1)
