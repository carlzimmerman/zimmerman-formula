#!/usr/bin/env python3
"""D05 step 1: the neighbour catalogue, straight from the ENV2 pool on record.

Reads only closure_2026_12_22/ENV3_.../cache/env2/pool.npz (the catalogue ENV2's counts were
made from) and reproduces ENV2's frozen-cut share (control C1). Builds, for every lens, its
list of neighbours under ENV2's frozen cut (M* >= 0.1 M*_lens, transverse < 3 Mpc at the lens
redshift, |dv| < 500 km/s) and stores a compact per-neighbour table in this folder.

    python3 -B -W ignore w1_catalogue.py

Writes: w1_catalogue.npz, w1_catalogue.out
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
"""
import os, sys, json, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[v] = "1"
import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT32_random_points"))
from nwt32_lib import chi_of, unit, D2R

POOL = os.path.join(REPO, "closure_2026_12_22", "ENV3_the_list_played_in_a_made_sky", "cache", "env2", "pool.npz")
OM, CK = .2793, 299792.458            # exactly ENV2's cosmology and c (env2_lib.py)
CHI = chi_of(OM); DA = lambda z: CHI(z) / (1 + z)
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)

t0 = time.time()
p = {k: v for k, v in np.load(POOL).items()}
P("D05 catalogue: ENV2 pool on record, %d rows, keys %s" % (len(p["ra"]), sorted(p)))
# --- exactly env2_count.py's selection of the catalogue of possible neighbours
a = np.flatnonzero(p["ok"] & np.isfinite(p["zs"]) & np.isfinite(p["lms"]) & (p["zs"] > .04) & (p["zs"] < .51) & (p["dec"] > -15))
z, m = p["zs"][a], p["lms"][a]
U = unit(p["ra"][a], p["dec"][a])
P("  catalogue rows usable as a neighbour: %d (of %d)" % (len(a), len(p["ra"])))

# --- C1: ENV2's frozen-cut count, verbatim logic of env2_count.py
flag = np.zeros((len(a), 2), bool)                      # 0: 500 km/s a tenth ; 1: 200 km/s a tenth
cnt_pairs = []
for lo in np.arange(.04, .51, .01):
    i = np.flatnonzero((z >= lo) & (z < lo + .01))
    j = np.flatnonzero((z >= lo - .006) & (z < lo + .016))
    if not len(i):
        continue
    L = cKDTree(U[j]).query_ball_point(U[i], 2 * np.sin(3 / DA(z[i]) / 2))
    k = np.repeat(i, [len(x) for x in L])
    n = j[np.concatenate([np.asarray(x, int) for x in L])]
    s = k != n; k, n = k[s], n[s]
    dv = np.abs(z[n] - z[k]) / (1 + z[k]) * CK
    keep = (m[n] > m[k] - 1) & (dv < 500)
    flag[np.unique(k[keep]), 0] = True
    flag[np.unique(k[(m[n] > m[k] - 1) & (dv < 200)]), 1] = True
F = np.zeros((len(p["ra"]), 2), bool); F[a] = flag
b0 = np.where((p["lm"] >= 8.5) & (p["lm"] < 11.0), np.digitize(p["lm"], [8.5, 10.3, 10.6, 10.8]) - 1, -1)
cand = np.isfinite(p["zs"]) & np.isfinite(p["lms"]) & (p["zp"] > .1) & (p["zs"] > .05) & (p["zs"] < .5) & ~p["masked"]
GAT = cand & p["G"]
P("\nC1 control: ENV2's frozen cut (a tenth of the lens's mass, 3 Mpc, 500 km/s)")
for nm, sel in (("gate list", GAT), ("any galaxy, same cuts", cand), ("V8 list", cand & p["V"])):
    P(f"  {nm:24s} {int(sel.sum()):7d} lenses; share with such a neighbour {F[sel, 0].mean():.3f}"
      f"  (200 km/s: {F[sel, 1].mean():.3f})")
ok_c1 = abs(F[GAT, 0].mean() - 0.81) <= 0.01
P(f"  C1 PASS={ok_c1} (ENV2 gate list 0.81, second program 0.811, main 0.845)")

# --- the per-lens neighbour table (masses and separations, which is what D05 needs)
P("\nbuilding the per-lens neighbour table (masses and projected separations)")
lid = np.flatnonzero(cand)
lz, lm = p["zs"][lid], p["lms"][lid]
LU = unit(p["ra"][lid], p["dec"][lid])
il, jn, rp, dv_list, mn = [], [], [], [], []
for lo in np.arange(.04, .51, .01):
    I = np.flatnonzero((lz >= lo) & (lz < lo + .01))
    J = np.flatnonzero((z >= lo - .006) & (z < lo + .016))
    if not len(I):
        continue
    T = cKDTree(U[J])
    L = T.query_ball_point(LU[I], 2 * np.sin(3 / DA(lz[I]) / 2))
    lens_left = np.array([len(x) for x in L], int)
    k = np.repeat(I, lens_left)
    n = J[np.concatenate([np.asarray(x, int) for x in L])] if lens_left.sum() else np.zeros(0, int)
    keep = (m[n] > lm[k] - 1) & (k != n)
    k, n = k[keep], n[keep]
    dvv = np.abs(z[n] - lz[k]) / (1 + lz[k]) * CK
    keep2 = dvv < 500
    k, n, dvv = k[keep2], n[keep2], dvv[keep2]
    chord = np.linalg.norm(LU[k] - U[n], axis=1)
    theta = 2 * np.arcsin(np.clip(chord / 2, 0, 1))
    sep = DA(lz[k]) * theta * 1e3                     # kpc, transverse at the lens
    good = sep < 3000
    il.append(lid[k[good]]); rp.append(sep[good]); dv_list.append(dvv[good]); mn.append(m[n[good]])
    # nearest-neighbour distance for every lens (for the isolation bookkeeping)
IL = np.concatenate(il) if il else np.zeros(0, int)
RP = np.concatenate(rp) if rp else np.zeros(0)
DV = np.concatenate(dv_list) if dv_list else np.zeros(0)
MN = np.concatenate(mn) if mn else np.zeros(0)
gid = np.searchsorted(lid, IL) if len(IL) else np.zeros(0, int)
P("  pairs under the frozen cut, over all catalogue galaxies: %d (%.2f per lens with one)" % (len(IL), len(IL) / max(len(lid), 1)))
qs = np.percentile(RP, [10, 25, 50, 75, 90]) if len(RP) else np.zeros(5)
P("  projected separation percentiles 10/25/50/75/90 (kpc): " + " ".join("%.0f" % x for x in qs))
P("  stellar-mass ratio M*_n / M*_lens percentiles 10/25/50/75/90: " +
  (" ".join("%.2f" % x for x in np.percentile(10 ** (MN - lm[gid]), [10, 25, 50, 75, 90])) if len(MN) else "-"))
gl = np.bincount(gid, weights=10 ** MN, minlength=len(lid))
P("  summed stellar mass of neighbours per lens: median %.2e Msun (mean over all lenses %.2e)" %
  (np.median(gl), gl.sum() / max(len(lid), 1)))
np.savez_compressed(os.path.join(HERE, "w1_catalogue.npz"),
                    lens_id=lid.astype("i4"), lens_z=lz, lens_lms=lm, lens_patch=p["patch"][lid],
                    pair_lens=gid.astype("i4"), pair_mstar=MN.astype("f4"), pair_rp=RP.astype("f4"),
                    pair_dv=DV.astype("f4"), gate=GAT[lid], v8=(cand & p["V"])[lid],
                    c1_gate=F[GAT, 0].mean(), c1_cand=F[cand, 0].mean(), c1_v8=F[cand & p["V"], 0].mean())
P("\n[%.0f s] wrote w1_catalogue.npz" % (time.time() - t0))
open(os.path.join(HERE, "w1_catalogue.out"), "w").write("\n".join(OUT) + "\n")
P("C1 PASS=%s  -> %s" % (ok_c1, "catalogue handling usable" if ok_c1 else "STOP: catalogue handling wrong"))
sys.exit(0 if ok_c1 else 1)
