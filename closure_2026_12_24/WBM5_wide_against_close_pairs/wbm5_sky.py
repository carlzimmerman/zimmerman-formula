#!/usr/bin/env python3
"""WBM5, made-up skies (rules: FROZEN_CRITERIA.md). WBM2's engine with WBM3's orbit sizes; every pair keeps its place, so the real matched sets are read in every sky.
  python3 -B wbm5_sky.py SHARED OUT NPROC [case ...]     -> OUT/sky_<case>.npz: scaled speeds, key sample|gravity, rows = skies
Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os, time
import multiprocessing as mp
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.join(HERE, "..", "..", "closure_2026_12_23"); sys.path.insert(0, os.path.join(CL, "WBM3_orbit_sizes_from_positions"))
import wbm3 as T3  # noqa: E402
X, V, LAW = T3.install(); W = X.W
X.CASES["one135"] = dict(shape=1.35)
M3 = dict(size="measured"); BOTH = ("N", "B_canonical", "B_alt")
CASES = {"main": (256, 0, {}, "all"), "known": (64, 3000, {}, "all"), "published": (128, 0, {}, "published"), "nohidden": (128, 0, dict(f=0.0), "all"), "hidden373": (128, 0, dict(f=.373), "all"),
         "slow": (128, 0, dict(slow=True), "all"), "steeper": (128, 0, dict(size="steeper"), "all"), "one135": (128, 0, {}, 1.35), "size16": (128, 0, dict(size=None), "all"),
         "hidden1": (64, 0, dict(f=1.0), "all"), "seponly": (128, 0, {}, "all")}
CASES.update({"alpha%.1f" % a: (32, 0, {}, float(a)) for a in (0, .5, 1, 1.5, 2, 2.5, 3)})
_obs = W.observe


def sep_observe(c, star, L1, L2, pool, oi, z1, z2, zv, kick, ginf, a0):
    """a boost that knows the separation only: the law with the middle mass of the sample for every pair."""
    if ginf is None:
        return _obs(c, star, L1, L2, pool, oi, z1, z2, zv, kick, ginf, a0)
    g = W.H.G * X.GL["mid"] * W.H.MSUN / W.M.r3d_of(c, pool, oi) ** 2; b = W.wbp.gamma_of_y(g / a0, ginf, W.wbp.y_extN(a0)); core = W.M.mock_core
    W.M.mock_core = lambda *a, **k: core(*a, **dict(k, boost=b))
    try:
        return _obs(c, star, L1, L2, pool, oi, z1, z2, zv, kick, None, a0)
    finally:
        W.M.mock_core = core


def job(x):
    case, s, k, grav = x; n, k0, kw, sh = CASES[case]; kw = {**M3, **kw}; c = X.GL[s]["c"]
    if isinstance(sh, float):
        al = np.full(len(c["sep_kAU"]), sh)
    else:
        X.CASES["_"] = {} if sh == "all" else dict(shape=sh); at, v = X.corners("_", s, k0 + k, X.GL["J"]); al = X.alpha_of(c["sep_kAU"], v, at)
    W.observe = sep_observe if case == "seponly" else _obs; X.GL["mid"] = float(np.median((c["M1_msun"] + c["M2_msun"])))
    o = X.made(s, k0 + k, al, grav, **kw); assert np.isfinite(o["vt"]).all(); return o["vt"].astype(np.float16), o["left"]


def main(shared, out, nproc, names):
    X.setup(shared, ("U", "R", "cU", "cR")); X.GL["J"] = json.load(open(os.path.join(CL, "WBM2_every_repair_at_once", "wbm2_shapes.json")))
    for case in names or list(CASES):
        t = time.time(); n = CASES[case][0]; keys = [(s, g) for s in ("U", "R", "cU", "cR") for g in BOTH]; jobs = [(case, s, k, g) for k in range(n) for s, g in keys]
        with mp.get_context("fork").Pool(nproc) as P:
            r = P.map(job, jobs, chunksize=4)
        D = {}; left = {}
        for (_, s, k, g), (v, l) in zip(jobs, r):
            D.setdefault(s + "|" + g, []).append(v); left[s] = max(left.get(s, 0), l)
        np.savez(os.path.join(out, "sky_%s.npz" % case), **{k: np.array(v) for k, v in D.items()}); print("%-10s %d skies, pairs that never passed the cuts at most %s, %.0f s" % (case, n, left, time.time() - t), flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4:])
