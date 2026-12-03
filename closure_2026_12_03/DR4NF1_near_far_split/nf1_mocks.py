#!/usr/bin/env python3
"""DR4NF1 conditioned mock skies (FROZEN_CRITERIA.md section 3), own seeds, R = 64 per sample, one part file per realisation
(checkpoint; reruns skip finished parts).  POST HOC, information only.
  python3 -I -B nf1_mocks.py <shell|250> <parts_dir> [R] [nproc]
kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, time
import multiprocessing as mp
import numpy as np
import nf1_common as C

Mk, H, wbp, nz = C.Mk, C.H, C.wbp, C.Mk.nz
_orig_boost = Mk.boost_of


def boost_nf1(hyp, c, pool, oi):
    if hyp.startswith("TR_"):
        foot = hyp.split("_", 1)[1]; a0 = H.FOOT[foot]
        Mt = (c["M1_msun"] + c["M2_msun"]) * H.MSUN
        r3 = Mk.r3d_of(c, pool, oi)
        ginf = 1.0 + (H.T_F[foot] - 1.0) * (500.0 - c["d_pc"]) / 250.0
        return wbp.gamma_of_y(H.G * Mt / r3 ** 2 / a0, ginf, wbp.y_extN(a0))
    return _orig_boost(hyp, c, pool, oi)


Mk.boost_of = boost_nf1          # module-level patch in this process only (the file is not edited)
HYPS = ["H0", "T_canonical", "T_alt", "TR_canonical", "TR_alt"]
GL = {}


def realisation(k):
    c, star, pool, M = GL["c"], GL["star"], GL["pool"], GL["M"]
    part = os.path.join(GL["dir"], f"k{k:03d}.json")
    if os.path.exists(part):
        return k
    seed = GL["seed0"] + k
    n = len(c["sep_kAU"])
    rng = np.random.default_rng(seed)
    oi = nz.draw_orbits(pool, c["sep_kAU"], rng)
    z1, z2 = rng.standard_normal((n, 3)), rng.standard_normal((n, 3))
    rng.standard_normal((2, n))
    zv = rng.standard_normal((n, 3))
    frng = np.random.default_rng(20261204500 + k)
    out = {}
    for vi, hyp in enumerate(HYPS):
        srng = np.random.default_rng([seed, 77, vi])
        sk, vt, gN, sel = Mk.conditioned_sky(c, star, GL["L1"], GL["L2"], pool, oi, z1, z2, zv, 1.0, hyp, True, srng, GL["dwin"])
        foots = C.FOOTS if hyp == "H0" else (hyp.split("_", 1)[1],)
        res = {"_sel": sel}
        for sn, m in M.items():
            if hyp.startswith("TR") and not (sn.startswith("sl_") or sn == "R"):
                continue
            r = {"g": {f: C.gfit(gN, vt, f, frng, m) for f in foots}}
            if not hyp.startswith("TR"):
                r["rb"] = H.rb_stat(sk, vt, m)["wmean"]
            res[sn] = r
        if GL["sample"] == "shell" and not hyp.startswith("TR") and "near" in M:
            vt2 = C.degrade(vt, GL["add"], M["near"], np.random.default_rng([seed, 99, vi]))
            res["near_deg"] = {"g": {f: C.gfit(gN, vt2, f, frng, M["near"]) for f in foots}, "rb": H.rb_stat(sk, vt2, M["near"])["wmean"]}
        out[hyp] = res
    tmp = part + ".tmp"
    json.dump(out, open(tmp, "w"), default=float); os.replace(tmp, part)
    return k


def main():
    sample, d = sys.argv[1], sys.argv[2]
    R = int(sys.argv[3]) if len(sys.argv) > 3 else 64
    nproc = int(sys.argv[4]) if len(sys.argv) > 4 else 6
    os.makedirs(d, exist_ok=True)
    c, star, _ = C.load(sample)
    M = C.masks(sample, c, star)
    only = [x for x in os.environ.get("NF1_MASKS", "").split(",") if x]
    if only:                                    # DEPARTURES D-NF1-02: an extra run for added masks only (H0 and T; no TR, no degrading)
        M = {k: M[k] for k in only}
        HYPS[:] = ["H0", "T_canonical", "T_alt"]
    H.models(); H.dp8_model()
    GL.update(c=c, star=star, M=M, dir=d, sample=sample, dwin=(250.0, 500.0) if sample == "shell" else (0.0, 250.0),
              seed0=20261204000 if sample == "shell" else 20261204100, L1=nz.chol(star, "1"), L2=nz.chol(star, "2"),
              pool=nz.orbit_pool(nz.NPOOL, np.random.default_rng(Mk.POOL_SEED)))
    if sample == "shell" and "near" in M:
        GL["add"] = C.degrade_plan(c, star, M["near"], M["far"])
    print(f"[nf1_mocks] {sample}: {len(c['d_pc']):,d} pairs; subsets " + ", ".join(f"{k} {int(v.sum())}" for k, v in M.items()), flush=True)
    t0 = time.time()
    with mp.get_context("fork").Pool(nproc) as P:
        for i, k in enumerate(P.imap_unordered(realisation, range(R))):
            if (i + 1) % 8 == 0:
                print(f"  {i + 1}/{R} ({time.time() - t0:.0f} s)", flush=True)
    print(f"[nf1_mocks] {sample} done ({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
