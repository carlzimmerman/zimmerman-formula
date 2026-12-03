#!/usr/bin/env python3
"""DR4BF1 conditioned Newton mocks and twins per sample (FROZEN_CRITERIA.md sections 2 and 5), one part file per
realisation (reruns skip finished parts). POST HOC, information only.
  python3 -I -B bf1_mocks.py <parts_dir> [R] [nproc]
kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, time
import multiprocessing as mp
import numpy as np
import bf1_common as C

Mk, H, nz = C.Mk, C.H, C.Mk.nz
Mk.boost_of = C.boost_bf1          # module-level patch in this process only (the file is not edited)
HYPS = ["H0", "T_canonical", "T_alt", "FNT_canonical", "FNT_alt", "MUT_canonical", "MUT_alt"]
GL = {}


def realisation(k):
    part = os.path.join(GL["dir"], f"k{k:03d}.json")
    if os.path.exists(part):
        return k
    out = {}
    frng = np.random.default_rng(C.FIT0 + k)
    for s in C.SAMPLES:
        c = GL["c"][s]; n = len(c["sep_kAU"]); M = GL["M"][s]
        seed = C.SEED0[s] + k
        rng = np.random.default_rng(seed)
        oi = nz.draw_orbits(GL["pool"], c["sep_kAU"], rng)
        z1, z2 = rng.standard_normal((n, 3)), rng.standard_normal((n, 3))
        rng.standard_normal((2, n))
        zv = rng.standard_normal((n, 3))
        out[s] = {}
        for vi, hyp in enumerate(HYPS):
            srng = np.random.default_rng([seed, 77, vi])
            sk, vt, gN, sel = Mk.conditioned_sky(c, GL["star"][s], GL["L1"][s], GL["L2"][s], GL["pool"], oi, z1, z2, zv,
                                                 1.0, hyp, True, srng, C.DWIN[s])
            foots = C.FOOTS if hyp == "H0" else (hyp.split("_", 1)[1],)
            names = list(M) if hyp == "H0" else ["full", "A_0", "A_1", "A_2"]
            res = {"_sel": sel}
            for sn in names:
                res[sn] = {f: C.gfit(gN, vt, f, frng, M[sn]) for f in foots}
            if hyp == "H0":
                res["_rb"] = {sn: H.rb_stat(sk, vt, M[sn])["rb"] for sn in C.GROUPS + ("full",)}
            out[s][hyp] = res
    tmp = part + ".tmp"
    json.dump(out, open(tmp, "w"), default=float); os.replace(tmp, part)
    return k


def main():
    d = sys.argv[1]
    R = int(sys.argv[2]) if len(sys.argv) > 2 else 64
    nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    os.makedirs(d, exist_ok=True)
    cs, stars, Ms = {}, {}, {}
    for s in C.SAMPLES:
        cs[s], stars[s] = C.load(s)
        Ms[s], edges, _, _ = C.groups(stars[s], cs[s])
        cs[s]["_A"] = np.select([Ms[s]["A_0"], Ms[s]["A_1"], Ms[s]["A_2"]], [0, 1, 2])
        print(f"[bf1_mocks] {s}: {len(cs[s]['d_pc']):,d} pairs; edges {edges}; " +
              ", ".join(f"{k} {int(v.sum())}" for k, v in Ms[s].items()), flush=True)
    H.models(); H.dp8_model()
    GL.update(c=cs, star=stars, M=Ms, dir=d,
              L1={s: nz.chol(stars[s], "1") for s in C.SAMPLES}, L2={s: nz.chol(stars[s], "2") for s in C.SAMPLES},
              pool=nz.orbit_pool(nz.NPOOL, np.random.default_rng(Mk.POOL_SEED)))
    t0 = time.time()
    with mp.get_context("fork").Pool(nproc) as P:
        for i, k in enumerate(P.imap_unordered(realisation, range(R))):
            print(f"  {i + 1}/{R} ({time.time() - t0:.0f} s)", flush=True)
    print(f"[bf1_mocks] done ({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
