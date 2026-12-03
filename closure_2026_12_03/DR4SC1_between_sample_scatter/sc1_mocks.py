#!/usr/bin/env python3
"""DR4SC1 conditioned mock unions (FROZEN_CRITERIA.md section 3), own seeds, one part file per realisation (checkpoint; reruns
skip finished parts).  POST HOC, information only.
  caffeinate -i nice -n 17 python3 -I -B sc1_mocks.py <parts_dir> [R] [nproc]
kappa = 1/2 FITTED (the fit's normalisation is a different quantity); footings never pooled; adopts nothing.
No line here says data confirm, support or rule out a theory."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, time
import multiprocessing as mp
import numpy as np
import sc1_common as C

Mk, H, nz, T, TG = C.Mk, C.H, C.nz, C.T, C.TG
Mk.boost_of = C.make_boost(Mk.boost_of)      # module-level patch in this process only (the file is not edited)
GL = {}
EST_ALL = ("F", "K", "W", "KW")


def plan(hyp, names):
    """(masks, footings, estimators) per hypothesis (criteria section 3)."""
    core = ["U"] + [n for n in names if n[0] in "DG"]
    rnd = [n for n in names if n[0] == "R"]
    if hyp == "H0":
        return core + rnd, C.FOOTS, EST_ALL
    foot = hyp.split("_", 1)[1] if "_" in hyp else None
    if hyp.startswith("TP6"):
        return core + rnd, (foot,), EST_ALL
    if hyp.startswith("T_"):
        return core, (foot,), EST_ALL
    if hyp in ("C", "HI"):
        return core, C.FOOTS, EST_ALL
    if hyp.startswith("DSYS"):
        return core, (foot,), ("F",)
    return ["U"] + [n for n in names if n[0] == "D"], (foot,), ("F",)     # MUT


def realisation(k):
    part = os.path.join(GL["dir"], f"k{k:03d}.json")
    if os.path.exists(part):
        return k
    names = GL["names"]; M = GL["M"]
    draws = {}
    for s in C.SAMPLES:
        c = GL["c"][s]; n = len(c["sep_kAU"])
        seed = C.SEED0[s] + k
        rng = np.random.default_rng(seed)
        oi = nz.draw_orbits(GL["pool"], c["sep_kAU"], rng)
        z1, z2 = rng.standard_normal((n, 3)), rng.standard_normal((n, 3))
        rng.standard_normal((2, n))
        zv = rng.standard_normal((n, 3))
        draws[s] = (seed, oi, z1, z2, zv)
    out = {}
    for vi, hyp in enumerate(C.HYPS):
        vts, gNs, info = [], [], {}
        for s in C.SAMPLES:
            seed, oi, z1, z2, zv = draws[s]
            srng = np.random.default_rng([seed, 77, vi])
            if hyp in ("C", "HI"):
                sk, vt, gN, inf = TG.cond_sky(s, oi, z1, z2, zv, srng, T.pop_of(hyp), np.random.default_rng([seed, 500 + vi]))
            else:
                sk, vt, gN, inf = Mk.conditioned_sky(GL["c"][s], GL["star"][s], GL["L1"][s], GL["L2"][s], GL["pool"], oi, z1, z2, zv,
                                                     1.0, hyp, True, srng, C.DWIN[s])
            vts.append(vt); gNs.append(gN); info[s] = inf
        vt = np.concatenate(vts); gN = np.concatenate(gNs)
        masks, foots, ests = plan(hyp, names)
        res = {"_info": info}
        for f in foots:
            fi = C.FOOTS.index(f)
            mi = names.index("U")
            u = C.fit_set(gN, vt, f, M["U"], [C.FIT0 + k, vi, mi, fi], want=("F",))
            k0 = u["F"][2] if "F" in u else None
            for sn in masks:
                mi = names.index(sn)
                if sn == "U":
                    r = u
                elif sn[0] == "R":
                    r = C.fit_set(gN, vt, f, M[sn], [C.FIT0 + k, vi, mi, fi], want=("F",))
                else:
                    r = C.fit_set(gN, vt, f, M[sn], [C.FIT0 + k, vi, mi, fi], k0=k0, w=GL["W"][sn], want=ests)
                res.setdefault(sn, {})[f] = r
        out[hyp] = res
    tmp = part + ".tmp"
    json.dump(out, open(tmp, "w"), default=float); os.replace(tmp, part)
    return k


def setup():
    cs, stars, u, M0, fam = C.load_all()
    n = len(u["d_pc"])
    M = C.mask_list(M0, fam, n)
    names = list(M)
    cell, edges, _ = C.cells(u, cs, stars)
    W = {sn: C.weights(cell, M[sn])[0] for sn in names if sn[0] in "DG"}
    dsl = C.dslice(u["d_pc"])
    n250 = len(cs["250"]["d_pc"])
    cs["250"]["_dsl"] = dsl[:n250]; cs["shell"]["_dsl"] = dsl[n250:]
    return cs, stars, u, M, names, W


def main():
    d = sys.argv[1]
    R = int(sys.argv[2]) if len(sys.argv) > 2 else 64
    nproc = min(int(sys.argv[3]) if len(sys.argv) > 3 else 3, 3)
    os.makedirs(d, exist_ok=True)
    cs, stars, u, M, names, W = setup()
    H.models(); T.model()
    L1 = {s: nz.chol(stars[s], "1") for s in C.SAMPLES}; L2 = {s: nz.chol(stars[s], "2") for s in C.SAMPLES}
    pool = nz.orbit_pool(nz.NPOOL, np.random.default_rng(Mk.POOL_SEED))
    TG.GL.update(c=cs, star=stars, L1=L1, L2=L2, pool=pool)
    GL.update(c=cs, star=stars, M=M, names=names, W=W, dir=d, L1=L1, L2=L2, pool=pool)
    print(f"[sc1_mocks] union {len(u['d_pc']):,d} pairs; masks " + ", ".join(f"{k} {int(v.sum())}" for k, v in M.items()), flush=True)
    t0 = time.time()
    with mp.get_context("fork").Pool(nproc) as P:
        for i, k in enumerate(P.imap_unordered(realisation, range(R))):
            print(f"  {i + 1}/{R} k={k} ({time.time() - t0:.0f} s)", flush=True)
    print(f"[sc1_mocks] done ({time.time() - t0:.0f} s). " + C.HDR, flush=True)


if __name__ == "__main__":
    main()
