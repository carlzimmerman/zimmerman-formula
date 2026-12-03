#!/usr/bin/env python3
"""DR4UG1 conditioned mock unions (FROZEN_CRITERIA.md sections 1 and 7), own seeds, one part file per realisation
(checkpoint; reruns skip finished parts).  POST HOC, information only.
  python3 -I -B ug1_mocks.py <parts_dir> [R] [nproc]
kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, time
import multiprocessing as mp
import numpy as np
import ug1_common as C

Mk, H, nz = C.Mk, C.H, C.Mk.nz
Mk.boost_of = C.boost_ug1          # module-level patch in this process only (the file is not edited)
HYPS = ["H0", "T_canonical", "T_alt", "TP6_canonical", "TP6_alt", "SKY_canonical", "SKY_alt", "MUT_canonical", "MUT_alt"]
GL = {}


def which_masks(hyp, M, fam):
    if hyp in ("H0",) or hyp.startswith("T_"):
        return list(M)
    if hyp.startswith("TP6"):
        return ["U", "S250", "Sshell"] + fam["S"]
    return fam["S"]


def realisation(k):
    part = os.path.join(GL["dir"], f"k{k:03d}.json")
    if os.path.exists(part):
        return k
    M, fam = GL["M"], GL["fam"]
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
    frng = np.random.default_rng(C.FIT0 + k)
    out = {}
    for vi, hyp in enumerate(HYPS):
        vts, gNs, sels = [], [], {}
        for s in C.SAMPLES:
            seed, oi, z1, z2, zv = draws[s]
            srng = np.random.default_rng([seed, 77, vi])
            sk, vt, gN, sel = Mk.conditioned_sky(GL["c"][s], GL["star"][s], GL["L1"][s], GL["L2"][s], GL["pool"], oi, z1, z2, zv,
                                                 1.0, hyp, True, srng, C.DWIN[s])
            vts.append(vt); gNs.append(gN); sels[s] = sel
        vt = np.concatenate(vts); gN = np.concatenate(gNs)
        foots = C.FOOTS if hyp == "H0" else (hyp.split("_", 1)[1],)
        res = {"_sel": sels}
        for sn in which_masks(hyp, M, fam):
            res[sn] = {f: C.gfit(gN, vt, f, frng, M[sn]) for f in foots}
        out[hyp] = res
    tmp = part + ".tmp"
    json.dump(out, open(tmp, "w"), default=float); os.replace(tmp, part)
    return k


def main():
    d = sys.argv[1]
    R = int(sys.argv[2]) if len(sys.argv) > 2 else 64
    nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    os.makedirs(d, exist_ok=True)
    cs, stars = {}, {}
    for s in C.SAMPLES:
        cs[s], stars[s] = C.load(s)
    u = C.union_cols(cs, stars)
    M, fam, reg = C.masks(u)
    n250 = len(cs["250"]["d_pc"])
    cs["250"]["_reg"] = reg[:n250]; cs["shell"]["_reg"] = reg[n250:]
    H.models()
    GL.update(c=cs, star=stars, M=M, fam=fam, dir=d,
              L1={s: nz.chol(stars[s], "1") for s in C.SAMPLES}, L2={s: nz.chol(stars[s], "2") for s in C.SAMPLES},
              pool=nz.orbit_pool(nz.NPOOL, np.random.default_rng(Mk.POOL_SEED)))
    print(f"[ug1_mocks] union {len(u['d_pc']):,d} pairs; masks " + ", ".join(f"{k} {int(v.sum())}" for k, v in M.items()), flush=True)
    t0 = time.time()
    with mp.get_context("fork").Pool(nproc) as P:
        for i, k in enumerate(P.imap_unordered(realisation, range(R))):
            print(f"  {i + 1}/{R} ({time.time() - t0:.0f} s)", flush=True)
    print(f"[ug1_mocks] done ({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
