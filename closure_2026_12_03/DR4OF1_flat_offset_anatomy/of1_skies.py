#!/usr/bin/env python3
"""DR4OF1 conditioned Newton skies (FROZEN_CRITERIA.md section 2, 7, 8): one npz per sky under the git-ignored scratch folder
(checkpoint; reruns skip finished skies).  POST HOC, information only.
  python3 -I -B of1_skies.py <U|S> [nproc]
Sky kinds: main k = 0..31 (uniform-e pool, seeds SEEDS + k), direct k = 0..15 (alpha = 1.39 pool, SEED_DIRECT + k),
twin j = 0..5 (alpha = 1.39 pool, SEED_TWIN + 10 * (sample == 'S') + j).
kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, time
import multiprocessing as mp
import numpy as np
import of1_common as C

SX, CM, nz = C.SX, C.CM, C.nz
GL = {}
R_MAIN, R_DIRECT, N_TWIN = 32, 16, 6


def sub(d, ix, n):
    return {k: (v[ix] if isinstance(v, np.ndarray) and v.ndim >= 1 and len(v) == n else v) for k, v in d.items()}


def sky(job):
    kind, k = job
    sample = GL["sample"]
    out = os.path.join(C.SCR, sample, f"{kind}_{k:03d}.npz")
    if os.path.exists(out):
        return job, None
    c, star, ex, L1, L2, n = GL["c"], GL["star"], GL["ex"], GL["L1"], GL["L2"], GL["n"]
    pool = GL["pool_flat"] if kind == "main" else GL["pool_a"]
    seed = (C.SEEDS[sample] if kind == "main" else C.SEED_DIRECT[sample] if kind == "direct" else C.SEED_TWIN + (10 if sample == "S" else 0)) + k
    amin, amax = (SX.AMIN, SX.AMAX) if sample == "U" else (1.0, 60.0)
    rng = np.random.default_rng(seed)
    s = c["sep_kAU"]
    oi = SX.draw_orbits_x(pool, s, rng, amin, amax)
    z1, z2, zv = rng.standard_normal((n, 3)), rng.standard_normal((n, 3)), rng.standard_normal((n, 3))
    srng = np.random.default_rng([seed, 7])
    todo = np.arange(n); nred = 0
    for it in range(25):
        cs, ss, es = sub(c, todo, n), sub(star, todo, n), sub(ex, todo, n)
        if sample == "U":
            o = SX.mock_x(cs, ss, L1[todo], L2[todo], oi[todo], pool, z1[todo], z2[todo], persp=C._persp_U(cs, ss, es, zv[todo]))
            ok = SX.cut_ok(o, ss)
        else:
            o = CM.mock_core(cs, ss, L1[todo], L2[todo], oi[todo], pool, z1[todo], z2[todo], zv[todo])
            ok = CM.cut_mask(o, ss, (250.0, 500.0))
            j = np.flatnonzero(ok)
            okv = np.zeros(len(todo), bool)
            if len(j):
                okv[j] = CM.vt_cut_pass(o, ss, L1[todo], L2[todo], j, srng)
            ok = ok & okv
        todo = todo[~ok]
        if len(todo) == 0:
            break
        nred += len(todo)
        oi[todo] = SX.draw_orbits_x(pool, s[todo], srng, amin, amax)
        z1[todo] = srng.standard_normal((len(todo), 3)); z2[todo] = srng.standard_normal((len(todo), 3)); zv[todo] = srng.standard_normal((len(todo), 3))
    P = C.comps(sample, c, star, ex, L1, L2, oi, pool, z1, z2, zv)
    xr = np.random.default_rng([seed, 11])
    P.update(zb0=xr.standard_normal(n), zb1=xr.standard_normal(n), u=xr.random(n), cx0=xr.standard_normal(n), cx1=xr.standard_normal(n))
    Cx = {kk: v[None, :] for kk, v in P.items()}; Cx["dcat"] = c["d_pc"][None, :]
    vt_re = C.vt_of(Cx)[0]
    dev = float(np.max(np.abs(vt_re / P["vt_src"] - 1)))
    np.savez(out + ".tmp.npz", **{kk: v.astype(np.float64) for kk, v in P.items()})
    os.replace(out + ".tmp.npz", out)
    return job, dict(n_redrawn=int(nred), unresolved=int(len(todo)), recompose_maxdev=dev)


def main():
    sample = sys.argv[1]
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    os.makedirs(os.path.join(C.SCR, sample), exist_ok=True)
    c, star, vt, ex = C.load(sample)
    n = len(vt)
    t0 = time.time()
    GL.update(sample=sample, c=c, star=star, ex=ex, n=n, L1=nz.chol(star, "1"), L2=nz.chol(star, "2"),
              pool_flat=C.orbit_pool_e(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1), 0.0),
              pool_a=C.orbit_pool_e(nz.NPOOL, np.random.default_rng(nz.SEED0 - 2), C.ALPHA0))
    # P0: the uniform-e pool equals DR4SX1's flat pool (same seed) bit for bit
    pf = SX.orbit_pool_x(200_000, np.random.default_rng(4711), "flat"); pe = C.orbit_pool_e(200_000, np.random.default_rng(4711), 0.0)
    p0 = all(np.array_equal(pf[k], pe[k]) for k in pf)
    print(f"[of1_skies] {sample}: {n:,d} pairs; pools built {time.time() - t0:.0f} s; P0 uniform-e pool == DR4SX1 flat pool: {p0}", flush=True)
    jobs = [("main", k) for k in range(R_MAIN)] + [("direct", k) for k in range(R_DIRECT)] + [("twin", j) for j in range(N_TWIN)]
    log = {}
    with mp.get_context("fork").Pool(nproc) as Pp:
        for i, (job, info) in enumerate(Pp.imap_unordered(sky, jobs)):
            if info:
                log[f"{job[0]}_{job[1]}"] = info
            if (i + 1) % 6 == 0:
                print(f"  {i + 1}/{len(jobs)} ({time.time() - t0:.0f} s)", flush=True)
    prev = os.path.join(C.HERE, f"of1_skies_{sample}.json")
    old = json.load(open(prev)) if os.path.exists(prev) else {}
    old.setdefault("skies", {}).update(log); old["P0_uniform_pool_identity"] = bool(p0); old["n_pairs"] = n
    old["max_recompose_dev"] = max(v["recompose_maxdev"] for v in old["skies"].values()) if old["skies"] else None
    json.dump(old, open(prev, "w"), indent=1)
    print(f"[of1_skies] {sample} done ({time.time() - t0:.0f} s); max recomposition deviation {old['max_recompose_dev']}", flush=True)


if __name__ == "__main__":
    main()
