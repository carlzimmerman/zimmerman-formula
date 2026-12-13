#!/usr/bin/env python3
"""Build the E1 model grid: a matched DR4-like master with DP2 triples, post-veto L_b and A_b on the
(gamma, f_model) grid, both footings.  MOCK only.  Writes qw6_model_grid.npz.
Run: OMP_NUM_THREADS=1 nice -n 10 python3 -B qw6_model.py
"""
import sys
sys.dont_write_bytecode = True
import os, time, json, argparse, resource
import numpy as np
import qw6_common as C

OUT = []


def P(s=""):
    OUT.append(s); print(s, flush=True)


def rss():
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / 1e6 if sys.platform == "darwin" else r / 1e3


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pool", type=int, default=800_000)
    ap.add_argument("--master", type=int, default=400_000)
    ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    t0 = time.time()
    pool_n = 40_000 if a.smoke else a.pool
    mast_n = 10_000 if a.smoke else a.master
    P("QW6 model grid: MOCK master (matched to the stored registered DR4 marginals) + DP2 triples. kappa = 1/2 FITTED.")
    h = C.frozen_hashes()
    for f, v in h.items():
        P(f"  frozen {f} sha256 {v[:16]}")
    stored = C.load_stored()
    P(f"stored registered DR4 catalogue: N = {stored['N']}, s median {np.median(stored['s'])/C.KAU:.3f} kAU, "
      f"Mt median {np.median(stored['Mt']):.3f}")
    pool, cand, cached = C.load_or_build_pool(pool_n, stored)
    P(f"pool {len(pool['pmx'])} selected pairs ({'cache' if cached else 'built'}, {rss():.0f} MB)")
    rng = np.random.default_rng(7201)
    ti = rng.integers(0, stored["N"], mast_n)
    idx = C.draw_from_lists(cand[0], cand[1], cand[2], ti, rng)
    wid = cand[3]
    P(f"master matched: candidate widenings {dict(sorted((str(k), int(v)) for k, v in wid.items()))}")
    m = C.subset(pool, idx)
    del pool
    P(f"master N = {len(m['pmx'])} ({rss():.0f} MB)")
    tp = C.triple_params(m, np.random.default_rng(7202))
    perm = np.random.default_rng(7203).permutation(len(m["pmx"]))
    ng, nf, nb = len(C.GAMMA_NODES), len(C.FMODEL), len(C.EDGES) - 1
    L = np.full((nf, ng, 2, nb), np.nan)
    A = np.full((nf, ng, 2, nb), np.nan)
    LE = np.full((nf, ng, 2, nb), np.nan)
    AE = np.full((nf, ng, 2, nb), np.nan)
    NS = np.zeros((nf, 2), int)
    VETO = np.zeros((nf, 4), float)   # removed fraction of all pairs and of triples
    for fi, fm in enumerate(C.FMODEL):
        is_t = np.zeros(len(m["pmx"]), bool)
        is_t[perm[:int(round(fm * len(m["pmx"])))]] = True
        pmx_t, pmy_t = C.apply_triples(m, tp, is_t)
        S, det = C.epoch_signal(m, tp, is_t)
        keep = ~det
        NS[fi, 0] = int(det.sum()); NS[fi, 1] = int(is_t.sum())
        VETO[fi, 0] = det.mean()                      # fraction of all pairs removed
        VETO[fi, 1] = det[is_t].mean() if is_t.any() else 0.0   # fraction of triples removed
        VETO[fi, 2] = fm
        VETO[fi, 3] = keep.mean()
        for foot_i, foot in enumerate(C.FOOTINGS):
            a0 = C.A0S[foot]
            ly = np.log10(m["g_proj"][keep] / a0)
            for gi, gn in enumerate(C.GAMMA_NODES):
                gam = C.W.gamma_of_y(m["g_true"] / a0, gn, C.W.y_extN(a0))
                vX = (gam * pmx_t + m["npmx"]) * 4.74e3 * (m["d_obs"] / 1000.)
                vY = (gam * pmy_t + m["npmy"]) * 4.74e3 * (m["d_obs"] / 1000.)
                up, ut, u = C.uv_components(m, vX, vY)
                up, ut, u, lyk = up[keep], ut[keep], u[keep], ly
                for b in range(nb):
                    mm = (lyk >= C.EDGES[b]) & (lyk < C.EDGES[b + 1]) & (u < C.VTCAP)
                    nn = int(mm.sum())
                    if nn < C.MINBIN:
                        continue
                    uu, pp, tt = u[mm], up[mm], ut[mm]
                    med = float(np.median(uu))
                    s1, s2 = float(np.mean(pp ** 2)), float(np.mean(tt ** 2))
                    aa = (s1 - s2) / (s1 + s2) if (s1 + s2) > 0 else np.nan
                    L[fi, gi, foot_i, b] = med; A[fi, gi, foot_i, b] = aa
                    LE[fi, gi, foot_i, b] = 1.2533 * float(np.std(uu, ddof=1)) / np.sqrt(nn)
                    # delta-method variance of the ratio (s1-s2)/(s1+s2)
                    v1 = float(np.var(pp ** 2, ddof=1)) / nn
                    v2 = float(np.var(tt ** 2, ddof=1)) / nn
                    c12 = float(np.cov(pp ** 2, tt ** 2)[0, 1]) / nn
                    den = (s1 + s2) ** 2
                    varA = (4.0 / den ** 2) * (s2 ** 2 * v1 + s1 ** 2 * v2 - 2 * s1 * s2 * c12)
                    AE[fi, gi, foot_i, b] = np.sqrt(max(varA, 1e-12))
            P(f"  f_model {fm:.2f} foot {foot:9s}: n_surv {int(keep.sum())}/{len(keep)}, "
              f"triples removed {VETO[fi,1]:.3f}, {time.time()-t0:.0f} s")
        del pmx_t, pmy_t, S, det, keep
    np.savez_compressed(C.model_path(), Fm=np.array(C.FMODEL), Gnodes=C.GAMMA_NODES,
                        footings=np.array(C.FOOTINGS), L=L, A=A, LE=LE, AE=AE, NS=NS, VETO=VETO,
                        master_n=len(m["pmx"]),
                        hashes=json.dumps(h))
    P(f"saved {os.path.basename(C.model_path())}: master {len(m['pmx'])}, grid {nf} f x {ng} gamma x 2 footings; "
      f"peak RSS {rss():.0f} MB; {time.time()-t0:.0f} s")
    P("")
    P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
    open(os.path.join(C.HERE, "QW6_MODEL.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
