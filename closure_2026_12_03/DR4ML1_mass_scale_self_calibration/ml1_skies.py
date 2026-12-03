#!/usr/bin/env python3
"""DR4ML1 mock skies (FROZEN_CRITERIA.md section 3): 64 Newton skies and 20 skies per twin hypothesis for one sample, each
sky's per-pair (s, vtilde, gN) saved as float32 to <scr>/skies_<sample>/<hyp>_<k>.npz (reruns skip finished skies).
POST HOC, information only.
  caffeinate -i nice -n 17 python3 -I -B ml1_skies.py <U|V> <catalogue csv> <scratch dir> [nproc]
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, time
import multiprocessing as mp
import numpy as np
import ml1_common as C

JOBS = []


def work(j):
    h, k, seed, vi, tag, path = JOBS[j]
    if os.path.exists(path):
        return j, None
    sk, vt, gN, info = C.one_sky(h, seed, vi, tag)
    tmp = path + ".tmp.npz"
    np.savez(tmp, sk=sk, vt=vt, gN=gN, info=json.dumps(info))
    os.replace(tmp, path)
    return j, info


def main():
    sample, cat, scr = sys.argv[1], sys.argv[2], sys.argv[3]
    nproc = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    d = os.path.join(scr, f"skies_{sample}"); os.makedirs(d, exist_ok=True)
    t0 = time.time()
    c, star, extra, gN_d, vt_d = C.load(sample, cat)
    C.setup_mocks(sample, c, star)
    print(f"[ml1_skies] {sample}: {len(vt_d):,d} pairs, sha256 verified; setup {time.time() - t0:.0f} s", flush=True)
    for k in range(C.R_MAIN):
        JOBS.append(("H0", k, C.SEED_MAIN[sample] + k, 0, 81, os.path.join(d, f"main_H0_{k:03d}.npz")))
    for vi, h in enumerate(C.TWIN_HYPS):
        for k in range(C.N_TW):
            JOBS.append((h, k, C.SEED_TW[sample] + k, vi, 82, os.path.join(d, f"tw_{h}_{k:03d}.npz")))
    t1 = time.time()
    with mp.get_context("fork").Pool(nproc) as P:
        for i, (j, info) in enumerate(P.imap_unordered(work, range(len(JOBS)))):
            if (i + 1) % 20 == 0 or i + 1 == len(JOBS):
                print(f"  {i + 1}/{len(JOBS)} skies ({time.time() - t1:.0f} s)" + (f" last {JOBS[j][0]} {info}" if info else ""), flush=True)
    print(f"[ml1_skies] {sample} done ({time.time() - t0:.0f} s). " + C.HDR, flush=True)


if __name__ == "__main__":
    main()
