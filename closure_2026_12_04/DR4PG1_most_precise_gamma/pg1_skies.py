#!/usr/bin/env python3
"""DR4PG1 mock skies (criteria section 5).  Mock skies only: no data vtilde enters anything.
Chunks of 64 skies per file under work/skies/ (reruns skip finished chunks).  Families: D (2,048 density skies), PD_<T>
(the first 256 density seeds re-run with template T inside the mock), N, TP6c, TP6a, BLc, BLa, C.
  nice -n 10 python3 -I -B pg1_skies.py [--nproc 2]
POST HOC, information only.  kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, os, time
import multiprocessing as mp
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg1_lib as P  # noqa: E402
sys.path.pop(0)
GL = {}


def job(arg):
    t, fam, ch = arg
    path = P.sky_path(t, fam, ch)
    if os.path.exists(path):
        return arg, 0.0, 0
    t0 = time.time()
    GLs = GL[t]
    if fam.startswith("PD_"):
        tm = fam[3:]
        nsky, kw = P.NPAIRED, dict(tmpl=P.TEMPL[tm], seed_fam="D")
        famx = "D"
    else:
        nsky, kw, famx = P.NSKY[fam], {}, fam
    ks = range(ch * P.CHUNK, min(nsky, (ch + 1) * P.CHUNK))
    out = np.empty((len(ks), GLs["n"]), np.float32)
    un = 0
    for j, k in enumerate(ks):
        out[j], u = P.make_sky(GLs, t, famx, k, **kw)
        un += u
    tmp = path + ".tmp.npy"
    np.save(tmp, out)
    os.replace(tmp, path)
    return arg, time.time() - t0, un


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--nproc", type=int, default=2)
    ap.add_argument("--fams", default="D,PD_TP6c,PD_TP6a,PD_BLc,PD_BLa,N,TP6c,TP6a,BLc,BLa,C")
    a = ap.parse_args()
    os.makedirs(os.path.join(P.WORK, "skies"), exist_ok=True)
    smp, cfg, edges = P.setup()
    for t in P.TAGS:
        GL[t] = cfg[t]["GLs"]
    jobs = []
    for fam in a.fams.split(","):
        nsky = P.NPAIRED if fam.startswith("PD_") else P.NSKY[fam]
        for t in P.TAGS:
            for ch in range((nsky + P.CHUNK - 1) // P.CHUNK):
                jobs.append((t, fam, ch))
    print(f"{len(jobs)} chunks; {a.nproc} processes. " + P.HDR, flush=True)
    t0 = time.time(); tsum = 0.0; unt = 0
    with mp.get_context("fork").Pool(a.nproc) as Pp:
        for i, (arg, dt, un) in enumerate(Pp.imap_unordered(job, jobs, chunksize=1)):
            tsum += dt; unt += un
            print(f"  {i + 1}/{len(jobs)} {arg} {dt:.0f} s (wall {time.time() - t0:.0f} s; unconditioned pairs so far {unt})",
                  flush=True)
    print(f"done: wall {time.time() - t0:.0f} s, cpu in skies {tsum:.0f} s. " + P.HDR, flush=True)


if __name__ == "__main__":
    main()
