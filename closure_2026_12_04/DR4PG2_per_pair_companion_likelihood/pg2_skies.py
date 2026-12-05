#!/usr/bin/env python3
"""DR4PG2 mock skies (criteria section 5).  Mock skies only: no data vtilde enters anything.
Chunks of 64 skies per file under work/skies/ (atomic rename; reruns skip finished chunks; SIGTERM stops after cleanup).
Families: T (table skies), PT_<T> (DR4PG1's density seeds 0-1023 with template T inside the mock), NR, P_<T>, C, HI, LO, TC_<T>.
  caffeinate -i nice -n 17 python3 -I -B pg2_skies.py --nproc 4 [--fams ...]
POST HOC, information only.  kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, os, signal, time
import multiprocessing as mp
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg2_lib as Q  # noqa: E402
sys.path.pop(0)
P = Q.P
GL = {}


def _term(sig, frm):
    raise SystemExit(143)


def pt_path(t, tm, ch):
    return os.path.join(Q.SKIES, f"{t}_PT_{tm}_{ch:03d}.npy")


def job(arg):
    t, fam, ch = arg
    if fam.startswith("PT_"):
        path = pt_path(t, fam[3:], ch)
    else:
        path = Q.sky_path(t, fam, ch)
    if os.path.exists(path):
        return arg, 0.0, 0
    t0 = time.time()
    GLs = GL[t]
    un = 0
    if fam.startswith("PT_"):
        tm = fam[3:]
        ks = range(ch * Q.CHUNK, min(Q.NPT, (ch + 1) * Q.CHUNK))
        out = np.empty((len(ks), GLs["n"]), np.float32)
        for j, k in enumerate(ks):
            out[j], u = P.make_sky(GLs, t, "D", k, tmpl=P.TEMPL[tm], seed_fam="D")
            un += u
        tmp = path[:-4] + ".tmp.npy"
        try:
            np.save(tmp, out); os.replace(tmp, path)
        finally:
            if os.path.exists(tmp):
                os.remove(tmp)
        return arg, time.time() - t0, un
    ks = range(ch * Q.CHUNK, min(Q.NSKY[fam], (ch + 1) * Q.CHUNK))
    V = np.empty((len(ks), GLs["n"]), np.float32)
    C = np.empty((len(ks), GLs["n"]), np.int8)
    B = np.empty((len(ks), GLs["n"]), np.int8)
    for j, k in enumerate(ks):
        V[j], C[j], B[j], u = Q.make_sky(GLs, t, fam, k)
        un += u
    tmp = path[:-4] + ".tmp.npz"
    try:
        np.savez(tmp, vt=V, code=C, rb=B); os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)
    return arg, time.time() - t0, un


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--nproc", type=int, default=4)
    ap.add_argument("--fams", default="T," + ",".join("PT_" + t for t in Q.TM) + ",NR," + ",".join("P_" + t for t in Q.TM)
                    + ",C,HI,LO," + ",".join("TC_" + t for t in Q.TM))
    a = ap.parse_args()
    signal.signal(signal.SIGTERM, _term)
    os.makedirs(Q.SKIES, exist_ok=True)
    smp, cfg, edges = Q.setup()
    for t in Q.TAGS:
        GL[t] = cfg[t]["GLs"]
    jobs = []
    for fam in a.fams.split(","):
        nsky = Q.NPT if fam.startswith("PT_") else Q.NSKY[fam]
        for t in Q.TAGS:
            for ch in range((nsky + Q.CHUNK - 1) // Q.CHUNK):
                jobs.append((t, fam, ch))
    print(f"{len(jobs)} chunks; {a.nproc} processes. " + Q.HDR, flush=True)
    t0 = time.time(); tsum = 0.0; unt = 0
    with mp.get_context("fork").Pool(a.nproc) as Pp:
        for i, (arg, dt, un) in enumerate(Pp.imap_unordered(job, jobs, chunksize=1)):
            tsum += dt; unt += un
            print(f"  {i + 1}/{len(jobs)} {arg} {dt:.0f} s (wall {time.time() - t0:.0f} s; unconditioned pairs so far {unt})",
                  flush=True)
    print(f"done: wall {time.time() - t0:.0f} s, cpu in skies {tsum:.0f} s. " + Q.HDR, flush=True)


if __name__ == "__main__":
    main()
