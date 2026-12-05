#!/usr/bin/env python3
"""DR4PG3 mock skies (criteria sections 3.3 and 5).  Mock skies only: no data vtilde enters anything.
Chunks of 64 skies per file under work/skies/ (atomic rename; reruns skip finished chunks; SIGTERM stops cleanly).
Jobs:  C nodes (companion node skies, DR4PG2's T seeds 0-255, template at A_k != 0, every template),
       N nodes (no-companion node skies, DR4PG1's D seeds 0-2047, template at A_k != 0, every template),
       cal   (TC_<T> k = 30-59 with DR4PG2's make_sky; K8m_<T>, K8f_<T> 100 each).
  caffeinate -i nice -n 17 python3 -I -B pg3_skies.py --nproc 4 [--kinds C,N,cal]
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, os, signal, time
import multiprocessing as mp
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg3_lib as R  # noqa: E402
sys.path.pop(0)
GL = {}


def _term(sig, frm):
    raise SystemExit(143)


def save_atomic(path, **arrs):
    if len(arrs) == 1 and "vt" in arrs and path.endswith(".npy"):
        tmp = path[:-4] + ".tmp.npy"
        try:
            np.save(tmp, arrs["vt"]); os.replace(tmp, path)
        finally:
            if os.path.exists(tmp):
                os.remove(tmp)
        return
    tmp = path[:-4] + ".tmp.npz"
    try:
        np.savez(tmp, **arrs); os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


def job(arg):
    kind, t, tm, kn, ch = arg
    t0 = time.time()
    GLs = GL[t]
    un = 0
    if kind == "N":
        path = R.nsky_path(t, tm, kn, ch)
        if os.path.exists(path):
            return arg, 0.0, 0
        A = float(R.NODES[tm][kn])
        ks = range(ch * R.CHUNK, (ch + 1) * R.CHUNK)
        V = np.empty((len(ks), GLs["n"]), np.float32)
        for j, k in enumerate(ks):
            V[j], u = R.node_sky_N(GLs, t, tm, A, k); un += u
        save_atomic(path, vt=V)
    elif kind == "C":
        path = R.csky_path(t, tm, kn, ch)
        if os.path.exists(path):
            return arg, 0.0, 0
        A = float(R.NODES[tm][kn])
        ks = range(ch * R.CHUNK, (ch + 1) * R.CHUNK)
        V = np.empty((len(ks), GLs["n"]), np.float32); C = np.empty_like(V, dtype=np.int8); B = np.empty_like(V, dtype=np.int8)
        for j, k in enumerate(ks):
            V[j], C[j], B[j], u = R.node_sky_C(GLs, t, tm, A, k); un += u
        save_atomic(path, vt=V, code=C, rb=B)
    else:
        fam = tm
        path = R.sky3_path(t, fam, ch)
        if os.path.exists(path):
            return arg, 0.0, 0
        if fam.startswith("TC_"):
            ks = range(30, 60)
        else:
            ks = range(ch * R.CHUNK, min(R.NSKY[fam], (ch + 1) * R.CHUNK))
        V = np.empty((len(ks), GLs["n"]), np.float32); C = np.empty_like(V, dtype=np.int8); B = np.empty_like(V, dtype=np.int8)
        for j, k in enumerate(ks):
            V[j], C[j], B[j], u = R.make_sky3(GLs, t, fam, k); un += u
        save_atomic(path, vt=V, code=C, rb=B)
    return arg, time.time() - t0, un


def job_list(kinds):
    """ordered per template (companion node skies first, then no-companion node skies), then the calibration skies."""
    jobs = []
    for tm in R.TM:
        if "C" in kinds:
            for t in ("V", "U"):
                for kn in range(len(R.NODES[tm])):
                    if kn == R.K0[tm]:
                        continue
                    for ch in range(R.NC_SKY // R.CHUNK):
                        jobs.append(("C", t, tm, kn, ch))
        if "N" in kinds:
            for kn in range(len(R.NODES[tm])):
                if kn == R.K0[tm]:
                    continue
                for t in R.TAGS:
                    for ch in range(R.NN_SKY // R.CHUNK):
                        jobs.append(("N", t, tm, kn, ch))
    if "cal" in kinds:
        for tm in R.TM:
            for t in R.TAGS:
                jobs.append(("cal", t, "TC_" + tm, 0, 0))
                for fam in ("K8m_" + tm, "K8f_" + tm):
                    for ch in range((R.NSKY[fam] + R.CHUNK - 1) // R.CHUNK):
                        jobs.append(("cal", t, fam, 0, ch))
    return jobs


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--nproc", type=int, default=4)
    ap.add_argument("--kinds", default="C,cal,N")
    a = ap.parse_args()
    signal.signal(signal.SIGTERM, _term)
    os.makedirs(R.SKIES, exist_ok=True)
    smp, cfg, edges = R.setup()
    for t in R.TAGS:
        GL[t] = cfg[t]["GLs"]
    jobs = job_list(a.kinds.split(","))
    print(f"{len(jobs)} chunks; {a.nproc} processes. " + R.HDR, flush=True)
    t0 = time.time(); tsum = {}; unt = 0
    with mp.get_context("fork").Pool(a.nproc) as Pp:
        for i, (arg, dt, un) in enumerate(Pp.imap_unordered(job, jobs, chunksize=1)):
            tsum[arg[0]] = tsum.get(arg[0], 0.0) + dt; unt += un
            print(f"  {i + 1}/{len(jobs)} {arg} {dt:.0f} s (wall {time.time() - t0:.0f} s; unconditioned pairs so far {unt})",
                  flush=True)
    print(f"done: wall {time.time() - t0:.0f} s, cpu by kind {({k: round(v) for k, v in tsum.items()})}. " + R.HDR, flush=True)


if __name__ == "__main__":
    main()
