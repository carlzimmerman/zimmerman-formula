#!/usr/bin/env python3
"""DR4PG3 diagnostics of the residual (information only; written after the calibration lines were seen; gates nothing).
Where does the planted-sky residual come from?  Per template, at LC:
- taper scale (D1): P_<T> and NR skies 0-39 refitted with tau = 0.001 (the lane's tau is 0.01); masses recomputed
  in memory (nothing cached);
- companion-state response (D2): TC_<T> skies 0-29 refitted with delta_S = delta_B = delta_0 (companion states shifted like
  the no-companion state), beside the lane's fits of the same skies.
  caffeinate -i nice -n 17 python3 -I -B pg3_diag.py [--nproc 4]
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, copy, json, os, time
import multiprocessing as mp
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg3_lib as R  # noqa: E402
import pg3_cal as C  # noqa: E402
sys.path.pop(0)
DG = os.path.join(R.WORK, "diag")
G = {}


def masses_mem(row, tau):
    below = R.XGRID < R.LN6
    K = len(row.nodes)
    MN = np.zeros((row.n, K))
    for i0 in range(0, row.n, 2000):
        i1 = min(row.n, i0 + 2000)
        t = np.asarray(row.NA[i0:i1, :, :, 0], np.float64)
        nb = t.mean(2, keepdims=True)
        MN[i0:i1] = (((nb / (nb + tau)) * (t - nb)) * below[None, :, None]).sum(1) * R.DX
    return MN


def job(arg):
    tm, var, fam, k0, k1 = arg
    path = os.path.join(DG, f"{tm}_{var}_{fam}_{k0:03d}.npz")
    if os.path.exists(path):
        return arg, 0.0
    t0 = time.time()
    row = copy.copy(G["rows"][tm])
    R.TAU = 0.01
    if var.startswith("tau"):
        R.TAU = float(var[3:])
        row.MN = masses_mem(row, R.TAU)
    elif var == "delta0":
        D_ = row.DEL.copy(); D_[:, :, 1] = D_[:, :, 0]; D_[:, :, 2] = D_[:, :, 0]; row.DEL = D_
    A, sA, f = [], [], []
    for k in range(k0, k1):
        x, bins = C.sky_xb(fam, k, None)
        r = R.fit(row, x, bins, "LC")
        A.append(r["A"]); sA.append(r["sA"]); f.append(r["f"])
    np.savez(path, A=np.array(A), sA=np.array(sA), f=np.array(f))
    return arg, time.time() - t0


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--nproc", type=int, default=4)
    a = ap.parse_args()
    os.makedirs(DG, exist_ok=True)
    smp, cfg, edges = R.setup()
    C.G["cfg"] = cfg; C.G["base"] = R.Q.Row(cfg)
    G["rows"] = {tm: R.Row3(cfg, tm, base=C.G["base"]) for tm in R.TM}
    C.G["sky"] = {(t, f): R.load_family(t, f) for t in R.TAGS for tm in R.TM for f in ("P_" + tm, "TC_" + tm, "NR")}
    jobs = []
    for tm in R.TM:
        jobs += [(tm, "tau0.001", fam, k, k + 10) for fam in ("P_" + tm, "NR") for k in range(0, 40, 10)]
        jobs += [(tm, "delta0", "TC_" + tm, k, k + 10) for k in range(0, 30, 10)]
    t0 = time.time()
    with mp.get_context("fork").Pool(a.nproc) as Pp:
        for arg, dt in Pp.imap_unordered(job, jobs, chunksize=1):
            print(arg, f"{dt:.0f} s", flush=True)
    lines = ["DR4PG3 diagnostics (information only; after the calibration lines were seen). " + R.HDR]
    res = {}
    for tm in R.TM:
        lane_P = C.load_task(("P_" + tm, tm, "LC", None, 100, True)); lane_T = C.load_task(("TC_" + tm, tm, "LC", None, 60, False))
        sb = float(np.mean(lane_P["sA"][:40]))
        lane_N = C.load_task(("NR", tm, "LC", None, 200, True))
        for fam, lane, truth in (("P_" + tm, lane_P, 1.0), ("NR", lane_N, 0.0)):
            z = [np.load(os.path.join(DG, f"{tm}_tau0.001_{fam}_{k:03d}.npz")) for k in range(0, 40, 10)]
            A = np.concatenate([q["A"] for q in z])
            res[f"{tm}_{fam}_tau0.001"] = float(np.mean(A))
            sb = float(np.mean(lane["sA"][:40]))
            lines.append(f"  {tm:5s} {fam} skies 0-39 (truth {truth:g}): lane (tau 0.01) mean A {np.mean(lane['A'][:40]):+.4f} "
                         f"({(np.mean(lane['A'][:40]) - truth) / sb:+.2f} sigma-bar); tau 0.001: {np.mean(A):+.4f} "
                         f"({(np.mean(A) - truth) / sb:+.2f}); paired mean change {np.mean(A - lane['A'][:40]):+.4f}")
        z = [np.load(os.path.join(DG, f"{tm}_delta0_TC_{tm}_{k:03d}.npz")) for k in range(0, 30, 10)]
        A = np.concatenate([q["A"] for q in z])
        res[f"{tm}_delta0"] = float(np.mean(A))
        lines.append(f"  {tm:5s} TC skies 0-29: lane mean A {np.mean(lane_T['A'][:30]):+.4f}; companion states shifted like the "
                     f"no-companion state: {np.mean(A):+.4f} (truth 1)")
    lines.append(f"wall {time.time() - t0:.0f} s. " + R.HDR)
    print("\n".join(lines))
    open(os.path.join(R.HERE, "pg3_diag.out"), "w").write("\n".join(lines) + "\n")
    json.dump(res, open(os.path.join(R.HERE, "pg3_diag.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
