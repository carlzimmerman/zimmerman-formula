#!/usr/bin/env python3
"""DR4TD2 new mock skies (criteria FROZEN_CRITERIA.md, 263c937920, section 3).  Mock skies only: no data vtilde enters.
Check K3 first (the sky function with no companion and no template equals fa2_lib.sky2 bit for bit on skies 0-3 of each
sample; a failure stops the lane), then the template + population families (T + none, T + HI, T + LO; 26 skies each) and
the companions-only twins HIt / LOt (10 each), one part file per sky in _external_data/dr4td2_work/parts/ (reruns skip
finished parts), assembled into sky_<sample>_<family>.npz.
  caffeinate -i nice -n 17 python3 -I -B td2_skies.py [--nproc 3]
POST HOC, information only.  kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, os, time
import multiprocessing as mp
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import td2_lib as Z  # noqa: E402
sys.path.pop(0)
L, D, PZ, T = Z.L, Z.D, Z.PZ, Z.T
PARTS = os.path.join(Z.WORK, "parts")
GL = {}
lines = []


def P(s=""):
    print(s, flush=True); lines.append(s)


def k3():
    res = {}
    for t in Z.TAGS:
        GLs = GL[t]
        eq = 0
        for k in range(4):
            seed = PZ.SEED_SKY[t] + k
            a = L.sky2(GLs, PZ.base_draws(GLs, seed), np.random.default_rng([seed, 77, 0]), 1.0, 0.0, 0.0, *PZ.WIN[t])
            o, _, _, u = D.sky_cx(GLs, PZ.base_draws(GLs, seed), np.random.default_rng([seed, 77, 0]), *PZ.WIN[t])
            eq += int(np.array_equal(a[0], o["sk"]) and np.array_equal(a[1], o["vt"]) and a[2] == u)
        res[t] = eq
    ok = res["U"] == 4 and res["V"] == 4
    P(f"K3 (sky function, no companion and no template = fa2_lib.sky2 bit for bit, skies 0-3): U {res['U']}/4, V {res['V']}/4: "
      f"{'PASS' if ok else 'FAIL'}")
    return ok, res


def job(arg):
    t, fam, k = arg
    part = os.path.join(PARTS, f"{t}_{fam}_{k:03d}.npz")
    if os.path.exists(part):
        return arg, 0.0
    t0 = time.time()
    o, st, first, u = Z.make_sky2(GL[t], t, fam, k)
    tmp = part + ".tmp.npz"
    np.savez(tmp, vt=o["vt"], sk=o["sk"], unres=u)
    os.replace(tmp, part)
    return arg, time.time() - t0


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--nproc", type=int, default=3)
    a = ap.parse_args()
    os.makedirs(PARTS, exist_ok=True)
    t0 = time.time()
    P("DR4TD2 new mock skies (no data vtilde). " + Z.HDR)
    smp = L.load()
    for t in Z.TAGS:
        _, GL[t] = L.transformed2(smp[t])
    T.model(); D.CM.a5()
    ok, res = k3()
    json.dump(dict(K3=res, passed=ok, families={f: dict(fid=Z.NEWFAM[f], nsky=Z.NSKY_NEW[f]) for f in Z.NEWFAM}),
              open(os.path.join(Z.HERE, "td2_skies.json"), "w"), indent=1)
    if not ok:
        open(os.path.join(Z.HERE, "td2_skies.out"), "w").write("\n".join(lines) + "\n")
        raise SystemExit("K3 failed")
    jobs = [(t, f, k) for f in Z.NEWFAM for t in Z.TAGS for k in range(Z.NSKY_NEW[f])]
    P(f"{len(jobs)} skies; {a.nproc} processes; seeds SEED_TD2 {Z.SEED_TD2} + 1000 fid + k, fid {Z.NEWFAM}")
    tsum = 0.0
    with mp.get_context("fork").Pool(a.nproc) as Pp:
        for i, (arg, dt) in enumerate(Pp.imap_unordered(job, jobs, chunksize=1)):
            tsum += dt
            if (i + 1) % 50 == 0 or i + 1 == len(jobs):
                print(f"  {i + 1}/{len(jobs)} ({time.time() - t0:.0f} s wall, {tsum:.0f} s cpu in skies)", flush=True)
    for f in Z.NEWFAM:
        for t in Z.TAGS:
            zz = [np.load(os.path.join(PARTS, f"{t}_{f}_{k:03d}.npz")) for k in range(Z.NSKY_NEW[f])]
            out = dict(VT=np.stack([z["vt"] for z in zz]), SK=np.stack([z["sk"] for z in zz]), unres=np.array([int(z["unres"]) for z in zz]))
            np.savez(os.path.join(Z.WORK, f"sky_{t}_{f}.npz"), **out)
            P(f"  {t} {f}: {len(zz)} skies; unconditioned pairs per sky (mean) {out['unres'].mean():.1f}")
    P(f"wall {time.time() - t0:.0f} s; cpu in skies {tsum:.0f} s. " + Z.HDR)
    open(os.path.join(Z.HERE, "td2_skies.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
