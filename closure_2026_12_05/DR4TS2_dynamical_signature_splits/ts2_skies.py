#!/usr/bin/env python3
"""DR4TS2 mock skies (criteria FROZEN_CRITERIA.md, b49e8c18df, sections 1, 3, 6). Mock skies only: no data vtilde is read.
Checks K1 (hook changes nothing for the registered templates) and K3 (solver / TP6 node = the registered template) first;
a failure stops the lane. Then every family's skies, one part file per sky in work/parts/ (atomic; reruns skip finished
parts), assembled into work/sky_<sample>_<family>.npz (vt, dE, dN as float32).
  caffeinate -i nice -n 17 python3 -I -B ts2_skies.py [--nproc 2]
POST HOC, information only. Registered Gaia DR4 wide-binary label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, os, signal, time
import multiprocessing as mp
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ts2_lib as X  # noqa: E402
sys.path.pop(0)
D, L, PZ, CM = X.D, X.L, X.PZ, X.CM
GL = {}
lines = []


def P(s=""):
    print(s, flush=True); lines.append(s)


def checks():
    res = {}
    # K3: node equality
    mx_bl, mx_tp = 0.0, 0.0
    for t in X.TAGS:
        GLs = GL[t]
        c = GLs["c"]
        pool = GLs["pool_thermal"]
        base = PZ.base_draws(GLs, 12345)
        oi = base["oi_thermal"]
        r3 = CM.r3d_of(c, pool, oi)
        Mt = (c["M1_msun"] + c["M2_msun"]) * X.MSUN
        gs = np.full(len(r3), X.GSUN)
        for foot in X.FOOTS:
            a = CM.boost_of("H2_" + foot, c, pool, oi)
            b = np.sqrt(np.maximum(X.bl_force_boost(foot, r3, Mt, gs), 0.0))
            mx_bl = max(mx_bl, float(np.max(np.abs(a - b))))
            a = X.ORIG_TF(("TP6", foot), c, pool, oi)
            b = X.wbp.gamma_of_y(X.G * Mt / r3 ** 2 / L.A0[foot], L.TP6_GINF[foot], X.tp6_ye(foot, gs))
            mx_tp = max(mx_tp, float(np.max(np.abs(a - b))))
    res["K3_BL_maxdiff"], res["K3_TP6_maxdiff"] = mx_bl, mx_tp
    # K1: hook installed vs not, sky 0 of N, TP6c, BLc (sample U and V)
    eq = 0
    tot = 0
    for t in X.TAGS:
        for fam in ("N", "TP6c", "BLc"):
            X.D.template_factor = X.ORIG_TF
            o1, u1 = X.make_sky(GL[t], t, fam, 0)
            X.install_hook()
            o2, u2 = X.make_sky(GL[t], t, fam, 0)
            tot += 1
            eq += int(np.array_equal(o1["vt"], o2["vt"]) and np.array_equal(o1["dE"], o2["dE"]) and u1 == u2)
    res["K1_equal"], res["K1_total"] = eq, tot
    ok = eq == tot and mx_bl < 1e-10 and mx_tp < 1e-10
    res["pass"] = bool(ok)
    P(f"K1 (hook = unpatched sky_cx, N / TP6c / BLc sky 0, U and V): {eq}/{tot}; K3 node max |diff| BL {mx_bl:.2e}, "
      f"TP6 {mx_tp:.2e}: {'PASS' if ok else 'FAIL'}")
    # information: the field at each pair's position (non-velocity)
    for t in X.TAGS:
        c = GL[t]["c"]
        g = X.gext_at(c["l_gal"], c["b_gal"], c["d_pc"], X.GSUN)
        res[f"gext_over_gsun_{t}"] = [float(np.min(g) / X.GSUN), float(np.median(g) / X.GSUN), float(np.max(g) / X.GSUN)]
        P(f"  g_ext / g_sun over sample {t}: min {res[f'gext_over_gsun_{t}'][0]:.4f}, median {res[f'gext_over_gsun_{t}'][1]:.4f}, "
          f"max {res[f'gext_over_gsun_{t}'][2]:.4f}")
    return res


def job(arg):
    t, fam, k = arg
    part = os.path.join(X.PARTS, f"{t}_{fam}_{k:03d}.npz")
    if os.path.exists(part):
        return arg, 0.0
    t0 = time.time()
    o, u = X.make_sky(GL[t], t, fam, k)
    tmp = part + ".tmp.npz"
    np.savez(tmp, vt=o["vt"].astype(np.float32), dE=o["dE"].astype(np.float32), dN=o["dN"].astype(np.float32), unres=u)
    os.replace(tmp, part)
    return arg, time.time() - t0


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--nproc", type=int, default=2)
    a = ap.parse_args()
    signal.signal(signal.SIGTERM, X.on_sigterm)
    os.makedirs(X.PARTS, exist_ok=True)
    t0 = time.time()
    P("DR4TS2 mock skies (no data vtilde). " + X.HDR)
    P(f"free disk {X.guard('skies')} GB")
    smp, GLx, Q = X.load_samples()
    GL.update(GLx)
    del smp
    T_ = X.T
    T_.model(); CM.a5()
    for foot in X.FOOTS:
        X._solvers(foot); X._ye(foot)
    res = checks()
    json.dump(res, open(os.path.join(X.HERE, "ts2_checks.json"), "w"), indent=1)
    if not res["pass"]:
        open(os.path.join(X.HERE, "ts2_skies.out"), "w").write("\n".join(lines) + "\n")
        raise SystemExit("K1/K3 failed: lane stops")
    X.install_hook()
    jobs = [(t, f, k) for f in X.ORDER for t in X.TAGS for k in range(X.FAMS[f][3])]
    P(f"{len(jobs)} skies; {a.nproc} processes")
    tsum = 0.0
    with mp.get_context("fork").Pool(a.nproc) as Pp:
        for i, (arg, dt) in enumerate(Pp.imap_unordered(job, jobs, chunksize=1)):
            tsum += dt
            if (i + 1) % 25 == 0 or i + 1 == len(jobs):
                print(f"  {i + 1}/{len(jobs)} ({time.time() - t0:.0f} s wall, {tsum:.0f} s cpu in skies)", flush=True)
                if X.free_gb() < 154.0:
                    Pp.terminate()
                    raise SystemExit("free disk below 154 GB: paused; tell the coordinator")
    for f in X.ORDER:
        for t in X.TAGS:
            Z = [np.load(os.path.join(X.PARTS, f"{t}_{f}_{k:03d}.npz")) for k in range(X.FAMS[f][3])]
            out = dict(VT=np.stack([z["vt"] for z in Z]), DE=np.stack([z["dE"] for z in Z]), DN=np.stack([z["dN"] for z in Z]),
                       unres=np.array([int(z["unres"]) for z in Z]))
            tmp = os.path.join(X.WORK, f"sky_{t}_{f}.tmp.npz")
            np.savez(tmp, **out)
            os.replace(tmp, os.path.join(X.WORK, f"sky_{t}_{f}.npz"))
            P(f"  {t} {f}: {len(Z)} skies; unconditioned pairs per sky (mean) {out['unres'].mean():.1f}")
    P(f"wall {time.time() - t0:.0f} s; cpu in skies {tsum:.0f} s. " + X.HDR)
    open(os.path.join(X.HERE, "ts2_skies.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
