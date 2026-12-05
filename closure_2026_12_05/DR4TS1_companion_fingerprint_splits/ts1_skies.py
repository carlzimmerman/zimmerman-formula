#!/usr/bin/env python3
"""DR4TS1 mock skies (criteria FROZEN_CRITERIA.md, 2fed88a0a8, section 3).  Mock skies only: no data vtilde is formed here.
Checks K1 (REF = DR4PZ1's stored H0 skies) and K2 (sky_y = td1_lib.sky_cx bit for bit) first; a failure stops the lane.
One part file per sky in work/parts/ (atomic; reruns skip finished parts); SIGTERM exits cleanly between skies.
  caffeinate -i nice -n 17 python3 -I -B ts1_skies.py --tag U [--nproc 2]
POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, os, shutil, signal, time
import multiprocessing as mp
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ts1_lib as Y  # noqa: E402
sys.path.pop(0)
L, PZ, D = Y.L, Y.PZ, Y.D
PARTS = os.path.join(Y.WORK, "parts")
GL = {}
STOP = {"flag": False}
lines = []


def P(s=""):
    print(s, flush=True); lines.append(s)


def free_gb():
    st = os.statvfs(Y.HERE)
    return st.f_bavail * st.f_frsize / 1e9


def checks(t):
    GLs = GL["GLs"]
    res = {}
    z = np.load(PZ.SKY_IN[t])
    k1 = 0
    for k in range(64):
        o, _, u = Y.make_sky(GLs, t, "REF", k)
        k1 += int(np.array_equal(o["sk"].astype(np.float32), z["H0_s"][k]) and np.array_equal(o["vt"].astype(np.float32), z["H0_v"][k]))
        save_part(t, "REF", k, o, None, u)
    res["K1"] = k1
    k2 = 0
    for pop in (None, "C"):
        for k in range(2):
            seed = 424200 + k
            pp = None if pop is None else D.T.pop_of(pop)
            a = D.sky_cx(GLs, PZ.base_draws(GLs, seed), np.random.default_rng([seed, 77, 0]), *PZ.WIN[t], pop=pp,
                         crng=np.random.default_rng([seed, 5]))
            b = Y.sky_y(GLs, PZ.base_draws(GLs, seed), np.random.default_rng([seed, 77, 0]), *PZ.WIN[t], pop=pp,
                        crng=np.random.default_rng([seed, 5]))
            same = np.array_equal(a[0]["vt"], b[0]["vt"]) and np.array_equal(a[0]["sk"], b[0]["sk"]) and a[3] == b[2]
            if pop is not None:
                same = same and np.array_equal(a[1]["fail"], b[1]["fail"]) and np.array_equal(a[1]["dG1"], b[1]["dG1"])
            k2 += int(same)
    res["K2"] = k2
    res["pass"] = (k1 == 64) and (k2 == 4)
    P(f"[{t}] K1 REF skies = DR4PZ1 stored H0 skies (s, vtilde, float32): {k1}/64; K2 sky_y = td1_lib.sky_cx bit for bit "
      f"(2 no-companion + 2 population-C skies): {k2}/4 -> {'PASS' if res['pass'] else 'FAIL'}")
    return res


def save_part(t, fam, k, o, st, u, extra=None):
    part = os.path.join(PARTS, f"{t}_{fam}_{k:03d}.npz")
    if os.path.exists(part):
        return
    d = dict(vt=o["vt"], sk=o["sk"], dist=o["dist"], unres=u)
    if extra:
        d.update(extra)
    tmp = part + ".tmp.npz"
    np.savez(tmp, **d)
    os.replace(tmp, part)


def job(arg):
    t, fam, k = arg
    if STOP["flag"]:
        return arg, -1.0
    part = os.path.join(PARTS, f"{t}_{fam}_{k:03d}.npz")
    if os.path.exists(part):
        return arg, 0.0
    t0 = time.time()
    GLs = GL["GLs"]
    o, st, u = Y.make_sky(GLs, t, fam, k, mt_leak=GL.get("mt_leak"))
    star = GLs["star"]
    g1, g2 = star["phot_g_mean_mag1"].copy(), star["phot_g_mean_mag2"].copy()
    extra = {}
    if st is not None:
        g1 = g1 + st["dG1"]; g2 = g2 + st["dG2"]
        extra.update(nss1=st["nss1"], nss2=st["nss2"], has1=st["has1"], has2=st["has2"])
    extra.update(g1=g1, g2=g2)
    if t == "U" and fam != "REF":
        rng = np.random.default_rng([Y.sky_seed(t, fam, k), 900])
        if st is None:
            S1, S2 = Y.mock_S(GL["pin"], None, None, rng)
        else:
            S1, S2 = Y.mock_S(GL["pin"], st["pm1"] - st["pm3_1"], st["pm2"] - st["pm3_2"], rng)
        extra.update(S1=S1.astype(np.float32), S2=S2.astype(np.float32))
    save_part(t, fam, k, o, st, u, extra)
    return arg, time.time() - t0


def _term(sig, frm):
    STOP["flag"] = True


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--tag", required=True); ap.add_argument("--nproc", type=int, default=2)
    a = ap.parse_args()
    t = a.tag
    signal.signal(signal.SIGTERM, _term)
    os.makedirs(PARTS, exist_ok=True)
    t0 = time.time()
    P(f"DR4TS1 mock skies, sample {t} (no data vtilde formed). " + Y.HDR)
    fg = free_gb()
    P(f"  free disk {fg:.1f} GB")
    if fg < 154:
        raise SystemExit("disk below 154 GB: paused")
    smp = L.load()
    sm = smp[t]
    _, GL["GLs"] = L.transformed2(sm)
    D.T.model(); D.CM.a5()
    if t == "U":
        GL["pin"] = Y.pair_inputs(sm, t)
    GL["mt_leak"] = Y.leak_masses(sm)
    del smp
    res = checks(t)
    json.dump(res, open(os.path.join(Y.HERE, f"ts1_checks_{t}.json"), "w"), indent=1)
    if not res["pass"]:
        open(os.path.join(Y.HERE, f"ts1_skies_{t}.out"), "w").write("\n".join(lines) + "\n")
        raise SystemExit("K1/K2 failed")
    order = ["N", "C", "Tc1", "Ta1", "Tc2", "Ta2", "HI", "LO", "LEAK"]
    jobs = [(t, f, k) for f in order for k in range(Y.NSKY[t][f])]
    P(f"  {len(jobs)} skies (+64 REF done in K1); {a.nproc} processes")
    tsum, done = 0.0, 0
    with mp.get_context("fork").Pool(a.nproc) as Pp:
        for i, (arg, dt) in enumerate(Pp.imap_unordered(job, jobs, chunksize=1)):
            if dt < 0:
                continue
            tsum += dt; done += 1
            if (i + 1) % 20 == 0 or i + 1 == len(jobs):
                fg = free_gb()
                print(f"  {i + 1}/{len(jobs)} ({time.time() - t0:.0f} s wall, {tsum:.0f} s cpu in skies; free disk {fg:.1f} GB)", flush=True)
                if fg < 154:
                    P("  disk below 154 GB: pausing (rerun resumes)")
                    Pp.terminate(); break
            if STOP["flag"]:
                P("  SIGTERM: stopping cleanly (rerun resumes)")
                Pp.terminate(); break
    P(f"  wall {time.time() - t0:.0f} s; cpu in skies {tsum:.0f} s; skies made this run {done}. " + Y.HDR)
    open(os.path.join(Y.HERE, f"ts1_skies_{t}.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
