#!/usr/bin/env python3
"""DR4TD1 mock skies (criteria FROZEN_CRITERIA.md, 4efa3a75d1, section 2).  Mock skies only: no data vtilde enters anything.
Checks K1, K2, K3 first (a failure stops the lane), then every family's skies, one part file per sky in
_external_data/dr4td1_work/parts/ (reruns skip finished parts), assembled into sky_<sample>_<family>.npz.
  caffeinate -i nice -n 17 python3 -I -B td1_skies.py [--nproc 3]
POST HOC, information only.  kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, os, time
import multiprocessing as mp
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import td1_lib as D  # noqa: E402
sys.path.pop(0)
L, T, PZ = D.L, D.T, D.PZ
PARTS = os.path.join(D.WORK, "parts")
GL = {}
lines = []


def P(s=""):
    print(s, flush=True); lines.append(s)


def checks():
    res = {}
    for t in D.TAGS:
        GLs = GL[t]
        eq = 0
        for k in range(4):
            seed = PZ.SEED_SKY[t] + k
            a = L.sky2(GLs, PZ.base_draws(GLs, seed), np.random.default_rng([seed, 77, 0]), 1.0, 0.0, 0.0, *PZ.WIN[t])
            o, _, _, u = D.sky_cx(GLs, PZ.base_draws(GLs, seed), np.random.default_rng([seed, 77, 0]), *PZ.WIN[t])
            eq += int(np.array_equal(a[0], o["sk"]) and np.array_equal(a[1], o["vt"]) and a[2] == u)
        res[f"K1_{t}"] = eq
        c, star = GLs["c"], GLs["star"]
        G1, G2 = star["phot_g_mean_mag1"], star["phot_g_mean_mag2"]
        eq2 = 0
        for j in range(2):
            a = T.full_state(c, G1, G2, np.arange(GLs["n"]), np.random.default_rng([424242, j]), T.pop_of("C"), False)
            b = D.full_state_x(c, G1, G2, np.arange(GLs["n"]), np.random.default_rng([424242, j]), T.pop_of("C"), {})
            eq2 += int(all(np.array_equal(a[k], b[k]) for k in a))
        res[f"K2_{t}"] = eq2
    rng = np.random.default_rng(7)
    M = rng.uniform(0.5, 4.0, 5000); sk = 10 ** rng.uniform(-0.5, 2, 5000)
    mx = 0.0
    for foot in ("canonical", "alt"):
        a0 = L.A0[foot]
        g1 = L.tp6_factor(M, sk, foot)
        g2 = D.wbp.gamma_of_y(D.G * M * D.MSUN / (sk * D.KAU) ** 2 / a0, L.TP6_GINF[foot], D.wbp.y_extN(a0))
        mx = max(mx, float(np.max(np.abs(g1 - g2))))
    res["K3_maxdiff"] = mx
    ok = res["K1_U"] == 4 and res["K1_V"] == 4 and res["K2_U"] == 2 and res["K2_V"] == 2 and mx < 1e-12
    P(f"K1 (no companion, no template = fa2_lib.sky2 bit for bit, skies 0-3): U {res['K1_U']}/4, V {res['K1_V']}/4; "
      f"K2 (copied star response = tr1_core, 2 draws): U {res['K2_U']}/2, V {res['K2_V']}/2; K3 TP6 max diff {mx:.2e}: "
      f"{'PASS' if ok else 'FAIL'}")
    res["pass"] = ok
    return res


def job(arg):
    t, fam, k = arg
    part = os.path.join(PARTS, f"{t}_{fam}_{k:03d}.npz")
    if os.path.exists(part):
        return arg, 0.0
    t0 = time.time()
    GLs = GL[t]
    o, st, first, u = D.make_sky(GLs, t, fam, k)
    extra = {}
    if st is not None:
        d = GLs["c"]["d_pc"]
        vadd = 4.74047 * np.hypot(st["pm1"][:, 0] - st["pm2"][:, 0], st["pm1"][:, 1] - st["pm2"][:, 1]) * d / 1000
        extra = dict(has=(st["has1"] | st["has2"]), nstar=(st["has1"].astype(np.int8) + st["has2"].astype(np.int8)),
                     res=(st["res1"] | st["res2"]), vadd=vadd.astype(np.float32), f7_0=first["f7"], f8_0=first["f8"],
                     f13_0=first["f13"], has_0=first["has"])
    tmp = part + ".tmp.npz"
    np.savez(tmp, vt=o["vt"], sk=o["sk"], unres=u, **extra)
    os.replace(tmp, part)
    return arg, time.time() - t0


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--nproc", type=int, default=3)
    a = ap.parse_args()
    os.makedirs(PARTS, exist_ok=True)
    t0 = time.time()
    P("DR4TD1 mock skies (no data vtilde). " + D.HDR)
    smp = L.load()
    for t in D.TAGS:
        _, GL[t] = L.transformed2(smp[t])
    T.model(); D.CM.a5()
    res = checks()
    json.dump(res, open(os.path.join(D.HERE, "td1_checks.json"), "w"), indent=1)
    if not res["pass"]:
        open(os.path.join(D.HERE, "td1_skies.out"), "w").write("\n".join(lines) + "\n")
        raise SystemExit("K1/K2/K3 failed")
    order = ["C", "N", "TP6c", "TP6a", "BLc", "BLa", "HI", "LO", "NV", "NR", "DF", "F_lo", "F_hi", "P_lo", "P_hi", "Q_lo", "Q_hi",
             "E_lo", "E_hi"]
    jobs = [(t, f, k) for f in order for t in D.TAGS for k in range(D.NSKY[f])]
    P(f"{len(jobs)} skies; {a.nproc} processes")
    tsum = 0.0
    with mp.get_context("fork").Pool(a.nproc) as Pp:
        for i, (arg, dt) in enumerate(Pp.imap_unordered(job, jobs, chunksize=1)):
            tsum += dt
            if (i + 1) % 25 == 0 or i + 1 == len(jobs):
                print(f"  {i + 1}/{len(jobs)} ({time.time() - t0:.0f} s wall, {tsum:.0f} s cpu in skies)", flush=True)
    for f in order:
        for t in D.TAGS:
            Z = [np.load(os.path.join(PARTS, f"{t}_{f}_{k:03d}.npz")) for k in range(D.NSKY[f])]
            out = dict(VT=np.stack([z["vt"] for z in Z]), SK=np.stack([z["sk"] for z in Z]), unres=np.array([int(z["unres"]) for z in Z]))
            for key in ("has", "nstar", "res", "vadd", "f7_0", "f8_0", "f13_0", "has_0"):
                if key in Z[0].files:
                    out[key] = np.stack([z[key] for z in Z])
            np.savez(os.path.join(D.WORK, f"sky_{t}_{f}.npz"), **out)
            P(f"  {t} {f}: {len(Z)} skies; unconditioned pairs per sky (mean) {out['unres'].mean():.1f}")
    P(f"wall {time.time() - t0:.0f} s; cpu in skies {tsum:.0f} s. " + D.HDR)
    open(os.path.join(D.HERE, "td1_skies.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
