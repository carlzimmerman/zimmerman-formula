#!/usr/bin/env python3
"""DR4FM1 mock skies (criteria section 6).  Each sky = U sky k + V sky k; stores the 96 frozen statistics (and, for REP /
REPD, the per-pair vtilde and ruwe_max).  Chunked, atomic, resumable, SIGTERM-safe, disk-guarded.
Usage: fm1_skies.py FAMILY [--worker i --nw n] [--k0 a --k1 b]
FAMILY in DES, TPL_<T>, REP, M0, MHI, MLO, MMS, MND, MP_<T>, REPD, K0.
POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fm1_lib as F  # noqa: E402

NDES = 900
NTPL = 64
NFAM = {"REP": 48, "M0": 30, "MHI": 15, "MLO": 15, "MMS": 15, "MND": 15, "MP": 16, "REPD": 48, "K0": 8}
THETA_M0 = dict(f=1.0, muP=5.03, gq=0.0, bbl=0.2, ms=0.958, zp=0.036, alpha=1.39, es=1.1, nd=0.01)
TLIST = list(F.TEMPLATES.keys())
DISK_FLOOR = 154.0


def outdir():
    p = os.path.join(F.WORK, "stats")
    os.makedirs(p, exist_ok=True)
    return p


def job(fam, k):
    """(seed family, seed k, nu, pop, tmpl, plant_nd_d, keep_vt)."""
    pop = None; tmpl = None; plant = 0.0; keep = False
    if fam == "DES" or fam.startswith("TPL_"):
        th = F.design_points(NDES)[k]
        nu = F.nu_of(th)
        sf, sk = "DES", k
        if fam.startswith("TPL_"):
            tmpl = fam[4:]
    elif fam in ("REP", "M0", "MHI", "MLO", "MMS", "MND") or fam.startswith("MP_"):
        nu = dict(THETA_M0)
        sf, sk = (fam, k) if not fam.startswith("MP_") else ("MP", 100 * TLIST.index(fam[3:]) + k)
        if fam == "MHI":
            pop = dict(F.T.pop_of("HI"))
        if fam == "MLO":
            pop = dict(F.T.pop_of("LO"))
        if fam == "MMS":
            nu["ms"] = 1.04
        if fam == "MND":
            plant = 0.04
        if fam.startswith("MP_"):
            tmpl = fam[3:]
        keep = fam == "REP"
    elif fam == "REPD":
        fit = json.load(open(os.path.join(F.WORK, "fit_train_data.json")))
        nu = {k_: float(v) for k_, v in fit["theta_hat"].items()}
        sf, sk = "REP", 100 + k
        keep = True
    else:
        raise ValueError(fam)
    return sf, sk, nu, pop, tmpl, plant, keep


def run_one(cf, fam, k):
    sf, sk, nu, pop, tmpl, plant, keep = job(fam, k)
    vt, rw, has, unres = {}, {}, {}, {}
    for t in F.TAGS:
        vt[t], rw[t], has[t], unres[t] = F.sky(cf[t], t, F.sky_seed(sf, t, sk), nu, pop=pop, tmpl=tmpl, plant_nd_d=plant)
    S = F.all_stats(cf, vt, rw)
    meta = dict(fam=fam, k=k, nu=nu, tmpl=tmpl, plant=plant, pop=pop,
                unresolved={t: unres[t] for t in F.TAGS},
                comp_share_close={t: float(has[t][cf[t]["close"]].mean()) for t in F.TAGS},
                comp_share_wide={t: float(has[t][cf[t]["wide"]].mean()) for t in F.TAGS})
    arrs = dict(S=S, meta=np.array(json.dumps(meta)))
    if keep:
        for t in F.TAGS:
            arrs["vt_" + t] = vt[t]; arrs["rw_" + t] = rw[t]
    F.atomic_save(os.path.join(outdir(), f"{fam}_{k:04d}.npz"), **arrs)


def run_k0(cf, k):
    """K0: the neutral copy vs td1_lib.sky_cx (central population f = 1), medians of x per distance slice, window and wide."""
    D, PZ, nz, SX = F.D, F.PZ, F.nz, F.SX
    if "thermal" not in PZ.POOLS:
        PZ.POOLS["thermal"] = nz.orbit_pool(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1))
        PZ.POOLS["flat"] = SX.orbit_pool_x(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1), ecc="flat")
    neutral = dict(f=1.0, muP=5.03, gq=0.0, bbl=0.0, ms=1.0, zp=0.0, alpha=1.0, es=1.0, nd=0.0)
    res = {}
    for t in F.TAGS:
        g = cf[t]
        GLs = dict(c=g["c"], star=g["star"], L1=g["L1"], L2=g["L2"], n=g["n"], has_rv=g["has_rv"], vr_meas=g["vr_meas"],
                   pool_thermal=PZ.POOLS["thermal"], pool_flat=PZ.POOLS["flat"])
        seed = F.sky_seed("DES", t, 9000 + k)
        base = PZ.base_draws(GLs, seed)
        o, st, first, u = D.sky_cx(GLs, base, np.random.default_rng([seed, 77, 0]), *PZ.WIN[t], pop=F.T.pop_of("C"),
                                   crng=np.random.default_rng([seed, 500]))
        vt_td1 = np.asarray(o["vt"], float)
        vt_fm1 = F.sky(g, t, seed + 500_000, neutral, pop=dict(F.T.pop_of("C")))[0].astype(float)
        for lab, v in (("td1", vt_td1), ("fm1", vt_fm1)):
            for win in ("close", "wide"):
                d = g["c"]["d_pc"]
                for j, (a, b) in enumerate(F.DSL):
                    m = g[win] & (d >= a) & (d < b) & (v > 0) & (v < F.VTCAP)
                    if m.sum() >= 10:
                        res[f"{lab}_{win}_{j}"] = float(np.median(np.log(v[m])))
    F.atomic_save(os.path.join(outdir(), f"K0_{k:04d}.npz"), meta=np.array(json.dumps(res)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fam")
    ap.add_argument("--worker", type=int, default=0)
    ap.add_argument("--nw", type=int, default=1)
    ap.add_argument("--k0", type=int, default=0)
    ap.add_argument("--k1", type=int, default=None)
    ap.add_argument("--max", type=int, default=10**9, help="exit after this many skies (memory: a fresh process per chunk)")
    a = ap.parse_args()
    F.install_sigterm()
    fam = a.fam
    n = NDES if fam == "DES" else NTPL if fam.startswith("TPL_") else NFAM["MP"] if fam.startswith("MP_") else NFAM[fam]
    k1 = n if a.k1 is None else min(a.k1, n)
    cf = F.load_config()
    todo = [k for k in range(a.k0, k1) if k % a.nw == a.worker]
    if fam != "K0":
        # sort by alpha so that the pool cache is reused
        if fam == "DES" or fam.startswith("TPL_"):
            th = F.design_points(NDES)
            todo.sort(key=lambda k: th[k, F.PNAMES.index("alpha")])
    log = open(os.path.join(F.WORK, f"skies_{fam}_w{a.worker}.log"), "a")
    t0 = time.time(); done = 0
    for k in todo:
        if F.stopping():
            print(f"SIGTERM: stopping cleanly after {done} skies", file=log, flush=True)
            return
        if os.path.exists(os.path.join(outdir(), f"{fam}_{k:04d}.npz")):
            continue
        fd = F.free_disk_gb()
        if fd < DISK_FLOOR:
            print(f"PAUSE: free disk {fd:.1f} GB < {DISK_FLOOR}; stopping", file=log, flush=True)
            return
        ts = time.time()
        if fam == "K0":
            run_k0(cf, k)
        else:
            run_one(cf, fam, k)
        done += 1
        if done >= a.max:
            print(f"CHUNK END after {done} skies, rss {F.rss_gb():.2f} GB", file=log, flush=True)
            return
        print(f"{fam} k={k} {time.time() - ts:.1f}s rss={F.rss_gb():.2f}GB disk={fd:.1f}GB", file=log, flush=True)
    print(f"DONE {fam} worker {a.worker}: {done} skies in {time.time() - t0:.0f}s, rss {F.rss_gb():.2f} GB", file=log, flush=True)


if __name__ == "__main__":
    main()
