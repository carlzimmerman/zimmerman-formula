#!/usr/bin/env python3
"""DR4TS2 departures D1 and D2 (DEPARTURES.md, committed alone first). Mock skies only; information only; words unchanged.
D1: K10, BLc, BLa skies k = 12-23 per sample; KA2 (T5) and KA3 on all 24 skies.
D2: for TPxc, TPxa, BLxc, BLxa sky k (k = 0-11), the constant-field template sky with the same seed; paired T5 and T3 differences.
  caffeinate -i nice -n 17 python3 -I -B ts2_extra.py [--nproc 2]
POST HOC, information only. Registered Gaia DR4 wide-binary label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, math, os, signal, time
import multiprocessing as mp
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ts2_lib as X  # noqa: E402
sys.path.pop(0)
PZ, D = X.PZ, X.D
GL = {}
lines = []
PAIRED = {"TPxc": ("TP6", "canonical"), "TPxa": ("TP6", "alt"), "BLxc": ("BL", "canonical"), "BLxa": ("BL", "alt")}


def P(s=""):
    print(s, flush=True); lines.append(s)


def job(arg):
    t, kind, fam, k = arg
    part = os.path.join(X.PARTS, f"{t}_{kind}{fam}_{k:03d}.npz")
    if os.path.exists(part):
        return arg
    if kind == "x":                       # D1: more skies of an existing family
        o, u = X.make_sky(GL[t], t, fam, k)
    else:                                 # D2: the constant-field template with the seed of position family `fam`
        seed = X.sky_seed(t, fam, k)
        base = PZ.base_draws(GL[t], seed)
        srng = np.random.default_rng([seed, 77, 0])
        crng = np.random.default_rng([seed, 500 + X.FAMS[fam][0]])
        o, st, first, u = D.sky_cx(GL[t], base, srng, *PZ.WIN[t], pop=None, crng=crng, sw={}, tmpl=PAIRED[fam])
    tmp = part + ".tmp.npz"
    np.savez(tmp, vt=o["vt"].astype(np.float32), dE=o["dE"].astype(np.float32), dN=o["dN"].astype(np.float32), unres=u)
    os.replace(tmp, part)
    return arg


def ld(t, kind, fam, k):
    z = np.load(os.path.join(X.PARTS, f"{t}_{kind}{fam}_{k:03d}.npz"))
    return z["vt"].astype(float), z["dE"].astype(float), z["dN"].astype(float)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--nproc", type=int, default=2)
    a = ap.parse_args()
    signal.signal(signal.SIGTERM, X.on_sigterm)
    t0 = time.time()
    P("DR4TS2 departures D1, D2 (mock skies only; information only; words unchanged). " + X.HDR)
    P(f"free disk {X.guard('extra'):.1f} GB")
    smp, GLx, Q = X.load_samples()
    GL.update(GLx)
    del smp
    X.CM.a5()
    for foot in X.FOOTS:
        X._solvers(foot); X._ye(foot)
    X.install_hook()
    jobs = [(t, "x", f, k) for f in ("K10", "BLc", "BLa") for t in X.TAGS for k in range(12, 24)]
    jobs += [(t, "p", f, k) for f in PAIRED for t in X.TAGS for k in range(12)]
    with mp.get_context("fork").Pool(a.nproc) as Pp:
        for i, _ in enumerate(Pp.imap_unordered(job, jobs, chunksize=1)):
            if (i + 1) % 24 == 0:
                print(f"  {i + 1}/{len(jobs)} ({time.time() - t0:.0f} s)", flush=True)
    F = json.load(open(os.path.join(X.HERE, "ts2_forecast.json")))
    w, sf = F["weights"], F["sfore"]
    objs = {}
    for t in X.TAGS:
        VR, ER, NR = X.load_family(t, "REF")
        objs[t] = X.build_objs(Q[t], VR, X.cos_psi(ER, NR, Q[t]["pa"][None, :]))

    def stat(t, vt, de, dn):
        return X.stats_all(objs[t], vt, X.cos_psi(de, dn, Q[t]["pa"]))

    def comb(k, sU, sV):
        return w[k]["U"] * sU[k] + w[k]["V"] * sV[k]

    out = {"D1": {}, "D2": {}}
    # D1
    for f in ("K10", "BLc", "BLa"):
        vals = {}
        for t in X.TAGS:
            VT, DE, DN = X.load_family(t, f)
            first = [stat(t, VT[k], DE[k], DN[k]) for k in range(12)]
            more = [stat(t, *ld(t, "x", f, k)) for k in range(12, 24)]
            vals[t] = first + more
        res = {}
        for k in ("T5", "E", "dmed", "T1", "T3"):
            v = np.array([comb(k, vals["U"][i], vals["V"][i]) for i in range(24)])
            res[k] = dict(mean24=float(v.mean()), sem24=float(v.std(ddof=1) / math.sqrt(24)), mean_first12=float(v[:12].mean()),
                          mean_more12=float(v[12:].mean()), sem_first12=float(v[:12].std(ddof=1) / math.sqrt(12)),
                          sem_more12=float(v[12:].std(ddof=1) / math.sqrt(12)))
        out["D1"][f] = res
        r = res["T5"]
        P(f"D1 {f}: T5 24 skies {r['mean24']:+.4f} +- {r['sem24']:.4f} (first 12 {r['mean_first12']:+.4f} +- {r['sem_first12']:.4f}; "
          f"more 12 {r['mean_more12']:+.4f} +- {r['sem_more12']:.4f})")
        r = res["E"]
        P(f"    E 24 skies {r['mean24']:.4f} +- {r['sem24']:.4f} (first 12 {r['mean_first12']:.4f} +- {r['sem_first12']:.4f}; "
          f"more 12 {r['mean_more12']:.4f} +- {r['sem_more12']:.4f}); dmed {res['dmed']['mean24']:+.4f}")
    # D2
    ntot = sum(int(Q[t]["wide"].sum()) for t in X.TAGS)
    for f in PAIRED:
        d = {}
        for t in X.TAGS:
            VT, DE, DN = X.load_family(t, f)
            d[t] = [(stat(t, VT[k], DE[k], DN[k]), stat(t, *ld(t, "p", f, k))) for k in range(12)]
        res = {}
        for k in ("T5", "T3"):
            v = np.array([comb(k, d["U"][i][0], d["V"][i][0]) - comb(k, d["U"][i][1], d["V"][i][1]) for i in range(12)])
            sig = float(v.mean()); sem = float(v.std(ddof=1) / math.sqrt(12))
            s = sf[k]["comb"]
            mag = abs(sig) if abs(sig) >= 2 * sem else abs(sig) + 2 * sem
            res[k] = dict(signal=sig, sem=sem, sep_now=abs(sig) / s, n_now=ntot, upper_bound=bool(abs(sig) < 2 * sem),
                          n_2sigma=ntot * (2 * s / mag) ** 2, n_3sigma=ntot * (3 * s / mag) ** 2,
                          U=float(np.mean([d["U"][i][0][k] - d["U"][i][1][k] for i in range(12)])),
                          V=float(np.mean([d["V"][i][0][k] - d["V"][i][1][k] for i in range(12)])))
            r = res[k]
            P(f"D2 {f} {k}: paired field-gradient signal {sig:+.5f} +- {sem:.5f} (U {r['U']:+.5f}, V {r['V']:+.5f}); "
              f"/ sigma_fore {r['sep_now']:.2f}; pairs for 2 sigma {'>= ' if r['upper_bound'] else ''}{r['n_2sigma']:.3g}, "
              f"3 sigma {'>= ' if r['upper_bound'] else ''}{r['n_3sigma']:.3g} (now {ntot})")
        out["D2"][f] = res
    json.dump(out, open(os.path.join(X.HERE, "ts2_extra.json"), "w"), indent=1)
    P(f"wall {time.time() - t0:.0f} s. " + X.HDR)
    open(os.path.join(X.HERE, "ts2_extra.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
