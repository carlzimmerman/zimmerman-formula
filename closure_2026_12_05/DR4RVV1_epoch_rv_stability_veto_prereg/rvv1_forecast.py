#!/usr/bin/env python3
"""DR4RVV1 forecast (criteria sections 5 and 7): mock skies on the real sample's stars through the registered pipeline's copy
(DR4TIA1 machinery), each injected companion's RV curve sampled at mock RVS transits (three scanning cases), the frozen veto
applied, and gamma-hat read on RV-QUIET / RV-ACTIVE / untested subsets. One json per sky in work/sky/.
  caffeinate -i nice -n 17 python3 -I -B rvv1_forecast.py --hyps P0,PDR4 [--k1 24]
Information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane reads.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import argparse, csv, io, json, time
import numpy as np
import rvv1_lib as R

L = R.L
HYPS = {"P0": 0, "PDR4": 1, "PC": 2, "PLO": 3, "PHI": 4, "TBc": 5, "TBa": 6, "TRc": 7, "TRa": 8}
SEED0 = 20261205900
LAST = [None]


class SkyRec(R.SkyRV):
    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        LAST[0] = self


L.Sky = SkyRec  # this process only


def hyp_def(h, sf):
    T = L.T
    if h == "P0":
        return None, None
    if h == "PDR4":
        p = T.pop_of("C"); p["sf"] = sf; return p, None
    if h in ("PC", "PLO", "PHI"):
        return T.pop_of({"PC": "C", "PLO": "LO", "PHI": "HI"}[h]), None
    return None, {"TBc": (1.10, "canonical"), "TBa": (1.10, "alt"), "TRc": (1.1375, "canonical"), "TRa": (1.1575, "alt")}[h]


def fit_rows(header, rows, sel, mods, rng):
    if sel.sum() < 200:
        return {"n": int(sel.sum())}
    path = os.path.join(R.WORK, f"tmp_{os.getpid()}.csv")
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(header)
        for i in np.flatnonzero(sel):
            w.writerow(rows[i])
    fit, gN, vt = L.fit_csv(path, mods, rng)
    os.remove(path)
    m = vt < L.W.VTCAP
    anc = m & (np.log10(gN / L.A0["canonical"]) >= 0.5)
    fit["n"] = int(sel.sum()); fit["med_vt"] = float(np.median(vt[m])); fit["med_vt_anchor_can"] = float(np.median(vt[anc]))
    return fit


def one_sky(h, k, S, pool, mods, sf):
    path = os.path.join(R.WORK, "sky", f"{h}_{k:03d}.json")
    if os.path.exists(path):
        return
    os.makedirs(os.path.dirname(path), exist_ok=True)
    pop, tmpl = hyp_def(h, sf)
    seed = SEED0 + 1000 * HYPS[h] + k
    txt, ki, flow0, out = L.run_sky(S, pool, pop, seed, tmpl)
    sky = LAST[0]
    rdr = list(csv.reader(io.StringIO(txt)))
    header, rows = rdr[0], rdr[1:]
    n = S["n"]
    st = S["st"]
    cs = L.cat_star(*sky.cs)
    grvs_m = R.grvs_est(st["phot_g_mean_mag"] + cs["dG"], st["bp_rp"])
    elig = st["elig"] & (grvs_m < 14.0)
    res = dict(hyp=h, k=k, seed=seed, N=len(ki), cases={})
    rngE = np.random.default_rng([seed, 11])
    for case in ("low", "central", "high"):
        ep = R.mock_epochs(sky, rngE, case, grvs_m, elig)
        status = np.full(2 * n, "NE", dtype=object)
        chi2 = np.full(2 * n, np.nan); dof = np.full(2 * n, np.nan)
        for j in range(2 * n):
            if ep[j] is None:
                continue
            r = R.star_test(*ep[j])
            status[j] = r["status"]; chi2[j] = r.get("chi2_raw", r["chi2"]); dof[j] = r["n"] - 1
        cal = R.calibrate(chi2[np.isfinite(chi2)], dof[np.isfinite(chi2)], grvs_m[np.isfinite(chi2)])
        lab = R.pair_labels(status[:n][ki], status[n:][ki])
        cres = dict(counts={x: int((lab == x).sum()) for x in ("QUIET", "ACTIVE", "NE")}, cal_f=[c[2] for c in cal])
        frng = np.random.default_rng([seed, 21, ("low", "central", "high").index(case)])
        for x in ("QUIET", "ACTIVE", "NE"):
            cres["fit_" + x] = fit_rows(header, rows, lab == x, mods, frng)
        # companion bookkeeping (evaluable stars)
        ev = status != "NE"
        hasc = cs["has"]
        cres["single_eval"] = int((ev & ~hasc).sum()); cres["single_fail"] = int((ev & ~hasc & (status == "FAIL")).sum())
        if "el_Pyr" in cs:
            P_d = cs["el_Pyr"] * 365.25
            K = 2 * np.pi * cs["el_a"] / cs["el_Pyr"] * np.sqrt(np.maximum(1 - cs["el_ci"] ** 2, 0)) / np.sqrt(1 - cs["el_e"] ** 2) \
                * 4.74047 * np.abs(cs["el_fac"])
            sig = R.sigma_ep(grvs_m, R.CASES[case][1])
            m = ev & hasc
            cres["comp"] = dict(logP=np.log10(P_d[m]).round(3).tolist(), q=cs["el_q"][m].round(3).tolist(),
                                K_over_sig=(K[m] / sig[m]).round(3).tolist(), caught=(status[m] == "FAIL").tolist())
        if case == "central":
            # T3: labels shuffled across evaluable stars within 0.5-mag G_RVS bins (two shuffles)
            sh = []
            for s_i in range(2):
                srng = np.random.default_rng([seed, 31, s_i])
                st2 = status.copy()
                b = np.floor(grvs_m * 2).astype(int)
                for bb in np.unique(b[ev]):
                    idx = np.flatnonzero(ev & (b == bb))
                    st2[idx] = st2[srng.permutation(idx)]
                lab2 = R.pair_labels(st2[:n][ki], st2[n:][ki])
                fq = fit_rows(header, rows, lab2 == "QUIET", mods, frng); fa = fit_rows(header, rows, lab2 == "ACTIVE", mods, frng)
                sh.append(dict(q=fq, a=fa))
            cres["shuffle"] = sh
        res["cases"][case] = cres
    L.jdump(res, path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hyps", required=True); ap.add_argument("--k0", type=int, default=0); ap.add_argument("--k1", type=int, default=24)
    a = ap.parse_args()
    t0 = time.time()
    sf = json.load(open(os.path.join(L.HERE, "tia1_calib.json")))["sf_dr4"]
    S = R.load_sample_rv(); pool = L.load_pool(); mods = L.models()
    R.range_table()
    for h in a.hyps.split(","):
        for k in range(a.k0, a.k1):
            if L.stopping():
                print("SIGTERM: stopping cleanly", flush=True); return
            if k % 6 == 0 and L.disk_free_gb() < 154:
                print("disk below 154 GB: stopped", flush=True); return
            one_sky(h, k, S, pool, mods, sf)
            print(f"  {h} {k} ({time.time() - t0:.0f} s)", flush=True)
    print(f"[rvv1_forecast] done ({time.time() - t0:.0f} s). " + R.HDR, flush=True)


if __name__ == "__main__":
    main()
