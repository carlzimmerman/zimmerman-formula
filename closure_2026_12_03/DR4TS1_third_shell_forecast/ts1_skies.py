#!/usr/bin/env python3
"""DR4TS1 mock skies for a synthetic third shell (POWER FORECAST; no data beyond 500 pc exists in or is read by this script).

The synthetic sample (ts1_model.py: sample-V templates moved to 500 pc - D_out) is run through DR4CP1's machinery unchanged:
DR4SX1's conditioned per-pair skies (sx1_run via sr1_skies, imported, never edited), with the conditioning function's distance
window moved to [500, D_out) in memory (every other condition as DR4UX1's shell version), DR4CP1's statistic (r_b on the 12 bins
0.3-30 kAU, fast ratio against DR4SX1's extended thermal model) per frozen cell (DR4CP1's cells_of on the synthetic sample's own
RUWE and fainter-G terciles), the clean set (DR4CP1's clean_mask), an information clean set at > 2 arcsec, and the whole sample.
Hypotheses: H0, TP6_canonical, TP6_alt (DR4SR1), CMP and BCMP (DR4CP1: companion probability = RUWE percentile rank inside the
sample, 0.100 km/s per axis, mu 0.26; BCMP adds the TP6 canonical boost), and CMPv / BCMPv (this lane, PROVISIONAL): the companion
probability follows the template's RUWE rank in sample V, where RUWE reveals a companion better, while the cells use the
synthetic sample's diluted RUWE.
  caffeinate -i nice -n 10 python3 -I -B ts1_skies.py --syn <npz> --dout 700 --hyps H0,... --seed0 S --n N --tag T --out F
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, os, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4CP1_clean_pairs_rise_test"))
import cp1_common as K  # noqa: E402  (read-only)
sys.path.pop(0)
SR, SK, CM, nz, wbp = K.SR, K.SK, K.CM, K.nz, K.wbp

ALLH = ["H0", "TP6_canonical", "TP6_alt", "CMP", "BCMP", "CMPv", "BCMPv"]
_sk_boost = SK.boost_add
WIN = [500.0, 700.0]


def boost_add(h, c, pool, oi, cu, cx):
    if h in ("CMP", "BCMP", "CMPv", "BCMPv"):
        pr = c["prank"] if h in ("CMP", "BCMP") else c["prankV"]
        m = (cu < pr).astype(float)
        bo = np.sqrt(1.0 + K.CMP_MU * m)
        if h.startswith("B"):
            bo = bo * SK.gamma_template("TP6_canonical", c, pool, oi)
        return bo, (K.CMP_SIG * m * cx[:, 0], K.CMP_SIG * m * cx[:, 1])
    return _sk_boost(h, c, pool, oi, cu, cx)


SR.boost_add = boost_add


def cut_ok_T(o, star):
    """DR4UX1's cut_ok_shell (DR4SX1's cut_ok) with the distance window moved to [500, D_out); nothing else changed."""
    p1, p2 = o["p1"], o["p2"]
    e1, e2 = star["parallax_error1"], star["parallax_error2"]
    with np.errstate(invalid="ignore", divide="ignore"):
        sd = np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2)
        ok = (p1 > 0) & (p2 > 0) & (o["dist"] >= WIN[0]) & (o["dist"] < WIN[1]) & (p1 / e1 >= 40) & (p2 / e2 >= 40)
        ok &= np.abs(1000 / p1 - 1000 / p2) < np.minimum(4 * sd, 8)
        ok &= (o["sep_au"] > 300) & (o["sep_au"] < 100000) & (o["Mt"] > 0.464) & (o["Mt"] < 4.31)
        th = o["th"]
        ok &= np.abs(p1 - p2) / np.hypot(e1, e2) < np.where(th < 4, 6.0, 3.0)
        dmu, sdmu = SR.B.delta_mu_and_sigma(o["dE"], o["dN"], 0.0, 0.0, star["pmra_error1"], star["pmdec_error1"],
                                            star["pmra_error2"], star["pmdec_error2"])
        ok &= dmu < 0.44428 * p1 ** 1.5 * th ** -0.5 + 2 * sdmu
    return ok


def v_ruwe_ranks():
    """RUWE_max of sample V (non-velocity column of its CSV), sorted, for the template percentile rank."""
    with open(os.environ["TS1_CAT_V"]) as f:
        return np.sort(np.array([float(r["ruwe_max"]) for r in csv.DictReader(f)]))


def load_syn(path):
    z = np.load(path)
    c = {k[2:]: z[k] for k in z.files if k.startswith("c_")}
    star = {k[2:]: z[k] for k in z.files if k.startswith("s_")}
    ex = dict(theta=z["theta"], ruwe_max=z["ruwe_max"], ruwe_max_V=z["ruwe_max_V"], Gfaint=z["Gfaint"], q2_pass=z["q2_pass"].astype(bool),
              n=len(c["sep_kAU"]), template=z["template"])
    return c, star, ex


def subsets_of(ex, s):
    lab, names, edges, cnts = K.cells_of(ex, s)
    sub = {f"cell{i}": lab == i for i in range(len(names))}
    sub["clean"] = K.clean_mask(ex, s)
    inr = (s >= 0.3) & (s < 30.0)
    re_ = np.quantile(ex["ruwe_max"][inr], [1 / 3, 2 / 3]); ge_ = np.quantile(ex["Gfaint"][inr], [1 / 3, 2 / 3])
    sub["clean2"] = (ex["ruwe_max"] <= re_[0]) & (ex["Gfaint"] <= ge_[0]) & (ex["theta"] > 2.0) & ex["q2_pass"]
    sub["all"] = np.ones(len(s), bool)
    return sub, names, edges, cnts


def setup(syn, dout):
    WIN[1] = float(dout)
    SR.cut_ok = cut_ok_T
    c, star, ex = load_syn(syn)
    n = ex["n"]
    assert np.all((c["d_pc"] >= 500.0) & (c["d_pc"] < dout)), "synthetic pair outside the window"
    r = np.argsort(np.argsort(ex["ruwe_max"], kind="stable"), kind="stable")
    c["prank"] = (r + 0.5) / n
    vs = v_ruwe_ranks()
    c["prankV"] = (np.searchsorted(vs, ex["ruwe_max_V"], "left") + 0.5 * (np.searchsorted(vs, ex["ruwe_max_V"], "right") -
                                                                          np.searchsorted(vs, ex["ruwe_max_V"], "left"))) / len(vs)
    r1, r2 = star["radial_velocity1"], star["radial_velocity2"]
    has_rv = np.isfinite(r1) | np.isfinite(r2)
    vr_meas = np.where(np.isfinite(r1) & np.isfinite(r2), 0.5 * (r1 + r2), np.where(np.isfinite(r1), r1, np.where(np.isfinite(r2), r2, 0.0)))
    GL = SR.GL
    skX, vtX, _ = SR.SM.extended_model("thermal")
    GL.update(skX=skX, vtX=vtX)
    GL["modmed_W"] = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < wbp.VTCAP)]) for lo, hi in zip(K.EDGES[:-1], K.EDGES[1:])])
    s = c["sep_kAU"]
    subsets, names, edges, cnts = subsets_of(ex, s)
    GL.update(c=c, star=star, n=n, has_rv=has_rv, vr_meas=vr_meas, L1=nz.chol(star, "1"), L2=nz.chol(star, "2"), subsets=subsets)
    GL["pool_thermal"] = nz.orbit_pool(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1))
    GL["pool_flat"] = SR.orbit_pool_x(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1), ecc="flat")
    return c, star, ex, subsets, names


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--syn", required=True); ap.add_argument("--dout", type=float, required=True)
    ap.add_argument("--hyps", required=True); ap.add_argument("--seed0", type=int, required=True); ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--tag", type=int, required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    hyps = a.hyps.split(",")
    assert all(h in ALLH for h in hyps)
    t0 = time.time()
    c, star, ex, subsets, names = setup(a.syn, a.dout)
    print(f"setup {a.syn} ({ex['n']} pairs; cells {names}; mean prank {c['prank'].mean():.3f}, prankV {c['prankV'].mean():.3f}) {time.time() - t0:.0f} s",
          flush=True)
    out = {f"{sn}|{h}": [] for sn in subsets for h in hyps}
    nunres = []
    for k in range(a.n):
        sd = a.seed0 + k
        base = SR.base_draws(sd)
        for h in hyps:
            sk, vt, info = SR.conditioned_sky(h, base, np.random.default_rng([sd, a.tag, ALLH.index(h)]))
            nunres.append(info["n_unresolved"])
            r = {sn: SR.rb_fast(sk, vt, m, SR.GL["modmed_W"], K.EDGES) for sn, m in subsets.items()}
            for sn in subsets:
                out[f"{sn}|{h}"].append(r[sn])
        if (k + 1) % 20 == 0:
            print(f"  {k + 1}/{a.n} ({time.time() - t0:.0f} s); max unresolved {max(nunres)}", flush=True)
    sv = {k: np.array(v) for k, v in out.items()}
    sv["_counts"] = np.array([[int(((subsets[sn]) & (c["sep_kAU"] >= lo) & (c["sep_kAU"] < hi)).sum()) for lo, hi in zip(K.EDGES[:-1], K.EDGES[1:])]
                              for sn in subsets])
    sv["_names"] = np.array(list(subsets))
    sv["_cellnames"] = np.array(names)
    sv["_max_unresolved"] = np.array(max(nunres))
    np.savez(a.out, **sv)
    print(f"done {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
