#!/usr/bin/env python3
"""DR4CP1 mock skies for one sample and one block of seeds (criteria FROZEN_CRITERIA.md).  POST HOC, information only.

For each seed: DR4SX1's base draws, then one conditioned sky per hypothesis (DR4SX1's conditioned_sky, imported unchanged; for
V its cut_ok replaced in memory by the shell version).  Per sky the statistic is r_b on the 12 bins 0.3-30 kAU (DR4SX1's
fast ratio against DR4SX1's extended thermal model medians) for every frozen cell, the clean set and the whole sample.
Hypotheses: H0, TP6_canonical, TP6_alt, H2_canonical, H2_alt (DR4SR1 / DR4SX1 definitions), CMP and BCMP (this lane).
The per-pair H0 vtilde of the main skies is saved (float32) for the second path.  Output: one npz in the scratch dir.
  CP1_SCR=<scratch> caffeinate -i nice -n 17 python3 -I -B cp1_skies.py --sample U --hyps H0,TP6_canonical --seed0 S --n N --tag T --out F
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cp1_common as K  # noqa: E402
sys.path.pop(0)
SR, SK, CM, nz, wbp = K.SR, K.SK, K.CM, K.nz, K.wbp

ALLH = ["H0", "TP6_canonical", "TP6_alt", "H2_canonical", "H2_alt", "CMP", "BCMP"]
_sk_boost = SK.boost_add


def boost_add(h, c, pool, oi, cu, cx):
    if h in ("CMP", "BCMP"):
        m = (cu < c["prank"]).astype(float)
        bo = np.sqrt(1.0 + K.CMP_MU * m)
        if h == "BCMP":
            bo = bo * SK.gamma_template("TP6_canonical", c, pool, oi)
        return bo, (K.CMP_SIG * m * cx[:, 0], K.CMP_SIG * m * cx[:, 1])
    return _sk_boost(h, c, pool, oi, cu, cx)


SR.boost_add = boost_add


def setup(sample):
    if sample == "V":
        SR.cut_ok = K.cut_ok_shell
    c, star, ex = K.load_nonvel(sample)
    n = ex["n"]
    # RUWE-linked companion probability: RUWE_max percentile rank inside the sample (DR4OF1 term (d)), mean 1/2
    r = np.argsort(np.argsort(ex["ruwe_max"], kind="stable"), kind="stable")
    c["prank"] = (r + 0.5) / n
    cz = np.load(os.path.join(K.EXTS[sample], "stage_G_corr_primary.npz")); cs_ = cz["source_id"]; co = np.argsort(cs_)
    for t, x in (("1", ex["sid1"]), ("2", ex["sid2"])):
        j = co[np.clip(np.searchsorted(cs_[co], x), 0, len(cs_) - 1)]
        have = cs_[j] == x
        star["r_pa" + t] = np.where(have, np.asarray(cz["parallax_pmra_corr"][j], float), 0.0)
        star["r_pd" + t] = np.where(have, np.asarray(cz["parallax_pmdec_corr"][j], float), 0.0)
    del cz, cs_, co
    r1, r2 = star["radial_velocity1"], star["radial_velocity2"]
    has_rv = np.isfinite(r1) | np.isfinite(r2)
    vr_meas = np.where(np.isfinite(r1) & np.isfinite(r2), 0.5 * (r1 + r2), np.where(np.isfinite(r1), r1, np.where(np.isfinite(r2), r2, 0.0)))
    GL = SR.GL
    skX, vtX, _ = SR.SM.extended_model("thermal")
    GL.update(skX=skX, vtX=vtX)
    GL["modmed_W"] = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < wbp.VTCAP)]) for lo, hi in zip(K.EDGES[:-1], K.EDGES[1:])])
    s = c["sep_kAU"]
    lab, names, edges, cnts = K.cells_of(ex, s)
    subsets = {f"cell{i}": lab == i for i in range(len(names))}
    subsets["clean"] = K.clean_mask(ex, s)
    subsets["all"] = np.ones(n, bool)
    GL.update(c=c, star=star, n=n, has_rv=has_rv, vr_meas=vr_meas, L1=nz.chol(star, "1"), L2=nz.chol(star, "2"), subsets=subsets)
    GL["pool_thermal"] = nz.orbit_pool(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1))
    GL["pool_flat"] = SR.orbit_pool_x(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1), ecc="flat")
    for f in SR.FOOTS:
        CM.a5()["solver_m1"](f)
    return c, star, ex, subsets, names


def sky_stat(sk, vt, subsets):
    return {sn: SR.rb_fast(sk, vt, m, SR.GL["modmed_W"], K.EDGES) for sn, m in subsets.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True); ap.add_argument("--hyps", required=True)
    ap.add_argument("--seed0", type=int, required=True); ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--tag", type=int, required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--save_vt", action="store_true")
    a = ap.parse_args()
    hyps = a.hyps.split(",")
    assert all(h in ALLH for h in hyps)
    t0 = time.time()
    c, star, ex, subsets, names = setup(a.sample)
    print(f"setup {a.sample} {time.time() - t0:.0f} s", flush=True)
    out = {f"{sn}|{h}": [] for sn in subsets for h in hyps}
    vts = []
    for k in range(a.n):
        sd = a.seed0 + k
        base = SR.base_draws(sd)
        for h in hyps:
            sk, vt, _ = SR.conditioned_sky(h, base, np.random.default_rng([sd, a.tag, ALLH.index(h)]))
            r = sky_stat(sk, vt, subsets)
            for sn in subsets:
                out[f"{sn}|{h}"].append(r[sn])
            if a.save_vt and h == "H0":
                vts.append(np.stack([sk, vt]).astype(np.float32))
        print(f"  {k + 1}/{a.n} ({time.time() - t0:.0f} s)", flush=True)
    sv = {k: np.array(v) for k, v in out.items()}
    if a.save_vt:
        sv["vt_H0"] = np.array(vts)
    np.savez(a.out, **sv)
    print(f"done {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
