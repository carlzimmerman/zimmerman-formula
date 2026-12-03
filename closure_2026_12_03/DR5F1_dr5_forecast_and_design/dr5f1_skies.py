#!/usr/bin/env python3
"""DR5F1 mock skies (criteria FROZEN_CRITERIA.md, committed alone first as 7824e80964).  FORECAST from mock skies only.

DR4CP1's sky machinery (cp1_skies.setup, SR.conditioned_sky; imported, never edited) with this lane's in-memory wrappers:
  * error scaling: star parallax errors x f_plx and proper-motion errors x f_pm before the noise Cholesky factors and the
    conditioning cuts are built (DR5 scenarios, PROVISIONAL factors);
  * extra hypotheses BCMPa (TP6_alt x companions), BCMP0 (the BCMP code path with the TP6 factor 1; twin), CMPx (companions
    with 0.200 km/s per axis; stress variant);
  * a companion screen: per sky, a pair is removed at efficiency e if it hosts a companion and its screen draw u < e (nested
    in e); companion-free hypotheses get a pseudo-companion draw of the same RUWE-rank probability.
Per sky and hypothesis: r_b on the 12 bins 0.3-30 kAU for each frozen cell, the clean set (> 4 arcsec), the clean set at
> 2 arcsec, and the whole sample, for every screen level.  The DR4CP1 random streams are kept, so e = 0 skies at DR4 errors
equal DR4CP1's saved skies bit for bit for its hypotheses (gate).
  CP1_SCR=<DR4CP1 scratch> caffeinate -i nice -n 17 python3 -I -B dr5f1_skies.py --sample U --kind twins --err E4 --out F
  CP1_SCR=<...> ... dr5f1_skies.py --sample U --find_tag
kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, os, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4CP1_clean_pairs_rise_test"))
import cp1_common as K  # noqa: E402
import cp1_skies as CS  # noqa: E402  (sets SR.boost_add to DR4CP1's wrapper on import)
sys.path.pop(0)
SR, SK = K.SR, K.SK

ALLH = CS.ALLH + ["BCMPa", "BCMP0", "CMPx"]          # DR4CP1's indices kept: H0 0 ... BCMP 6; new 7, 8, 9
COMP_H = ("CMP", "BCMP", "BCMPa", "BCMP0", "CMPx")
ELEV = (0.0, 0.5, 0.8, 0.95, 1.0)
ERR = {"E4": (1.0, 1.0), "E5c": (0.72, 0.38), "E5w": (0.80, 0.50)}
SEEDS = {"main": 20261223000, "twins": 20261223500}
NSKY = {"main": 64, "twins": 100}
TAG = {"main": 91, "twins": 92}       # DR4CP1's stream tags, found by matching its first saved H0 sky bit for bit (--find_tag)
HYPS = {"main": ["H0", "TP6_canonical", "TP6_alt"],
        "twins": ["H0", "TP6_canonical", "TP6_alt", "CMP", "BCMP", "BCMPa", "BCMP0", "CMPx"]}
_cp1_boost = SR.boost_add          # DR4CP1's wrapper (CMP, BCMP, then DR4SR1 / DR4SX1)
STATE = {}


def boost_add(h, c, pool, oi, cu, cx):
    if h in ("BCMPa", "BCMP0", "CMPx"):
        m = (cu < c["prank"]).astype(float)
        bo = np.sqrt(1.0 + K.CMP_MU * m)
        if h == "BCMPa":
            bo = bo * SK.gamma_template("TP6_alt", c, pool, oi)
        sig = 0.200 if h == "CMPx" else K.CMP_SIG
        out = (bo, (sig * m * cx[:, 0], sig * m * cx[:, 1]))
    else:
        out = _cp1_boost(h, c, pool, oi, cu, cx)
    if h in COMP_H and len(cu) == STATE.get("n", -1):
        STATE["m"] = cu < c["prank"]
    return out


SR.boost_add = boost_add
_load_nonvel = K.load_nonvel


def make_loader(fplx, fpm):
    def load(sample):
        c, star, ex = _load_nonvel(sample)
        for t in ("1", "2"):
            star["parallax_error" + t] = star["parallax_error" + t] * fplx
            star["pmra_error" + t] = star["pmra_error" + t] * fpm
            star["pmdec_error" + t] = star["pmdec_error" + t] * fpm
        return c, star, ex
    return load


def find_tag(sample):
    c, star, ex, subsets, names = CS.setup(sample)
    z = np.load(os.path.join(K.SCR, f"cp1_twins_{sample}.npz"))
    ref = z["all|H0"][0]
    sd = SEEDS["twins"]
    base = SR.base_draws(sd)
    for tag in range(0, 400):
        sk, vt, _ = SR.conditioned_sky("H0", base, np.random.default_rng([sd, tag, 0]))
        r = SR.rb_fast(sk, vt, subsets["all"], SR.GL["modmed_W"], K.EDGES)
        if np.array_equal(r, ref, equal_nan=True):
            print(f"TAG {tag}", flush=True)
            return tag
    print("TAG NOT FOUND", flush=True)
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True)
    ap.add_argument("--kind", default="twins"); ap.add_argument("--err", default="E4")
    ap.add_argument("--tag", type=int, default=None); ap.add_argument("--out", default="")
    ap.add_argument("--find_tag", action="store_true")
    a = ap.parse_args()
    if a.find_tag:
        find_tag(a.sample)
        return
    if a.tag is None:
        a.tag = TAG[a.kind]
    fplx, fpm = ERR[a.err]
    K.load_nonvel = make_loader(fplx, fpm)
    t0 = time.time()
    c, star, ex, subsets, names = CS.setup(a.sample)
    n = ex["n"]
    STATE["n"] = n
    s = c["sep_kAU"]
    inr = (s >= 0.3) & (s < 30.0)
    re_ = np.quantile(ex["ruwe_max"][inr], [1 / 3, 2 / 3]); ge_ = np.quantile(ex["Gfaint"][inr], [1 / 3, 2 / 3])
    subsets["clean2"] = (ex["ruwe_max"] <= re_[0]) & (ex["Gfaint"] <= ge_[0]) & (ex["theta"] > 2.0) & ex["q2_pass"]
    prank = c["prank"]
    print(f"setup {a.sample} {a.err} (f_plx {fplx}, f_pm {fpm}) {time.time() - t0:.0f} s; subsets {list(subsets)}", flush=True)
    hyps = HYPS[a.kind]
    out = {f"{sn}|{h}|e{e}": [] for sn in subsets for h in hyps for e in ELEV}
    ncomp = {h: [] for h in hyps}
    for k in range(NSKY[a.kind]):
        sd = SEEDS[a.kind] + k
        base = SR.base_draws(sd)
        u_scr = np.random.default_rng([sd, a.tag, 98]).random(n)
        for h in hyps:
            STATE.pop("m", None)
            sk, vt, _ = SR.conditioned_sky(h, base, np.random.default_rng([sd, a.tag, ALLH.index(h)]))
            if h in COMP_H:
                m = STATE["m"]
            else:
                m = np.random.default_rng([sd, a.tag, 99, ALLH.index(h)]).random(n) < prank
            ncomp[h].append(int(m.sum()))
            for e in ELEV:
                keep = ~(m & (u_scr < e))
                for sn, msk in subsets.items():
                    out[f"{sn}|{h}|e{e}"].append(SR.rb_fast(sk, vt, msk & keep, SR.GL["modmed_W"], K.EDGES))
        if (k + 1) % 10 == 0:
            print(f"  {k + 1}/{NSKY[a.kind]} ({time.time() - t0:.0f} s)", flush=True)
    sv = {kk: np.array(v) for kk, v in out.items()}
    for h in hyps:
        sv[f"ncomp|{h}"] = np.array(ncomp[h])
    np.savez(a.out, **sv)
    print(f"done {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
