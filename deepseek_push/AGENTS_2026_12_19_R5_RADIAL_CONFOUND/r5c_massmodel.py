#!/usr/bin/env python3
"""R5c — MASS-MODEL SENSITIVITY of the radial gradient and of the SBeff numbers.

Part A (data): grid over the baryonic normalisation Ud in [0.3,0.7], Ub in [0.5,1.0],
      plus a common rescaling Vbar^2 -> f*Vbar^2, f in [0.5,1.5].
      For each: mean sR, frac>0, SBeff slope (median + outer), radial-corrected slope,
      rmed-SBeff correlation, corr(sR, rmed-rbar).
Part B (calibration): inject a radial M/L gradient into the generator,
      gbar_true = gbar_assumed * (1 + eps*(log10 R - <log10 R>)),  Vobs from the a0-line,
      and find eps that reproduces the observed mean sR (and the observed SBeff slope).
      This answers: how big a radial baryonic error would be needed?
Information only; no gate word; footings never pooled.
"""
import json
import sys

import numpy as np
from scipy import stats

import r5lib as L

NREAL = int(sys.argv[1]) if len(sys.argv) > 1 else 120


def stats_from_rows(rows):
    lsb = np.log10(L.arr(rows, "SBeff"))
    la_med = L.arr(rows, "la_med")
    la_out = L.arr(rows, "la_outer")
    sR = L.arr(rows, "sR")
    rmed = L.arr(rows, "rmed")
    w = rmed - rmed.mean()
    d = dict(n=len(rows),
             sR_mean=float(sR.mean()),
             sR_se=float(sR.std(ddof=1) / np.sqrt(len(sR))),
             sR_sd=float(sR.std(ddof=1)),
             frac_pos=float((sR > 0).mean()))
    for k, v in (("med", la_med), ("outer", la_out)):
        s, se = L.ols(lsb, v)
        d["slope_" + k] = s
        d["se_" + k] = se
    s, se = L.ols(lsb, la_med - sR * w)
    d["slope_corr"] = s
    d["se_corr"] = se
    d["collapse"] = d["slope_med"] - s
    d["r_sR_w"] = float(np.corrcoef(sR, w)[0, 1])
    d["rmed_lsb_r"] = float(np.corrcoef(rmed, lsb)[0, 1])
    return d


def main():
    mst, rec, names = L.load_baseline()
    out = {"grid": {}, "scale": {}, "calibration": {}}

    # ---------- Part A1: Ud, Ub grid ----------
    for ud in (0.3, 0.4, 0.5, 0.6, 0.7):
        for ub in (0.5, 0.7, 1.0):
            rows = L.build_sample(names, mst, ud, ub, nmin=4)
            d = stats_from_rows(rows)
            d.update(ud=ud, ub=ub, n=len(rows))
            out["grid"][f"ud{ud:.1f}_ub{ub:.1f}"] = d
            print("ud %.1f ub %.1f  n %3d  sR %+.3f+-%.3f  med %+.3f  out %+.3f  corr %+.3f"
                  % (ud, ub, d["n"], d["sR_mean"], d["sR_se"], d["slope_med"],
                     d["slope_outer"], d["slope_corr"]))

    # ---------- Part A2: common stellar normalisation Vstar^2 -> f*Vstar^2 ----------
    # (gas is measured, so it is not rescaled: this is a stellar M/L rescaling)
    for f in (0.5, 0.7, 0.85, 1.0, 1.2, 1.5):
        rows = []
        for g in names:
            P = L.read_points(g)
            if P is None:
                continue
            R, Vo, eV, Vg, Vd, Vb, SBd, SBb = P.T
            st = L.gal_stats(R, Vo, eV, Vg, Vd * np.sqrt(f), Vb * np.sqrt(f),
                             SBd, SBb, 0.5, 0.7, nmin=4)
            if st["n"] < 4:
                continue
            r = dict(name=g)
            r.update(st)
            r.update(SBeff=mst[g]["SBeff"])
            rows.append(r)
        d = stats_from_rows(rows)
        d["f"] = f
        out["scale"][f"f{f:.2f}"] = d
        print("f %.2f  n %3d  sR %+.3f+-%.3f  med %+.3f  out %+.3f  corr %+.3f"
              % (f, d["n"], d["sR_mean"], d["sR_se"], d["slope_med"],
                 d["slope_outer"], d["slope_corr"]))

    # ---------- Part B: calibration of a radial M/L gradient ----------
    G = []
    for g in names:
        P = L.read_points(g)
        if P is None:
            continue
        R, Vo, eV, Vg, Vd, Vb, SBd, SBb = P.T
        G.append(dict(R=R, eV=eV, gbar=L.gbars(R, Vg, Vd, Vb), SBeff=mst[g]["SBeff"]))
    rng = np.random.default_rng(7)

    def gen_grad(gbar, R, eps):
        lr = np.log10(R)
        return gbar * (1.0 + eps * (lr - lr.mean()))

    def run(eps, noise=1.0, nreal=1):
        acc = []
        for _ in range(nreal):
            rows = []
            for d in G:
                R, eV = d["R"], d["eV"]
                gb_true = gen_grad(d["gbar"], R, eps)
                gobs = L.vobs_from_a0line(gb_true, L.A0)
                Vo = np.sqrt(gobs * R * L.KPC / 1e6)
                if noise > 0:
                    Vo = Vo + noise * eV * rng.standard_normal(len(Vo))
                a = L.a0eff(L.gobss(R, Vo), d["gbar"])   # estimated with the WRONG (assumed) gbar
                m = (a > 0) & (R > 0) & np.isfinite(a)
                if m.sum() < 4:
                    continue
                lr = np.log10(R[m]); la = np.log10(a[m])
                sR, _ = L.ols(lr, la)
                rows.append(dict(sR=sR, la_med=float(np.median(la)), la_outer=float(la[-1]),
                                 rmed=float(np.median(lr)), SBeff=d["SBeff"]))
            acc.append(stats_from_rows(rows) if len(rows) > 20 else {})
        acc = [a for a in acc if a]
        keys = ("sR_mean", "sR_sd", "frac_pos", "slope_med", "slope_outer", "slope_corr")
        return {k: (float(np.mean([a[k] for a in acc])), float(np.std([a[k] for a in acc], ddof=1)))
                for k in keys}

    for eps in (-0.30, -0.20, -0.15, -0.10, -0.05, 0.0, 0.05, 0.10, 0.20, 0.30):
        r = run(eps, noise=0.0, nreal=1)
        out["calibration"][f"eps{eps:+.2f}"] = {k: v[0] for k, v in r.items()}
        print("eps %+.2f  sR %+.3f  (frac+ %.2f)  med %+.3f  out %+.3f"
              % (eps, r["sR_mean"][0], r["frac_pos"][0], r["slope_med"][0], r["slope_outer"][0]))
    # re-run the best-matching eps with noise to make sure the calibration is not a
    # noiseless artefact
    for eps in (-0.20, -0.15, -0.10):
        r = run(eps, noise=1.0, nreal=40)
        out["calibration"][f"eps{eps:+.2f}_noise1"] = {k: v[0] for k, v in r.items()}
        out["calibration"][f"eps{eps:+.2f}_noise1_sd"] = {k: v[1] for k, v in r.items()}
        print("eps %+.2f noise1  sR %+.3f+-%.3f  med %+.3f  out %+.3f"
              % (eps, r["sR_mean"][0], r["sR_mean"][1], r["slope_med"][0], r["slope_outer"][0]))
    json.dump(out, open("r5c_massmodel.json", "w"), indent=1)


if __name__ == "__main__":
    main()
