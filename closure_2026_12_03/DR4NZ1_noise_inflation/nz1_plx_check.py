#!/usr/bin/env python3
"""DR4NZ1 departure D2 (post result, information only): an empirical check of the DR4 formal parallax errors on the catalogue's
own pairs.  The two stars of a bound pair share a parallax to ~1e-3 mas (line-of-sight separation <~ s), far below the formal
errors (~0.013 mas per star), so z = (p1 - p2) / sqrt(e1^2 + e2^2) should have unit width if the formal errors are right.  The
catalogue's consistency cut |d1 - d2| < min(4 sigma, 8 pc) truncates the tails, so the robust width 1.4826 MAD and the fraction
with |z| < 1 (68.3 % for a unit Gaussian; the 4-sigma truncation changes it by < 0.01 %) are quoted.  Parallax only: the
proper-motion errors cannot be checked this way (the orbit moves the stars).  Splits as in nz1_run.py.
Writes nz1_plx_check.json / .out here.  kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import nz1_run as R  # noqa: E402  (its loaders only; nothing is recomputed there)


def main():
    c, st = R.load_inputs()
    z = (st["parallax1"] - st["parallax2"]) / np.hypot(st["parallax_error1"], st["parallax_error2"])
    Mt = c["M1_msun"] + c["M2_msun"]
    Gf = np.maximum(st["phot_g_mean_mag1"], st["phot_g_mean_mag2"])
    sdmu = np.sqrt(0.5 * (st["pmra_error1"] ** 2 + st["pmra_error2"] ** 2 + st["pmdec_error1"] ** 2 + st["pmdec_error2"] ** 2))
    eta = 4.74047 * sdmu * c["d_pc"] / 1000 / (np.sqrt(R.G * Mt * R.MSUN / (c["sep_kAU"] * R.KAU)) / 1e3)
    e1, e2 = np.quantile(eta, [1 / 3, 2 / 3])
    sub = {"all": np.ones(len(z), bool), "mass_low": Mt < R.MSPLIT, "mass_high": Mt >= R.MSPLIT, "G_bright": Gf <= np.median(Gf),
           "G_faint": Gf > np.median(Gf), "eta_t1": eta <= e1, "eta_t2": (eta > e1) & (eta <= e2), "eta_t3": eta > e2}
    out, lines = {}, ["DR4NZ1 D2 parallax-difference width (post result, information only): z = (p1 - p2)/sqrt(e1^2 + e2^2)"]
    rng = np.random.default_rng(3)
    for k, m in sub.items():
        x = z[m]
        w = 1.4826 * np.median(np.abs(x - np.median(x)))
        bw = [1.4826 * np.median(np.abs(y - np.median(y))) for y in (x[rng.integers(0, len(x), len(x))] for _ in range(300))]
        f1 = float(np.mean(np.abs(x) < 1))
        out[k] = dict(n=int(m.sum()), robust_width=float(w), robust_width_err=float(np.std(bw)), frac_abs_lt_1=f1, median=float(np.median(x)))
        lines.append(f"  {k:9s} n {m.sum():5d}: robust width {w:.3f} +- {np.std(bw):.3f}; |z| < 1 for {100 * f1:.1f} % (unit Gaussian 68.3 %); median {np.median(x):+.3f}")
    json.dump(out, open(os.path.join(HERE, "nz1_plx_check.json"), "w"), indent=1)
    open(os.path.join(HERE, "nz1_plx_check.out"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
