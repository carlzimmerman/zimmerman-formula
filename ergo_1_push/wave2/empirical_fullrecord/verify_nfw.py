#!/usr/bin/env python3
"""Independent per-galaxy NFW profile at the reported global parameters.

The primary independent verifier covers the algebraic kernels.  NFW has two
extra per-galaxy parameters, so this script profiles (distance, inclination,
log10 V200, log10 c) independently for each galaxy with the second parser and
independent NFW/enclosed-mass formulas.  It checks the halo arithmetic and the
per-galaxy optimum at the reported global M/L and error floor; it is not a new
cosmological fit and does not move any gate.

Usage: python3 -B verify_nfw.py [results.json]
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fullrecord as FR  # noqa: E402
import verify_fullrecord as VR  # noqa: E402

G = FR.G
KPC = FR.KPC
H0_S = FR.H0_S
M_SUN = FR.M_SUN


def f_nfw(y):
    y = np.asarray(y, dtype=float)
    out = np.empty_like(y)
    small = y < 1e-3
    if np.any(small):
        z = y[small]
        out[small] = z * z * (0.5 - z * (2.0 / 3.0) + z * z * 0.75)
    if np.any(~small):
        z = y[~small]
        out[~small] = np.log1p(z) - z / (1.0 + z)
    return out


def mean_logc(log_v200):
    v_ms = 10.0 ** log_v200 * 1e3
    m200 = v_ms ** 3 / (10.0 * G * H0_S) / M_SUN
    log_m = math.log10(m200)
    return 0.905 - 0.101 * (log_m - 12.0 + math.log10(0.674))


def profile_galaxy(d, meta, theta, starts=2):
    R = np.asarray(d[:, 0], dtype=float)
    Vobs = np.asarray(d[:, 1], dtype=float)
    errv = np.asarray(d[:, 2], dtype=float)
    v2g = d[:, 3] * np.abs(d[:, 3])
    v2d = d[:, 4] * np.abs(d[:, 4])
    v2b = d[:, 5] * np.abs(d[:, 5])
    Ud, Ub, Ug, s = theta
    v2 = np.maximum(Ug * v2g + Ud * v2d + Ub * v2b, 0.0)
    inc0 = float(meta["Inc"])
    e_inc = float(meta["eInc"])
    sig_t = math.log10(1.0 + float(meta["eD"]) / max(float(meta["D"]), 1e-6))
    sig_t = sig_t if sig_t > 0.0 else 1e-6
    sin0 = math.sin(math.radians(inc0))
    sig2 = errv ** 2 + s ** 2

    def components(p):
        t, inc, lv, lc = p
        dist = 10.0 ** t
        v200 = 10.0 ** lv * 1e3
        c = 10.0 ** lc
        r200 = v200 / (10.0 * H0_S)
        y = np.maximum(c * (dist * R * KPC) / r200, 1e-30)
        fc = float(f_nfw(np.array([c]))[0])
        vn2 = v200 ** 2 * c * (f_nfw(y) / y) / fc / 1e6
        vb2 = dist * v2
        vpred = np.sqrt(np.maximum(vb2 + vn2, 0.0)) * (
            math.sin(math.radians(inc)) / sin0)
        return vpred

    def resid(p):
        t, inc, lv, lc = p
        r_data = (Vobs - components(p)) / np.sqrt(sig2)
        r_prior = np.array([
            t / sig_t,
            (inc - inc0) / e_inc,
            (lv - 1.9) / 0.4,
            (lc - mean_logc(lv)) / 0.11,
        ])
        return np.concatenate([r_data, r_prior])

    lo = np.array([-5.0 * sig_t, 5.0, math.log10(10.0), math.log10(1.0)])
    hi = np.array([5.0 * sig_t, 90.0, math.log10(1600.0), math.log10(30.0)])
    x_starts = [np.array([0.0, inc0, 1.9, mean_logc(1.9)])]
    if starts > 1:
        x_starts.append(np.array([0.0, inc0, 2.2, mean_logc(2.2)]))
    best = None
    for x0 in x_starts:
        x0 = np.clip(x0, lo + 1e-9, hi - 1e-9)
        fit = least_squares(resid, x0, bounds=(lo, hi), x_scale="jac",
                            ftol=1e-12, xtol=1e-12, gtol=1e-12, max_nfev=3000)
        if best is None or np.sum(fit.fun ** 2) < np.sum(best.fun ** 2):
            best = fit
    r = resid(best.x)
    n = len(R)
    return {
        "chi2_data": float(np.sum(r[:n] ** 2)),
        "chi2_prior": float(np.sum(r[n:] ** 2)),
        "t": float(best.x[0]), "inc": float(best.x[1]),
        "log10_v200": float(best.x[2]), "log10_c": float(best.x[3]),
        "success": bool(best.success),
    }


def main(argv=None):
    path = Path(argv[1]) if argv and len(argv) > 1 else HERE / "results.json"
    res = json.loads(path.read_text())
    gals = {g["name"]: g for g in VR.sample2()}
    out = {"note": "independent per-galaxy NFW profile at reported globals", "footings": {}}
    for fname, block in res.get("footings", {}).items():
        entry = block["models"]["nfw"]
        bf = entry["best_fit"]
        theta = (bf["upsilon_d"], bf["upsilon_b"], bf["upsilon_g"], bf["s_kms"])
        rows = {}
        total_data = 0.0
        total_prior = 0.0
        worst = (0.0, None)
        for name in block.get("sample_names", res["sample"]["baseline_names"]):
            g = gals[name]
            r = profile_galaxy(g["d"], g["meta"], theta)
            rows[name] = r
            total_data += r["chi2_data"]
            total_prior += r["chi2_prior"]
            if r["chi2_data"] > worst[0]:
                worst = (r["chi2_data"], name)
        # The primary total also includes the three global M/L prior rows.
        total_prior += ((math.log10(theta[0]) - math.log10(0.5)) / 0.1) ** 2
        total_prior += ((math.log10(theta[1]) - math.log10(0.7)) / 0.1) ** 2
        total_prior += ((math.log10(theta[2]) - 0.0) / 0.04) ** 2
        out["footings"][fname] = {
            "reported_chi2_data": entry["chi2_data"],
            "reported_chi2_prior": entry["chi2_prior"],
            "independent_chi2_data_at_reported_globals": total_data,
            "independent_chi2_prior": total_prior,
            "rel_diff_chi2_data": abs(total_data - entry["chi2_data"]) / max(entry["chi2_data"], 1.0),
            "rel_diff_chi2_prior": abs(total_prior - entry["chi2_prior"]) / max(abs(entry["chi2_prior"]), 1.0),
            "worst_galaxy": worst[1],
            "worst_galaxy_chi2": worst[0],
            "all_success": all(r["success"] for r in rows.values()),
            "per_galaxy": rows,
        }
        print(fname, "reported", entry["chi2_data"], "independent", total_data,
              "rel", out["footings"][fname]["rel_diff_chi2_data"])
    (HERE / "verification_nfw.json").write_text(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))