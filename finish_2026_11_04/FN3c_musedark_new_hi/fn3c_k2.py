"""FN3c K2 (criteria FROZEN_CRITERIA.md, 1ab9171acd): synthetic only, no real cube byte.

  python3 fn3c_k2.py O     gate: Sigma_HI fixed at each galaxy's PLANTED value (oracle gas), S/N 30, + MUTATE a0 x 2
  python3 fn3c_k2.py OS    information: oracle gas + sigma_0 held at its planted value
  python3 fn3c_k2.py O60   information: oracle gas at S/N 60

Engine, templates, setup and bounds are FN3's; planted Sigma_HI 6.0 x 10^N(0, 0.15) as FN3b. Fresh seeds:
noise 60261207 + id, draws 70261207 + id. Checkpoint per fit; SIGTERM exits 75. kappa = 1/2 FITTED; not theory closed.
"""
import json
import math
import os
import signal
import sys
import time

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
FN3 = os.path.join(HERE, "..", "FN3_musedark_law_refit")
FN3B = os.path.join(HERE, "..", "FN3b_musedark_fixed_hi")
sys.path.insert(0, FN3)
import fn3_common as C  # noqa: E402
import fn3_cube as F  # noqa: E402
from fn3_k2 import bounds, setup  # noqa: E402
from fn3_grade import grade, fmt  # noqa: E402

ARM = sys.argv[1] if len(sys.argv) > 1 else "O"
assert ARM in ("O", "OS", "O60")
SNR = 60.0 if ARM == "O60" else 30.0
OUTJ = os.path.join(HERE, f"fn3c_k2_{ARM}.jsonl")
PRED = {0: -0.302, 1: -0.359, 2: -0.429}   # frozen: L_band (budget_fn3b.json, canonical) x log10 2
STOP = False


def _term(*_):
    global STOP
    STOP = True


signal.signal(signal.SIGTERM, _term)


def one(gid, scen, zmed, N, P15, phot):
    g, z, kpc, logm_sed, mu, cm, geo = setup(gid, N, P15, phot)
    a0 = C.A_FOOT["canonical"] * float(N.band_ratio(z))
    rs = np.random.default_rng(70261207 + gid)
    sighi_true = 6.0 * 10 ** float(rs.normal(0.0, 0.15))
    d_true = 0.0 if scen == "flat" else 0.6 * (z - zmed)
    MH2 = mu * 10 ** logm_sed
    gen = F.Fitter(cm, None, np.ones((25, 25, 25)), F.LawMass(MH2, a0), "law")
    th_true = np.array([geo[k] for k in F.GEO] + [geo["sig0"], logm_sed + d_true, sighi_true])
    m = gen.model(th_true)
    sig = math.sqrt(float(np.sum(m ** 2))) / SNR
    data = m + np.random.default_rng(60261207 + gid).normal(0.0, sig, m.shape)
    var = np.full(m.shape, sig * sig)
    lo, hi = bounds(geo, logm_sed)
    lo, hi = lo[:11], hi[:11]
    th0 = th_true[:11].copy()
    th0[0:3] += rs.normal(0, 0.3, 3)
    th0[3] *= 1 + rs.normal(0, 0.1)
    th0[4] *= 1 + rs.normal(0, 0.1)
    th0[6] += rs.normal(0, 2.0)
    th0[7] += rs.normal(0, 5.0)
    th0[9] = geo["sig0"] * (1 + rs.normal(0, 0.2))
    th0[10] = logm_sed
    if ARM == "OS":   # sigma_0 held at the planted value
        lo[9], hi[9] = geo["sig0"] - 1e-6, geo["sig0"] + 1e-6
        th0[9] = geo["sig0"]
    r1 = F.Fitter(cm, data, var, F.LawMass(MH2, a0), "law", sighi_fixed=sighi_true).fit(th0, lo, hi)
    rec = dict(arm=ARM, gid=gid, scen=scen, z=z, logm_sed=logm_sed, d_true=d_true, sighi_true=sighi_true,
               d_fit=float(r1["x"][10] - logm_sed), sig0_true=geo["sig0"], sig0_fit=float(r1["x"][9]),
               inc_true=geo["inc"], inc_fit=float(r1["x"][6]), chi2_red=r1["chi2_red"])
    if scen == "flat" and ARM == "O":
        lo2 = lo.copy()
        lo2[10] -= 0.5
        rM = F.Fitter(cm, data, var, F.LawMass(MH2, 2 * a0), "law", sighi_fixed=sighi_true).fit(r1["x"], lo2, hi)
        rec["d_fit_mutate"] = float(rM["x"][10] - logm_sed)
    return rec


def main():
    N, P15 = C.Native(), C.planck15()
    phot, _ = C.load_catalogue()
    s = json.load(open(os.path.join(FN3, "fn3_sample.json")))
    third = {gid: int(t) for t, gl in s["thirds"].items() for gid in gl}
    prim = s["primary"]
    zmed = float(np.median([phot[g]["z"] for g in prim]))
    done = {}
    if os.path.exists(OUTJ):
        for ln in open(OUTJ):
            d = json.loads(ln)
            done[(d["gid"], d["scen"])] = d
    t0 = time.time()
    for scen in ("flat", "rising"):
        for gid in prim:
            if (gid, scen) in done:
                continue
            if STOP:
                print("SIGTERM: stopping cleanly")
                sys.exit(75)
            rec = one(gid, scen, zmed, N, P15, phot)
            rec["third"] = third[gid]
            done[(gid, scen)] = rec
            with open(OUTJ, "a") as fh:
                fh.write(json.dumps(rec) + "\n")
            print(f"{ARM} {scen:6s} ID{gid:<5d} z {rec['z']:.3f} true {rec['d_true']:+.3f} fit {rec['d_fit']:+.3f} "
                  f"({time.time() - t0:.0f}s)", flush=True)
    flat = [done[(g, "flat")] for g in prim]
    rise = [done[(g, "rising")] for g in prim]
    budget = json.load(open(os.path.join(FN3B, "budget_fn3b.json")))
    tag = "GATE" if ARM == "O" else "INFORMATION (not a gate)"
    lines = [f"FN3c K2 arm {ARM} [{tag}], N {len(prim)} per scenario, S/N {SNR:.0f}, planted Sigma_HI 6.0 x 10^N(0, 0.15), "
             f"fitted at the planted value" + (", sigma_0 held at planted" if ARM == "OS" else "")]
    out = dict(arm=ARM, snr=SNR, zmed=zmed, bias={}, mutate={})
    ok_a = True
    for t in range(3):
        e = [r["d_fit"] - r["d_true"] for r in flat if r["third"] == t]
        b = float(np.median(e))
        out["bias"][t] = b
        ok_a = ok_a and abs(b) <= 0.07
        lines.append(f"  (a) third {t}: N {len(e)}, median bias {b:+.4f} (line 0.07) -> {'PASS' if abs(b) <= 0.07 else 'FAIL'}")
    sf = float(stats.theilslopes([r["d_fit"] for r in flat], [r["z"] for r in flat])[0])
    sr = float(stats.theilslopes([r["d_fit"] for r in rise], [r["z"] for r in rise])[0])
    ok_b, ok_c = abs(sf) <= 0.10, abs(sr - 0.60) <= 0.10
    lines.append(f"  (b) flat slope {sf:+.4f} (line 0 +- 0.10) -> {'PASS' if ok_b else 'FAIL'}")
    lines.append(f"  (c) rising slope {sr:+.4f} (line 0.60 +- 0.10) -> {'PASS' if ok_c else 'FAIL'}")
    out.update(slope_flat=sf, slope_rising=sr, a=ok_a, b=ok_b, c=ok_c)
    e_all = np.array([r["d_fit"] - r["d_true"] for r in flat])
    lines.append(f"  per-galaxy error (flat): 16-84 % [{np.percentile(e_all, 16):+.3f}, {np.percentile(e_all, 84):+.3f}]")
    ds = np.array([r["sig0_fit"] - r["sig0_true"] for r in flat])
    di = np.array([r["inc_fit"] - r["inc_true"] for r in flat])
    rho = float(stats.spearmanr(e_all, ds)[0]) if ARM != "OS" else float("nan")
    lines.append(f"  (info) median sigma_0 error {np.median(ds):+.2f} km/s, median inc error {np.median(di):+.2f} deg, "
                 f"Spearman(mass error, sigma_0 error) {rho:+.2f}")
    if ARM == "O":
        ok_d = True
        for t in range(3):
            sh = float(np.median([r["d_fit_mutate"] - r["d_fit"] for r in flat if r["third"] == t]))
            out["mutate"][t] = sh
            ok_t = abs(sh - PRED[t]) <= 0.07 and sh <= -0.10
            ok_d = ok_d and ok_t
            lines.append(f"  (d') third {t}: MUTATE a0 x 2 median shift {sh:+.4f} (pred {PRED[t]:+.3f} +- 0.07, bites <= -0.10) "
                         f"-> {'PASS' if ok_t else 'FAIL'}")
        ok_e = True
        for scen, recs in (("flat", flat), ("rising", rise)):
            rows = [dict(z=r["z"], third=r["third"], d=r["d_fit"], valid=True) for r in recs]
            for foot in C.A_FOOT:
                res = grade(rows, budget, foot)
                lines += ["  " + l for l in fmt(res, f"grader on {scen}, {foot} budget")]
                out[f"label_{scen}_{foot}"] = res["label"]
                if scen == "rising" and res["label"] == "BAND CONSISTENT":
                    ok_e = False
        lines.append(f"  (e) power: rising scenario {'not ' if ok_e else ''}labelled BAND CONSISTENT -> {'PASS' if ok_e else 'FAIL'}")
        allok = bool(ok_a and ok_b and ok_c and ok_d and ok_e)
        out.update(d=ok_d, e=ok_e, pass_=allok)
        lines.append(f"Arm O {'PASS: go to the ingredient gate' if allok else 'FAIL: no gas ingredient can decide; NOT DECIDABLE, no real cube read'}")
    lines.append("kappa = 1/2 FITTED; not theory closed.")
    print("\n".join(lines))
    open(os.path.join(HERE, f"fn3c_k2_{ARM}.out"), "w").write("\n".join(lines) + "\n")
    json.dump(out, open(os.path.join(HERE, f"fn3c_k2_{ARM}.json"), "w"), indent=1, default=bool)


if __name__ == "__main__":
    main()
