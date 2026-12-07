"""MDS1 (criteria MDS1_CRITERIA.md, effa9a2c55): dispersion lane, synthetic only; no real cube byte.

  python3 mds1.py ARM    ARM in D1 D2 D12 D4 ADS2 ADS12 ADF1
D1 population sigma_0 prior N(30, 10); D2 v22/sigma_0 >= 2.0 subsample, sigma_0 free; D12 both; D4 (information)
per-galaxy sigma_0 prior truth + N(0, 5), width 5. ADS2 / ADS12 / ADF1: flat only, truth drift x 1.3, fitted 1.0, with
D2 / D12 / D1's sample and sigma_0 treatment and the same seeds. Realistic gas: planted 6.0 x 10^N(0, 0.15), fitted 6.0.
FN3's engine, setup and bounds. Checkpoint per fit; SIGTERM exits 75. kappa = 1/2 FITTED; not theory closed.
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
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
FN3 = os.path.join(REPO, "finish_2026_11_04", "FN3_musedark_law_refit")
FN3B = os.path.join(REPO, "finish_2026_11_04", "FN3b_musedark_fixed_hi")
sys.path.insert(0, FN3)
import fn3_common as C  # noqa: E402
import fn3_cube as F  # noqa: E402
from fn3_k2 import bounds, setup  # noqa: E402
from fn3_grade import grade, fmt  # noqa: E402

ARM = sys.argv[1]
CFG = {  # sample, prior, scenarios, truth drift
    "D1": ("all", "pop", ("flat", "rising"), 1.0), "D2": ("rot", None, ("flat", "rising"), 1.0),
    "D12": ("rot", "pop", ("flat", "rising"), 1.0), "D4": ("all", "ind5", ("flat", "rising"), 1.0),
    "ADS2": ("rot", None, ("flat",), 1.3), "ADS12": ("rot", "pop", ("flat",), 1.3), "ADF1": ("all", "pop", ("flat",), 1.3)}
SAMPLE, PRIOR, SCENS, DRIFT_TRUE = CFG[ARM]
GATE = ARM in ("D1", "D2", "D12")
LEVER = {0: -0.302, 1: -0.359, 2: -0.429}   # information only
SIGHI = 6.0
OUTJ = os.path.join(HERE, f"mds1_{ARM}.jsonl")
STOP = False


def _term(*_):
    global STOP
    STOP = True


signal.signal(signal.SIGTERM, _term)


class PriorFitter(F.Fitter):
    def __init__(self, *a, mu=None, width=None, **k):
        super().__init__(*a, **k)
        self.pmu, self.pw = mu, width

    def resid(self, th):
        r = super().resid(th)
        if self.pmu is None:
            return r
        return np.append(r, (th[9] - self.pmu) / self.pw)


def one(gid, scen, zmed, N, P15, phot):
    g, z, kpc, logm_sed, mu, cm, geo = setup(gid, N, P15, phot)
    a0 = C.A_FOOT["canonical"] * float(N.band_ratio(z))
    rs = np.random.default_rng(90261207 + gid)
    sighi_true = SIGHI * 10 ** float(rs.normal(0.0, 0.15))
    d_true = 0.0 if scen == "flat" else 0.6 * (z - zmed)
    MH2 = mu * 10 ** logm_sed
    gen = F.Fitter(cm, None, np.ones((25, 25, 25)), F.LawMass(MH2, a0), "law", drift_scale=DRIFT_TRUE)
    th_true = np.array([geo[k] for k in F.GEO] + [geo["sig0"], logm_sed + d_true, sighi_true])
    m = gen.model(th_true)
    sig = math.sqrt(float(np.sum(m ** 2))) / 30.0
    data = m + np.random.default_rng(80261207 + gid).normal(0.0, sig, m.shape)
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
    if PRIOR == "pop":
        pm, pw = 30.0, 10.0
    elif PRIOR == "ind5":
        pm, pw = geo["sig0"] + float(np.random.default_rng(95261207 + gid).normal(0, 5.0)), 5.0
    else:
        pm, pw = None, None
    mk = lambda a: PriorFitter(cm, data, var, F.LawMass(MH2, a), "law", sighi_fixed=SIGHI, mu=pm, width=pw)
    r1 = mk(a0).fit(th0, lo, hi)
    rec = dict(arm=ARM, gid=gid, scen=scen, z=z, logm_sed=logm_sed, d_true=d_true, sighi_true=sighi_true,
               d_fit=float(r1["x"][10] - logm_sed), sig0_true=geo["sig0"], sig0_fit=float(r1["x"][9]),
               chi2_red=r1["chi2_red"])
    if scen == "flat" and ARM in ("D1", "D2", "D12", "D4"):
        lo2 = lo.copy()
        lo2[10] -= 0.5
        rM = mk(2 * a0).fit(r1["x"], lo2, hi)
        rec["d_fit_mutate"] = float(rM["x"][10] - logm_sed)
    return rec


def rot_sample(prim):
    out = []
    for g in prim:
        G = C.load_galaxy(g)
        if G["der"]["v22"] / max(G["par"]["velocity_dispersion"], 5.0) >= 2.0:
            out.append(g)
    return out


def main():
    N, P15 = C.Native(), C.planck15()
    phot, _ = C.load_catalogue()
    s = json.load(open(os.path.join(FN3, "fn3_sample.json")))
    third = {gid: int(t) for t, gl in s["thirds"].items() for gid in gl}
    prim = s["primary"]
    zmed = float(np.median([phot[g]["z"] for g in prim]))   # FN3's median z of all 71, for every arm
    samp = prim if SAMPLE == "all" else rot_sample(prim)
    done = {}
    if os.path.exists(OUTJ):
        for ln in open(OUTJ):
            d = json.loads(ln)
            done[(d["gid"], d["scen"])] = d
    t0 = time.time()
    for scen in SCENS:
        for gid in samp:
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
    flat = [done[(g, "flat")] for g in samp]
    tag = "GATE CANDIDATE" if GATE else ("ATTRIBUTION RUN" if ARM.startswith("AD") else "INFORMATION")
    lines = [f"MDS1 arm {ARM} [{tag}], sample {SAMPLE} (N {len(samp)}; per third "
             f"{[sum(1 for g in samp if third[g] == t) for t in range(3)]}), prior {PRIOR}, truth drift x {DRIFT_TRUE}"]
    out = dict(arm=ARM, n=len(samp), bias={}, mutate={})
    for t in range(3):
        e = [r["d_fit"] - r["d_true"] for r in flat if r["third"] == t]
        out["bias"][t] = float(np.median(e))
    if "rising" not in SCENS:
        for t in range(3):
            lines.append(f"  third {t}: median fitted Delta (flat truth, AD x 1.3) {out['bias'][t]:+.4f}")
        lines.append("kappa = 1/2 FITTED; not theory closed.")
        print("\n".join(lines))
        open(os.path.join(HERE, f"mds1_{ARM}.out"), "w").write("\n".join(lines) + "\n")
        json.dump(out, open(os.path.join(HERE, f"mds1_{ARM}.json"), "w"), indent=1)
        return
    rise = [done[(g, "rising")] for g in samp]
    ok_a = all(abs(out["bias"][t]) <= 0.07 for t in range(3))
    for t in range(3):
        b = out["bias"][t]
        lines.append(f"  (a) third {t}: median bias {b:+.4f} (line 0.07) -> {'PASS' if abs(b) <= 0.07 else 'FAIL'}")
    sf = float(stats.theilslopes([r["d_fit"] for r in flat], [r["z"] for r in flat])[0])
    sr = float(stats.theilslopes([r["d_fit"] for r in rise], [r["z"] for r in rise])[0])
    ok_b, ok_c = abs(sf) <= 0.10, abs(sr - 0.60) <= 0.10
    lines.append(f"  (b) flat slope {sf:+.4f} (line 0 +- 0.10) -> {'PASS' if ok_b else 'FAIL'}")
    lines.append(f"  (c) rising slope {sr:+.4f} (line 0.60 +- 0.10) -> {'PASS' if ok_c else 'FAIL'}")
    ok_d = True
    for t in range(3):
        sh = float(np.median([r["d_fit_mutate"] - r["d_fit"] for r in flat if r["third"] == t]))
        out["mutate"][t] = sh
        ok_d = ok_d and sh <= -0.15
        lines.append(f"  (d) third {t}: MUTATE a0 x 2 median shift {sh:+.4f} (bites <= -0.15; lever {LEVER[t]:+.3f} info) "
                     f"-> {'PASS' if sh <= -0.15 else 'FAIL'}")
    budget = json.load(open(os.path.join(FN3B, "budget_fn3b.json")))
    ok_e = True
    for scen, recs in (("flat", flat), ("rising", rise)):
        rows = [dict(z=r["z"], third=r["third"], d=r["d_fit"], valid=True) for r in recs]
        for foot in C.A_FOOT:
            res = grade(rows, budget, foot)
            lines += ["  " + l for l in fmt(res, f"grader on {scen}, {foot} budget")]
            out[f"label_{scen}_{foot}"] = res["label"]
            if scen == "flat" and res["label"] != "BAND CONSISTENT":
                ok_e = False
            if scen == "rising" and res["label"] not in ("TENSION", "RISE REQUIRED"):
                ok_e = False
    lines.append(f"  (e) calibration + power (flat BAND CONSISTENT, rising TENSION / RISE REQUIRED, both footings) -> "
                 f"{'PASS' if ok_e else 'FAIL'}")
    e_all = np.array([r["d_fit"] - r["d_true"] for r in flat])
    ds = np.array([r["sig0_fit"] - r["sig0_true"] for r in flat])
    lines.append(f"  per-galaxy error (flat) 16-84 % [{np.percentile(e_all, 16):+.3f}, {np.percentile(e_all, 84):+.3f}]; "
                 f"sigma_0 error 16-84 % [{np.percentile(ds, 16):+.1f}, {np.percentile(ds, 84):+.1f}] km/s")
    allok = bool(ok_a and ok_b and ok_c and ok_d and ok_e)
    out.update(slope_flat=sf, slope_rising=sr, a=ok_a, b=ok_b, c=ok_c, d=ok_d, e=ok_e, pass_=allok)
    lines.append(f"arm {ARM}: {'PASSES (a)-(e)' if allok else 'FAILS'}" + ("" if GATE else " [information, not a gate]"))
    lines.append("kappa = 1/2 FITTED; not theory closed.")
    print("\n".join(lines))
    open(os.path.join(HERE, f"mds1_{ARM}.out"), "w").write("\n".join(lines) + "\n")
    json.dump(out, open(os.path.join(HERE, f"mds1_{ARM}.json"), "w"), indent=1, default=bool)


if __name__ == "__main__":
    main()
