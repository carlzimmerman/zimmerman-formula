#!/usr/bin/env python3
"""DR4PMA1 step 7 (computed before step 4; uses no wide-binary excess statistic): what companions the detector S can see.
Per catalogue star: the calibrated 1-sigma per-axis width of the DR4 - DR3 motion change in km/s, sigma_v = 4.74047 sqrt(k (sa^2+sd^2)/2) / plx
(k = the star's empirical G x colour rescaling of its DR3 covariance). A dark companion of mass m on a circular orbit of period P around a
star of mass M moves the star with reflex speed v_ref = (2 pi G (M+m) / P)^(1/3) m / (M+m). The DR3 and DR4 proper motions are taken as the
means of the sky velocity over their windows (DR3: 2014.56-2017.41, 34 months; DR4: 2014.56-2020.05, 66 months; both start 25 July 2014).
The detector sees Delta v = |<v>_DR4 - <v>_DR3| (2-D, projected); S > 3 needs Delta v > 3 sigma_v. Median over random phase and orientation.
Luminous companions shrink the photocentre motion; this is the dark-companion (upper) bound.
POST HOC, information only. Writes pma1_sensitivity.out / .json here.
"""
import sys
sys.dont_write_bytecode = True
import csv, json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CAT = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv")
SCR = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/pma1")
T3, T4 = 2.85, 5.49
GM = 4 * np.pi ** 2          # AU^3 / yr^2 / Msun
AUYR = 4.74047               # km/s per AU/yr
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(s)


def dv_factor(P_yr, n=4000, seed=5):
    """median over phase and orientation of |<v>_T4 - <v>_T3| / v_ref (projected on the sky), circular orbit"""
    rng = np.random.default_rng(seed)
    ph = rng.uniform(0, 2 * np.pi, n); ci = rng.uniform(-1, 1, n); Om = rng.uniform(0, 2 * np.pi, n)
    w = 2 * np.pi / P_yr
    def mean_v(T):
        # mean of (-sin(w t + ph), cos(w t + ph)) over [0, T]
        a = (np.cos(w * T + ph) - np.cos(ph)) / (w * T)
        b = (np.sin(w * T + ph) - np.sin(ph)) / (w * T)
        return a, b
    a3, b3 = mean_v(T3); a4, b4 = mean_v(T4)
    dx, dy = a4 - a3, (b4 - b3) * ci          # orbit-plane x along the node, y foreshortened by cos i
    return float(np.median(np.hypot(dx, dy))), float(np.median(np.hypot(a4, b4 * ci)))


def main():
    z = np.load(os.path.join(SCR, "pma1_stars.npz"))
    rows = list(csv.DictReader(open(CAT)))
    sids = np.array([int(r["source_id1"]) for r in rows] + [int(r["source_id2"]) for r in rows])
    Ms = np.array([float(r["M1_msun"]) for r in rows] + [float(r["M2_msun"]) for r in rows])
    k = np.searchsorted(z["source_id"], sids)
    assert np.all(z["source_id"][k] == sids)
    sa, sd = z["cov3"][0][k], z["cov3"][1][k]
    sig_v = AUYR * np.sqrt(z["kscale"][k] * (sa ** 2 + sd ** 2) / 2) / z["plx"][k]
    q = np.percentile(sig_v, [10, 50, 90])
    P(f"[sigma_v] catalogue stars: calibrated per-axis 1-sigma of the motion change, km/s: 10/50/90 pct = {q[0]:.4f} / {q[1]:.4f} / {q[2]:.4f}; "
      f"3-sigma threshold (S = 3) at the median: {3*q[1]:.3f} km/s")
    Mmed = float(np.median(Ms))
    P(f"[mass] median catalogue star mass {Mmed:.3f} Msun")
    res = dict(sig_v_pct=q.tolist(), M_med=Mmed, grid=[])
    Ps = [0.5, 1, 2, 3, 5, 8, 13, 20, 30, 50, 80, 130, 200, 500, 1000, 3000, 10000]
    P("  P (yr) | median Delta v / v_ref | median <v>_DR4 / v_ref | min dark companion mass (Msun) for S = 3 at the median sigma_v, M = median "
      "| reflex speed of that companion | v_ref of a 0.1 Msun companion | its Delta v")
    for Pp in Ps:
        f, f4 = dv_factor(Pp)
        thr = 3 * q[1]
        # solve m: v_ref(m) * f = thr
        ms = np.logspace(-4, 1.5, 4000)
        vref = (2 * np.pi * GM * (Mmed + ms) / Pp) ** (1 / 3) * ms / (Mmed + ms) * AUYR
        okm = vref * f > thr
        mmin = float(ms[np.argmax(okm)]) if okm.any() else float("nan")
        vr_min = float(vref[np.argmax(okm)]) if okm.any() else float("nan")
        v01 = float((2 * np.pi * GM * (Mmed + 0.1) / Pp) ** (1 / 3) * 0.1 / (Mmed + 0.1) * AUYR)
        a_au = (GM * (Mmed + 0.1) * Pp ** 2 / (4 * np.pi ** 2)) ** (1 / 3)
        P(f"  {Pp:7g} | {f:.4f} | {f4:.4f} | {mmin:.4g} | {vr_min:.3f} km/s | {v01:.3f} km/s (a = {a_au:.1f} AU) | {v01*f:.4f} km/s")
        res["grid"].append(dict(P=Pp, f=f, f4=f4, mmin=mmin, vref_at_mmin=vr_min, v_ref_01=v01, a_au_01=a_au, dv_01=v01 * f))
    # the companions that would add ~0.1-0.2 km/s per axis (HC1 H8's best setting 0.10 km/s per axis)
    P("[H8-like] periods at which a companion adds a reflex speed of 0.14 / 0.28 km/s (0.1 / 0.2 km/s per axis) and is seen at S = 3:")
    for vt in (0.14, 0.28):
        seen = [g["P"] for g in res["grid"] if vt * g["f"] > 3 * q[1]]
        # companion mass needed for that speed at each P
        lines = []
        for g in res["grid"]:
            ms = np.logspace(-5, 1.5, 6000)
            vref = (2 * np.pi * GM * (Mmed + ms) / g["P"]) ** (1 / 3) * ms / (Mmed + ms) * AUYR
            lines.append(f"P {g['P']:g}: m {ms[np.argmin(np.abs(vref - vt))]:.3g}")
        P(f"  v_ref {vt}: seen at S = 3 only for P in {seen}; companion mass giving that speed: " + "; ".join(lines))
        res[f"seen_P_{vt}"] = seen
    json.dump(res, open(os.path.join(HERE, "pma1_sensitivity.json"), "w"), indent=1)
    open(os.path.join(HERE, "pma1_sensitivity.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
