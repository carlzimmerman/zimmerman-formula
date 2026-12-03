#!/usr/bin/env python3
"""DR4TS1 step 4: cost of a third-shell fetch and build, scaled from DR4CS1's measured records (no network; reads only the
parallax column of the shell extract to measure how the base-extract row count grows with distance).

Measured inputs (files named in the printout): W1-shell 93.18 GB, 21,299,840 rows, 2,175 of 6,100 row groups read in phase 2
(2,168 at 3.5 mas on 12-02: the off-plane row groups are already all read); W2 multiple-star ids 2.35 GB; DR3 neighbourhood
6.56 GB (551 of 1,788 files, 345,862 component + field ids); VET1 4.13 GB (523 of 1,788 files, 45,862 ids); W3 cones 17.42 GB
received for 16,566 pairs; DR3 proper motions 353,403 ids in 177 archive batches through the release-day session; download wall
5.4 h at the degraded rate of 12-03 (0.29 GB/min) against 28.6 min for 87.9 GB on 12-02 (3.1 GB/min); build about 6 h.
  caffeinate -i nice -n 10 python3 -I -B ts1_cost.py
kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os, shutil
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SEXT = os.path.join(ROOT, "real_research/data/widebinaries/dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract")
SH = os.path.join(ROOT, "real_research/data/widebinaries/dr4cs1_shell")
LINES = []


def P(s=""):
    print(s, flush=True); LINES.append(s)


def du(path):
    tot = 0
    for dp, _, fs in os.walk(path):
        for f in fs:
            try:
                tot += os.path.getsize(os.path.join(dp, f))
            except OSError:
                pass
    return tot


def main():
    MOD = json.load(open(os.path.join(HERE, "ts1_model.json")))
    p = np.load(os.path.join(SEXT, "stage_A.npz"))["parallax"]
    N175 = len(p)
    # cumulative row count N(> p) inside the extract and its local logarithmic slope against distance
    grid = np.array([3.5, 3.0, 2.5, 2.2, 2.0, 1.9, 1.8, 1.75])
    Ncum = np.array([int((p > x).sum()) for x in grid])
    dd = 1000 / grid
    sl_all = math.log(Ncum[-1] / Ncum[0]) / math.log(dd[-1] / dd[0])
    sl_loc = math.log(Ncum[-1] / Ncum[-4]) / math.log(dd[-1] / dd[-4])
    P("DR4TS1 cost (scaled from DR4CS1's measured fetch and build). kappa = 1/2 FITTED; adopts nothing.")
    P(f"  extract rows N(> p): " + ", ".join(f"{x:.2f} mas {n:,d}" for x, n in zip(grid, Ncum)))
    P(f"  d log N / d log D: {sl_all:.2f} over 286-571 pc, {sl_loc:.2f} over 455-571 pc (local)")
    RES = dict(N_rows_175=N175, slope_all=sl_all, slope_local=sl_loc, shells={})
    meas = dict(w1_gb=93.18, w2_gb=2.35, dr3n_gb=6.56, vet1_gb=4.13, w3_gb=17.42, w3_pairs=16566, final_R=13111, dr3pm_ids=353403,
                dr3pm_batches=177, rate_bad=0.29, rate_good=3.07, build_h=6.0, score_h=1.0)
    disk_now = du(SH) / 1e9
    free = shutil.disk_usage(ROOT).free / 1e9
    P(f"  DR4CS1 shell data folder on disk now: {disk_now:.1f} GB; free disk now {free:.0f} GB")
    for D, wn in ((700, "500-700"), (1000, "500-1000")):
        thr = 1000 / (1.143 * D)
        f_lo = (1000 / thr / 571.43) ** sl_loc
        f_hi = (1000 / thr / 571.43) ** sl_all
        rows = (N175 * f_lo, N175 * f_hi)
        NR = MOD["calibrated_counts"][wn]["registered_R"]
        # cones: pairs reaching cut 13 ~ 1.26 x final (shell: 16,566 / 13,111); bytes per pair x cone-area ratio
        # (30 kAU / d + 30 arcsec)^2 against the shell's 416 pc median (72 + 30 arcsec); page granularity makes the area ratio a lower bound
        dmed = {700: 590.0, 1000: 640.0}[D]
        area = ((30000 / dmed + 30) / (30000 / 416 + 30)) ** 2
        ncone = 1.26 * NR
        w3 = (ncone * meas["w3_gb"] / meas["w3_pairs"] * area, ncone * meas["w3_gb"] / meas["w3_pairs"])
        comp_scale = rows[1] / N175
        dr3n = (meas["dr3n_gb"], min(meas["dr3n_gb"] * 1788 / 551, meas["dr3n_gb"] * comp_scale))
        vet1 = (meas["vet1_gb"], min(meas["vet1_gb"] * 1788 / 523, meas["vet1_gb"] * comp_scale))
        w1 = (meas["w1_gb"], 160.0)
        tot = tuple(w1[i] + meas["w2_gb"] + dr3n[i] + vet1[i] + w3[i] for i in (0, 1))
        dl_h = (tot[0] / meas["rate_good"] / 60, tot[1] / meas["rate_bad"] / 60)
        build_h = (meas["build_h"] * rows[0] / N175, meas["build_h"] * rows[1] / N175 * 1.5)
        disk = (disk_now * rows[0] / N175, disk_now * rows[1] / N175 * 1.3)
        RES["shells"][wn] = dict(threshold_mas=thr, rows=rows, registered_R=NR, transfer_gb=dict(W1=w1, W2=meas["w2_gb"], DR3n=dr3n, VET1=vet1, W3=w3,
                                 total=tot), download_h=dl_h, build_h=build_h, score_h=meas["score_h"], disk_kept_gb=disk,
                                 dr3_pm_ids=(meas["dr3pm_ids"], meas["dr3pm_ids"] * (1 + 0.15 * (comp_scale - 1))))
        P(f"  {wn} pc: WHERE parallax > {thr:.3f} mas; rows {rows[0] / 1e6:.0f}-{rows[1] / 1e6:.0f} M (21.3 M now); transfer GB: W1 {w1[0]:.0f}-{w1[1]:.0f}, "
          f"W2 {meas['w2_gb']:.1f}, DR3 neighbourhood {dr3n[0]:.1f}-{dr3n[1]:.1f}, VET1 {vet1[0]:.1f}-{vet1[1]:.1f}, cones {w3[0]:.1f}-{w3[1]:.1f}; "
          f"total {tot[0]:.0f}-{tot[1]:.0f} GB")
        P(f"     download {dl_h[0]:.1f}-{dl_h[1]:.1f} h (12-02 rate to 12-03's degraded rate); build {build_h[0]:.0f}-{build_h[1]:.0f} h; score about "
          f"{meas['score_h']:.0f} h; disk kept {disk[0]:.0f}-{disk[1]:.0f} GB of {free:.0f} GB free; DR3 proper motions about "
          f"{RES['shells'][wn]['dr3_pm_ids'][1] / 1e3:.0f} k ids through the release-day session (owner login), archive queue-limited")
    RES["free_disk_gb"] = free
    RES["disk_now_gb"] = disk_now
    json.dump(RES, open(os.path.join(HERE, "ts1_cost.json"), "w"), indent=1)
    open(os.path.join(HERE, "ts1_cost.out"), "w").write("\n".join(LINES) + "\n")


if __name__ == "__main__":
    main()
