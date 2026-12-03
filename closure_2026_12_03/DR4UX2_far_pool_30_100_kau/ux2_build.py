#!/usr/bin/env python3
"""DR4UX2 build (criteria FROZEN_CRITERIA.md section 1, committed alone first as c437093498): R_chance for the 250-500 pc
shell's pairs outside 2-30 kAU by DR4UX1's own route (ux1_build imported, never edited; its module global HERE pointed at
this lane's git-ignored work/ folder before any call), DR4UX1's 14 realisations reused only after the four checks of
section 1, KR, then sample V with R_chance < 0.01 applied by the wrapped frozen_cuts at every separation, plus the same
pairs without the R cut (for the threshold information rows) with their R values.
POST HOC, information only. kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
  caffeinate -i nice -n 17 python3 -I -B ux2_build.py
"""
import sys
sys.dont_write_bytecode = True
import csv, hashlib, json, os, shutil, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(HERE, "work")
UX1 = os.path.join(ROOT, "closure_2026_12_03/DR4UX1_union_rise_with_separation")
UX1_CK = os.path.join(os.environ.get("UX1_SCRATCH", ""), "ux1_Ns_chunks.npz")
sys.path.insert(0, UX1)
import ux1_build as UB  # noqa: E402  (read-only; installs the socket guard)
sys.path.pop(0)
UB.HERE = WORK          # every file ux1_build would write goes to this lane's work/ folder
B, SF = UB.B, UB.SF
EDGES = UB.EDGES
HDR = UB.HDR


def sha256(p):
    return UB.sha256(p)


def one_realisation(S, Q, r, star_sig, pos):
    ea, eb, et = SF.load_E(os.path.join(UB.SH, "stage_E"), r)
    Xs = SF.features_fast(S, ea, eb, et, star_sig, pos)
    return B.kde_density(Xs, Q, len(Xs))


def main():
    os.makedirs(WORK, exist_ok=True)
    B.NPROC = 4
    t0 = time.time()
    lines, res = [], {"criteria_commit": "c437093498"}
    P = lambda s_: (print(s_, flush=True), lines.append(s_))
    P("DR4UX2 build: V's R_chance outside 2-30 kAU (POST HOC, information only). " + HDR)
    F = np.load(os.path.join(UB.SH, "stage_F", "stage_F.npz"))
    a_F, b_F, R_F, Xc = F["a"], F["b"], F["R"], F["Xc"]
    S = dict(np.load(os.path.join(UB.SEXT, "stage_A.npz")))
    res.update(stage_F_sha256=sha256(os.path.join(UB.SH, "stage_F", "stage_F.npz")), n_candidates=int(len(a_F)))
    dist = 0.5 * (1000 / S["parallax"][a_F] + 1000 / S["parallax"][b_F])
    inwin = np.flatnonzero((dist >= UB.LO) & (dist < UB.HI))
    a, b, R0 = a_F[inwin], b_F[inwin], R_F[inwin]
    d2 = 0.5 * (1000 / S["parallax"][a] + 1000 / S["parallax"][b])
    assert np.all((d2 >= UB.LO) & (d2 < UB.HI)), "DISTANCE WINDOW NOT APPLIED"
    n = len(S["source_id"])
    S["non_single_star"] = np.zeros(n, np.int64)        # cut 12 NOT APPLIED (as DR4UX1)
    Sn = dict(S)
    Sn.update(ruwe=np.zeros(n), ipd_frac_multi_peak=np.zeros(n), radial_velocity=np.full(n, np.nan),
              radial_velocity_error=np.full(n, np.nan))
    fc = UB.wrapped_cuts()
    keep0, _, _ = fc(Sn, a, b, np.zeros(len(a)), {"third": np.zeros(len(a), bool)})
    del Sn
    have = np.isfinite(R0)
    extra = np.flatnonzero(keep0 & ~have)
    P(f"  in-window candidates {len(a):,}; pre-cut pairs {int(keep0.sum()):,}; with R in stage F {int((keep0 & have).sum()):,}; "
      f"R to compute {len(extra):,}")
    res.update(n_in_window=int(len(a)), n_pre=int(keep0.sum()), n_R_new=int(len(extra)))
    # ---- the exact rows ux1_build.kr_and_R hands to rchance_rows (same seed, same order)
    rng = np.random.default_rng(20261203)
    chk = rng.choice(np.flatnonzero(keep0 & have), 200, replace=False)
    rows_F = inwin[np.concatenate([extra, chk])]
    rows_sorted = rows_F[np.argsort(rows_F)]
    # ---- reuse check (section 1, a-d)
    ck_mine = os.path.join(WORK, "ux1_Ns_chunks.npz")
    reuse = dict(file=os.path.exists(UX1_CK))
    if not os.path.exists(ck_mine) and os.path.exists(UX1_CK):
        try:
            z = dict(np.load(UX1_CK))
            reuse["a_loads"] = True
            reuse["sha256_source"] = sha256(UX1_CK)
            reuse["b_rows_equal"] = bool(np.array_equal(z.get("rows", np.array([])), rows_sorted))
            keys = sorted(k for k in z if k.startswith("r") and k != "rows")
            reuse["keys"] = keys
            reuse["c_keys_ok"] = keys == [f"r{r:02d}" for r in range(14)] and all(
                len(z[k]) == len(rows_sorted) and np.all(np.isfinite(z[k])) for k in keys)
            if reuse["b_rows_equal"] and reuse["c_keys_ok"]:
                zz = np.load(os.path.join(UB.SH, "stage_F", "ckpt_sigma18_star.npz"))
                stars, star_sig = zz["stars"], zz["sig"]
                pos = np.full(len(S["ra"]), -1, np.int64); pos[stars] = np.arange(len(stars))
                Q = Xc[rows_sorted]
                dev = {}
                for r in (0, 13):
                    t1 = time.time()
                    x = one_realisation(S, Q, r, star_sig, pos)
                    dev[f"r{r:02d}"] = float(np.max(np.abs(x - z[f"r{r:02d}"]) / np.abs(z[f"r{r:02d}"])))
                    P(f"  reuse check (d): realisation {r} recomputed ({time.time() - t1:.0f} s), max relative difference {dev[f'r{r:02d}']:.2e}")
                reuse["d_recompute"] = dev
                reuse["d_ok"] = all(v < 1e-10 for v in dev.values())
            reuse["reused"] = bool(reuse.get("b_rows_equal") and reuse.get("c_keys_ok") and reuse.get("d_ok"))
        except Exception as e:  # noqa: BLE001
            reuse["error"] = repr(e)[:200]
            reuse["reused"] = False
        if reuse["reused"]:
            shutil.copyfile(UX1_CK, ck_mine)
            reuse["sha256_copy"] = sha256(ck_mine)
            P(f"  DR4UX1's 14 realisations REUSED (rows equal, keys r00-r13, r00 / r13 recomputed within 1e-10); copy sha256 "
              f"{reuse['sha256_copy'][:16]}")
        else:
            P(f"  DR4UX1's realisations NOT reused: {json.dumps({k: v for k, v in reuse.items() if k != 'keys'}, default=str)[:300]}")
    elif os.path.exists(ck_mine):
        reuse["resumed_from_own_checkpoint"] = True
        P("  resuming from this lane's own checkpoint in work/")
    res["reuse"] = reuse
    # ---- the route itself (ux1_build.kr_and_R -> rchance_rows, checkpoint per realisation in work/)
    t1 = time.time()
    R, r_src = UB.kr_and_R(S, Xc, keep0, have, extra, inwin, R0, WORK, P, res, lines)
    P(f"  R route done ({time.time() - t1:.0f} s)")
    np.savez(os.path.join(WORK, "ux2_R_all.npz"), inwin=inwin, R=R, r_src=r_src)
    # ---- sample V with the R cut (ux1_build.finish), then the same pairs without the R cut
    av = np.load(os.path.join(UB.SEXT, "AV_sfd98.npz"))["av"]
    av_ok = (av[a] < 0.5) & (av[b] < 0.5)
    del av
    UB.finish(S, a, b, R, r_src, av_ok, fc, WORK, P, res, lines, t0)
    os.replace(os.path.join(WORK, "ux1_sample_V.csv"), os.path.join(WORK, "ux2_sample_V.csv"))
    for nm in ("ux1_build.json", "ux1_build.out"):
        if os.path.exists(os.path.join(WORK, nm)):
            os.remove(os.path.join(WORK, nm))        # their content is in this lane's own outputs below
    # without the R cut (R passed as 0): all other cuts identical; the true R kept as a column
    ex = {"third": np.zeros(len(a), bool)}
    Rz = np.zeros(len(a))
    pre, _, _ = fc(S, a, b, Rz, ex)
    idx = np.flatnonzero(pre)
    flags, _ = UB.third_star_flags_shell(S, a[idx], b[idx], S["parallax"])
    ex["third"][idx] = flags
    ex["AV_ok"] = av_ok
    keepZ, flowZ, tableZ = fc(S, a, b, Rz, ex)
    ex2 = dict(ex)
    keepR, flowR, _ = fc(S, a, b, R, ex2)
    ikZ = np.flatnonzero(keepZ)
    assert np.all(keepZ[keepR]), "a pair kept with the R cut is not kept without it"
    Rk = np.asarray(R)[ikZ]
    kR = np.array_equal(np.flatnonzero(keepR), np.flatnonzero(keepZ & (np.asarray(R) < 0.01)))
    P(f"  KC: the R-cut sample equals the no-R-cut sample restricted to R < 0.01: {kR}")
    res["KC"] = bool(kR)
    cols = list(tableZ)
    out_csv = os.path.join(WORK, "ux2_sample_V_noR.csv")
    aa, bb = a[ikZ], b[ikZ]
    th = B.ang_sep_arcsec(S["ra"][aa], S["dec"][aa], S["ra"][bb], S["dec"][bb])
    ruwe_max = np.maximum(S["ruwe"][aa], S["ruwe"][bb])
    with open(out_csv + ".tmp", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(cols + ["theta_arcsec", "ruwe_max", "R_true", "R_new"])
        for j, i in enumerate(ikZ):
            w.writerow([tableZ[c][i] for c in cols] + [th[j], ruwe_max[j], Rk[j], int(r_src[i])])
    os.replace(out_csv + ".tmp", out_csv)
    res["sample_V_noR"] = dict(n=int(len(ikZ)), sha256=sha256(out_csv))
    sk = np.asarray(tableZ["sep_kAU"])[ikZ]
    inR = Rk < 0.01
    pb = []
    P("  per bin: pairs without the R cut | kept with R < 0.01 | removed | expected chance pairs among kept (sum R) | sum R removed "
      "| R < 0.001 | R < 0.1")
    E2 = EDGES[:-2] + [50.0, 70.0, 100.0]
    for lo, hi in zip(E2[:-1], E2[1:]):
        mb = (sk >= lo) & (sk < hi)
        x = dict(lo=lo, hi=hi, n_noR=int(mb.sum()), n_kept=int((mb & inR).sum()), n_removed=int((mb & ~inR).sum()),
                 sumR_kept=float(Rk[mb & inR].sum()), sumR_removed=float(Rk[mb & ~inR].sum()),
                 n_R001=int((mb & (Rk < 0.001)).sum()), n_R1=int((mb & (Rk < 0.1)).sum()))
        pb.append(x)
        P(f"    {lo:6.2f}-{hi:6.2f}: {x['n_noR']:6d} | {x['n_kept']:6d} | {x['n_removed']:6d} | {x['sumR_kept']:7.2f} | "
          f"{x['sumR_removed']:9.1f} | {x['n_R001']:6d} | {x['n_R1']:6d}")
    res["bins_R"] = pb
    far = sk >= 30
    res["far_summary"] = dict(n_noR=int(far.sum()), n_kept=int((far & inR).sum()), sumR_kept=float(Rk[far & inR].sum()))
    P(f"  far 30-100 kAU: {int(far.sum())} pairs without the R cut, {int((far & inR).sum())} kept, expected chance pairs among kept "
      f"{float(Rk[far & inR].sum()):.2f}")
    res["wall_s"] = time.time() - t0
    P(f"done in {time.time() - t0:.0f} s. " + HDR)
    json.dump(res, open(os.path.join(HERE, "ux2_build.json"), "w"), indent=1, default=str)
    open(os.path.join(HERE, "ux2_build.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
