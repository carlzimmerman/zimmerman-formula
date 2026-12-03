#!/usr/bin/env python3
"""DR4UX1 sample V (criteria FROZEN_CRITERIA.md section 1, committed alone first as 1423a414a5): the 250-500 pc shell's
equivalent of DR4SX1's sample U.

  1. distance first: only stage-F candidates with 250 <= d < 500 pc are passed on (asserted);
  2. R_chance for the candidates passing the non-velocity pre-cuts at 0.3-2 or 30-100 kAU (stage F holds R only for the
     2-30 kAU "needed" pairs): the shell's own stage-F route (sf1s_stage_f's functions and the builder's kde_density, the same
     Xc, folds, stage-E realisations and per-star Sigma_18 checkpoint), output to the session scratch; check KR on 200
     already-needed pairs;
  3. DR4SX1's wrapped frozen_cuts with two lines changed (distance -> 250<=d<500, separation -> 0.3-100 kAU), cut 12 and the
     vtilde-error cut not applied, cut 13 by the extract fallback with the neighbour filter moved to [250, 500) pc.
POST HOC, information only. kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
  caffeinate -i nice -n 17 python3 -I -B ux1_build.py --scr <scratch dir>
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, hashlib, inspect, json, os, socket, time
import numpy as np


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (DR4UX1)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SH = os.path.join(ROOT, "real_research/data/widebinaries/dr4cs1_shell")
SEXT = os.path.join(SH, "side/real_research/data/widebinaries/dr4_extract")
PREP = os.path.join(ROOT, "prep_2026/gaia_dr4_prep")
for p in (os.path.join(PREP, "catalog_builder"), PREP, os.path.join(PREP, "dr4_ready_1")):
    if p not in sys.path:
        sys.path.insert(0, p)
import build_catalog as B  # noqa: E402  (read-only; frozen)
import wide_binary_pipeline as wbp  # noqa: E402
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4CS1_shell_250_500pc/fetch_build"))
import sf1s_stage_f as SF  # noqa: E402  (read-only: load_E, features_fast; main() never called)
sys.path.pop(0)
assert SF.BC is B
from sklearn.neighbors import BallTree  # noqa: E402

DIST_LINE = '        "d<250": dist < 250,\n'
DIST_NEW = '        "250<=d<500": (dist >= 250) & (dist < 500),\n'
SEP_LINE = '"2<s<30 kAU": (sep_au > 2000) & (sep_au < 30000),'
SEP_NEW = '"0.3<s<100 kAU": (sep_au > 300) & (sep_au < 100000),'
LO, HI = 250.0, 500.0
EDGES = [0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 100.0]
HDR = "kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def wrapped_cuts(sep=True):
    src = inspect.getsource(B.frozen_cuts)
    assert src.count(DIST_LINE) == 1 and src.count(SEP_LINE) == 1, "a patched line is not found exactly once"
    src = src.replace(DIST_LINE, DIST_NEW)
    if sep:
        src = src.replace(SEP_LINE, SEP_NEW)
    ns = dict(B.__dict__)
    exec(compile(src, "<DR4UX1 frozen_cuts: shell distance, 0.3-100 kAU>", "exec"), ns)
    return ns["frozen_cuts"]


def third_star_flags_shell(S, a, b, plx):
    """the frozen builder's third_star_flags (extract fallback), line for line, plus DR4SX1's one filter moved to the shell:
    a neighbour whose mean distance with the primary is outside [250, 500) pc is dropped before its dmu is formed."""
    coords = np.vstack([np.radians(S["dec"]), np.radians(S["ra"])]).T
    tree = BallTree(coords, leaf_size=20, metric="haversine")
    flags = np.zeros(len(a), bool)
    n_dropped = 0
    for comp in (a, b):
        th = 30000.0 / (1000 / S["parallax"][a]) * np.pi / 180 / 3600
        inds, dd = tree.query_radius(coords[comp], r=th, return_distance=True)
        for i, (js, d) in enumerate(zip(inds, dd)):
            js = js[(js != a[i]) & (js != b[i])]
            k = a[i]
            md = 0.5 * (1000 / plx[k] + 1000 / plx[js])
            near = (md >= LO) & (md < HI)
            n_dropped += int((~near).sum())
            js = js[near]
            if len(js) == 0:
                continue
            thk = B.ang_sep_arcsec(S["ra"][k], S["dec"][k], S["ra"][js], S["dec"][js])
            dpar = np.abs(S["parallax"][k] - S["parallax"][js]) / np.hypot(S["parallax_error"][k], S["parallax_error"][js])
            dmu, sdmu = B.delta_mu_and_sigma(S["pmra"][k], S["pmdec"][k], S["pmra"][js], S["pmdec"][js],
                                             S["pmra_error"][k], S["pmdec_error"][k],
                                             S["pmra_error"][js], S["pmdec_error"][js])
            with np.errstate(divide="ignore"):
                orb = np.where(thk > 0, 0.44428 * S["parallax"][k] ** 1.5 * thk ** -0.5, 1e9)
            hit = (dpar < 3) & (dmu < orb + 2 * sdmu) & (S["phot_g_mean_mag"][js] < 20)
            flags[i] |= bool(hit.any())
    return flags, n_dropped


def rchance_rows(S, Xc, rows, scr, P):
    """R = Ns / Nc for the given stage-F rows by the shell's stage-F route (same folds, same 30 realisations)."""
    ck = os.path.join(scr, "ux1_R_rows.npz")
    if os.path.exists(ck):
        z = np.load(ck)
        if np.array_equal(z["rows"], rows):
            P("  R for the extra rows: kept from checkpoint")
            return z["R"]
    rng = np.random.default_rng(B.SEED)
    fold = rng.integers(0, 10, len(Xc))
    m = np.zeros(len(Xc), bool); m[rows] = True
    Nc = np.full(len(Xc), np.nan)
    t1 = time.time()
    for f in range(10):
        tr, te = fold != f, (fold == f) & m
        if te.any():
            Nc[te] = B.kde_density(Xc[tr], Xc[te], len(Xc))
    P(f"  candidate density for {len(rows):,} rows ({time.time() - t1:.0f} s)")
    z = np.load(os.path.join(SH, "stage_F", "ckpt_sigma18_star.npz"))
    stars, star_sig = z["stars"], z["sig"]
    pos = np.full(len(S["ra"]), -1, np.int64); pos[stars] = np.arange(len(stars))
    Q = Xc[rows]
    ckc = os.path.join(scr, "ux1_Ns_chunks.npz")
    done = dict(np.load(ckc)) if os.path.exists(ckc) else {}
    if done and not np.array_equal(done.get("rows", np.array([])), rows):
        done = {}
    done["rows"] = rows
    for r in range(B.N_SHIFT):
        key = f"r{r:02d}"
        if key in done:
            continue
        t1 = time.time()
        ea, eb, et = SF.load_E(os.path.join(SH, "stage_E"), r)
        assert (pos[ea] >= 0).all()
        Xs = SF.features_fast(S, ea, eb, et, star_sig, pos)
        done[key] = B.kde_density(Xs, Q, len(Xs))
        tmp = os.path.join(scr, "ux1_Ns_chunks.tmp.npz")
        np.savez(tmp, **done); os.replace(tmp, ckc)
        P(f"  chance density realisation {r}: {len(Xs):,} rows ({time.time() - t1:.0f} s)")
        del Xs, ea, eb, et
    Ns = np.sum([done[f"r{r:02d}"] for r in range(B.N_SHIFT)], axis=0) / B.N_SHIFT
    with np.errstate(divide="ignore", invalid="ignore"):
        R = Ns / Nc[rows]
    np.savez(ck, rows=rows, R=R)
    return R


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--scr", required=True); ap.add_argument("--nproc", type=int, default=4)
    ap.add_argument("--fallback", action="store_true", help="criteria section 1 fallback: no R_chance outside 2-30 kAU")
    a_ = ap.parse_args()
    scr = a_.scr
    os.makedirs(scr, exist_ok=True)
    B.NPROC = a_.nproc
    t0 = time.time()
    lines, res = [], {"criteria_commit": "1423a414a5"}
    P = lambda s_: (print(s_, flush=True), lines.append(s_))
    P("DR4UX1 sample V build (POST HOC, information only). " + HDR)
    F = np.load(os.path.join(SH, "stage_F", "stage_F.npz"))
    a_F, b_F, R_F, Xc = F["a"], F["b"], F["R"], F["Xc"]
    S = dict(np.load(os.path.join(SEXT, "stage_A.npz")))
    P(f"  stage A {len(S['source_id']):,} stars; stage F {len(a_F):,} candidates; R finite for {np.isfinite(R_F).sum():,}")
    res.update(stage_F_sha256=sha256(os.path.join(SH, "stage_F", "stage_F.npz")), n_candidates=int(len(a_F)),
               n_R_finite_stageF=int(np.isfinite(R_F).sum()))
    # ---------------------------------------------------------------- distance first
    dist = 0.5 * (1000 / S["parallax"][a_F] + 1000 / S["parallax"][b_F])
    inwin = np.flatnonzero((dist >= LO) & (dist < HI))
    a, b, R0 = a_F[inwin], b_F[inwin], R_F[inwin]
    d2 = 0.5 * (1000 / S["parallax"][a] + 1000 / S["parallax"][b])
    assert np.all((d2 >= LO) & (d2 < HI)), "DISTANCE WINDOW NOT APPLIED"
    P(f"  candidates with 250 <= d < 500 pc (asserted): {len(a):,}; the rest are never passed on")
    res["n_in_window"] = int(len(a))
    # ---------------------------------------------------------------- the needed rows outside 2-30 kAU (pre-cuts, R passing)
    n = len(S["source_id"])
    S["non_single_star"] = np.zeros(n, np.int64)        # cut 12 NOT APPLIED
    Sn = dict(S)
    Sn.update(ruwe=np.zeros(n), ipd_frac_multi_peak=np.zeros(n), radial_velocity=np.full(n, np.nan),
              radial_velocity_error=np.full(n, np.nan))
    fc = wrapped_cuts()
    keep0, flow0, _ = fc(Sn, a, b, np.zeros(len(a)), {"third": np.zeros(len(a), bool)})
    del Sn
    have = np.isfinite(R0)
    extra = np.flatnonzero(keep0 & ~have)
    P(f"  pairs passing the non-velocity pre-cuts at 0.3-100 kAU (R passing): {int(keep0.sum()):,}; with R in stage F "
      f"{int((keep0 & have).sum()):,}; R to compute {len(extra):,}")
    res.update(n_pre=int(keep0.sum()), n_pre_with_R=int((keep0 & have).sum()), n_R_new=int(len(extra)), flow_pre=flow0)
    if a_.fallback:      # criteria section 1 fallback: R_chance < 0.01 NOT APPLIED outside 2-30 kAU (R set to 0 there, flagged)
        P("  FALLBACK (criteria section 1, DEPARTURES D-UX1-01): R_chance not computed outside 2-30 kAU; the R cut is NOT APPLIED there")
        res["KR"] = "not run (fallback)"
        res["fallback_R_not_applied_outside_2_30"] = True
        R = R0.copy(); R[extra] = 0.0
        r_src = np.zeros(len(a), int); r_src[extra] = 1
        extra_done = True
    else:
        extra_done = False
    if not extra_done:
        R, r_src = kr_and_R(S, Xc, keep0, have, extra, inwin, R0, scr, P, res, lines)
    # ---------------------------------------------------------------- sample V: the builder's stage G order
    av = np.load(os.path.join(SEXT, "AV_sfd98.npz"))["av"]
    av_ok = (av[a] < 0.5) & (av[b] < 0.5)
    del av
    return finish(S, a, b, R, r_src, av_ok, fc, scr, P, res, lines, t0)


def kr_and_R(S, Xc, keep0, have, extra, inwin, R0, scr, P, res, lines):
    # KR check rows
    rng = np.random.default_rng(20261203)
    chk = rng.choice(np.flatnonzero(keep0 & have), 200, replace=False)
    rows_local = np.concatenate([extra, chk])
    rows_F = inwin[rows_local]
    order = np.argsort(rows_F)
    Rr = np.empty(len(rows_F))
    Rr[order] = rchance_rows(S, Xc, rows_F[order], scr, P)
    Rnew, Rchk = Rr[:len(extra)], Rr[len(extra):]
    rel = np.abs(Rchk - R0[chk]) / np.abs(R0[chk])
    kr = bool(np.all(rel < 1e-6))
    P(f"  KR: 200 already-needed pairs recomputed by this route: max relative difference {rel.max():.2e} -> {'PASS' if kr else 'FAIL'}")
    res["KR"] = dict(max_rel=float(rel.max()), PASS=kr, verdict_same=int(((Rchk < 0.01) == (R0[chk] < 0.01)).sum()))
    if not kr:
        json.dump(res, open(os.path.join(HERE, "ux1_build.json"), "w"), indent=1, default=str)
        open(os.path.join(HERE, "ux1_build.out"), "w").write("\n".join(lines) + "\n")
        raise SystemExit("KR FAIL: stopping")
    R = R0.copy(); R[extra] = Rnew
    r_src = np.zeros(len(R0), int); r_src[extra] = 1
    return R, r_src


def finish(S, a, b, R, r_src, av_ok, fc, scr, P, res, lines, t0):
    ex = {"third": np.zeros(len(a), bool)}
    pre, _, _ = fc(S, a, b, R, ex)
    idx = np.flatnonzero(pre)
    P(f"  pairs past every cut but the triple search, A_V and vtilde error: {len(idx):,d}")
    t1 = time.time()
    flags, ndrop = third_star_flags_shell(S, a[idx], b[idx], S["parallax"])
    ex["third"][idx] = flags
    P(f"  cut 13 (extract fallback): {int(flags.sum())} flagged; neighbours outside [250, 500) pc dropped before any dmu: {ndrop} "
      f"({time.time() - t1:.0f} s)")
    ex["AV_ok"] = av_ok
    keep, flow, table = fc(S, a, b, R, ex)
    res["flow_total"] = flow
    for nm, v in flow:
        P(f"    {nm:30s} {v:>8,d}")
    ik = np.flatnonzero(keep)
    aa, bb = a[ik], b[ik]
    sid1, sid2 = S["source_id"][aa], S["source_id"][bb]
    th = B.ang_sep_arcsec(S["ra"][aa], S["dec"][aa], S["ra"][bb], S["dec"][bb])
    ruwe_max = np.maximum(S["ruwe"][aa], S["ruwe"][bb])
    nrv = np.isfinite(S["radial_velocity"][aa]).astype(int) + np.isfinite(S["radial_velocity"][bb]).astype(int)
    reg = set()
    for r in csv.DictReader(open(os.path.join(SH, "catalogue", "wide_binaries_cs1_shell_open.csv"))):
        reg.add((int(r["source_id1"]), int(r["source_id2"])))
    in_reg = np.array([(int(x), int(y)) in reg for x, y in zip(sid1, sid2)])
    cols = list(table)
    extra_cols = dict(theta_arcsec=th, ruwe_max=ruwe_max, n_rv=nrv, in_registered=in_reg.astype(int), R_new=r_src[ik])
    out_csv = os.path.join(scr, "ux1_sample_V.csv")
    with open(out_csv + ".tmp", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(cols + list(extra_cols))
        for j, i in enumerate(ik):
            w.writerow([table[c][i] for c in cols] + [extra_cols[c][j] for c in extra_cols])
    os.replace(out_csv + ".tmp", out_csv)
    dcat = np.asarray(table["d_pc"])[ik]
    assert np.all((dcat >= LO) & (dcat < HI))
    skV = np.asarray(table["sep_kAU"])[ik]
    res["sample_V"] = dict(n=int(len(ik)), sha256=sha256(out_csv), d_min=float(dcat.min()), d_max=float(dcat.max()))
    P(f"  sample V: {len(ik):,d} pairs (d {dcat.min():.1f}-{dcat.max():.1f} pc, asserted in [250, 500)), sha256 {res['sample_V']['sha256'][:16]}")
    mid = (skV >= 2) & (skV < 30)
    res["overlap_registered"] = dict(V_2_30=int(mid.sum()), V_2_30_in_registered=int((mid & in_reg).sum()), registered=len(reg))
    P(f"  V's 2-30 kAU part {mid.sum():,d} pairs, of which {int((mid & in_reg).sum()):,d} are DR4CS1 registered pairs (registered {len(reg):,d})")
    pb = []
    P("  per bin: n | theta >= 4 arcsec | RUWE cleanest / top third | R computed here | sum R")
    Rk = np.asarray(R)[ik]
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        mb = (skV >= lo) & (skV < hi)
        x = dict(lo=lo, hi=hi, n=int(mb.sum()), th4=int((mb & (th >= 4)).sum()), clean=int((mb & (ruwe_max <= 1.0127)).sum()),
                 top=int((mb & (ruwe_max > 1.0386)).sum()), R_new=int((mb & (r_src[ik] == 1)).sum()), sumR=float(Rk[mb].sum()))
        pb.append(x)
        P(f"    {lo:6.2f}-{hi:6.2f}: {x['n']:6d} | {x['th4']:6d} | {x['clean']:6d} / {x['top']:6d} | {x['R_new']:6d} | {x['sumR']:.2f}")
    res["bins_V"] = pb
    res["not_applied"] = ["NSS screen (cut 12)", "vtilde error (cut 15)", "cut 13 cone form: extract fallback instead"]
    res["wall_s"] = time.time() - t0
    P(f"done in {time.time() - t0:.0f} s. " + HDR)
    json.dump(res, open(os.path.join(HERE, "ux1_build.json"), "w"), indent=1, default=str)
    open(os.path.join(HERE, "ux1_build.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
