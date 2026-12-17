#!/usr/bin/env python3
"""WBC5: widened co-moving companion search in the 8,769 DR4 candidate-pair cones (see FROZEN_CRITERIA.md).

Tracks (per neighbour row, pair members excluded, finite 5-parameter astrometry):
  T0  WBC1 twin: nearer component as reference, G<20, dpar<3 and (dmu<5 sdmu or dmu<orb+2 sdmu)
  T1  as T0 with G<22
  T2  A and B tested separately; G<22, dpar<3 and v_rel - 2 sigma_v < v_esc for at least one reference
Decoys: reference PM + 10 or 20 km/s in +RA/-RA/+Dec/-Dec (8 per cone), everything else unchanged.

Stage 1 (default):   python3 WBC5_search.py --stage select   -> work/sel_rows.parquet-like CSV + ids to flag
Stage 2:             python3 WBC5_search.py --stage flags    -> fetch DR4 all_source_astrometry flags (ESA TAP)
Stage 3:             python3 WBC5_search.py --stage grade    -> WBC5_* result CSVs + printed counts
Work files (large) go to --work (default: a scratch dir outside the repo); compact results to this folder.
"""
import argparse
import io
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
if os.environ.get("WBC_REPO"):
    REPO = Path(os.environ["WBC_REPO"])
REL = REPO / "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02"
CONES = REPO / "real_research/data/widebinaries/dr4_extract_bulk/dp3_q1_bulk_early/q1_dr4_all_neighbours.fits"
sys.path.insert(0, str(REPO / "prep_2026/gaia_dr4_prep"))
from wide_binary_pipeline import mass_of_MG  # noqa: E402

K = 4.74047e-3
TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
FLAG_COLS = ("source_id,in_gaia_source,quality_flag,spurious_class,unreliable_astrometry,astro_pipeline,"
             "parallax,parallax_error,parallax_over_error,pmra,pmdec,pmra_error,pmdec_error,ruwe,ipd_frac_multi_peak,"
             "astrometric_excess_noise,matched_transits,visibility_periods_used")
DECOYS = [(0, 0.0, 0.0)] + [(k + 1, v * c, v * s) for k, (v, c, s) in enumerate(
    [(10, 1, 0), (10, -1, 0), (10, 0, 1), (10, 0, -1), (20, 1, 0), (20, -1, 0), (20, 0, 1), (20, 0, -1)])]


def angsep(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    h = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(h, 0, 1)))) * 3600


def load():
    z = np.load(REL / "stage_A_nss0.npz")
    sid = z["source_id"]
    order = np.argsort(sid)
    sid_s = sid[order]

    def row_of(s):
        s = np.asarray(s, dtype=np.int64)
        idx = np.searchsorted(sid_s, s)
        assert np.all(sid_s[idx] == s)
        return order[idx]

    cand = pd.read_csv(REL / "candidates_dr4.csv")
    final = pd.read_csv(REL / "wide_binaries_dr4.csv")
    kf = set(zip(final.source_id1.astype(np.int64), final.source_id2.astype(np.int64)))
    a_sid = cand.source_id1.values.astype(np.int64)
    b_sid = cand.source_id2.values.astype(np.int64)
    ia, ib = row_of(a_sid), row_of(b_sid)
    with fits.open(CONES, memmap=True) as h:
        d = h[1].data
        nb = {k: (np.asarray(d[k], dtype=np.float64) if d[k].dtype.kind == "f" else np.asarray(d[k]))
              for k in ["pair_id", "comp", "source_id", "ra", "dec", "parallax", "parallax_error",
                        "pmra", "pmdec", "pmra_error", "pmdec_error", "phot_g_mean_mag"]}
    return z, cand, kf, a_sid, b_sid, ia, ib, nb


def ref_arrays(z, idx, pid):
    g = lambda k: z[k][idx][pid].astype(float)  # noqa: E731
    return dict(ra=g("ra"), dec=g("dec"), plx=g("parallax"), eplx=g("parallax_error"), pmra=g("pmra"),
                pmdec=g("pmdec"), epmra=g("pmra_error"), epmdec=g("pmdec_error"))


def kin(ref, nb, th, dmu_off_ra, dmu_off_dec):
    """kinematic quantities vs one reference; decoy offsets (mas/yr) are added to the reference PM."""
    with np.errstate(invalid="ignore", divide="ignore"):
        dpar = np.abs(ref["plx"] - nb["parallax"]) / np.hypot(ref["eplx"], nb["parallax_error"])
        dra = ref["pmra"] + dmu_off_ra - nb["pmra"]
        dde = ref["pmdec"] + dmu_off_dec - nb["pmdec"]
        dmu = np.hypot(dra, dde)
        s2ra = ref["epmra"] ** 2 + nb["pmra_error"] ** 2
        s2de = ref["epmdec"] ** 2 + nb["pmdec_error"] ** 2
        sdmu = np.where(dmu > 0, np.sqrt(s2ra * dra ** 2 + s2de * dde ** 2) / dmu, np.sqrt(s2ra + s2de))
        orb = 0.44428 * ref["plx"] ** 1.5 * th ** -0.5
    return dpar, dmu, sdmu, orb


def stage_select(work):
    z, cand, kf, a_sid, b_sid, ia, ib, nb = load()
    pid = nb["pair_id"].astype(int)
    nbsid = nb["source_id"].astype(np.int64)
    member = (nbsid == a_sid[pid]) | (nbsid == b_sid[pid])
    A = ref_arrays(z, ia, pid)
    B = ref_arrays(z, ib, pid)
    thA = angsep(A["ra"], A["dec"], nb["ra"], nb["dec"])
    thB = angsep(B["ra"], B["dec"], nb["ra"], nb["dec"])
    G = nb["phot_g_mean_mag"]
    fin = (np.isfinite(nb["parallax"]) & np.isfinite(nb["pmra"]) & np.isfinite(nb["pmdec"])
           & np.isfinite(nb["parallax_error"]) & np.isfinite(nb["pmra_error"]) & np.isfinite(nb["pmdec_error"])
           & ~member & np.isfinite(G))
    # masses (pair-mean distance, as WBC1)
    plxA_p = z["parallax"][ia].astype(float); plxB_p = z["parallax"][ib].astype(float)
    dmean_p = 0.5 * (1000 / plxA_p + 1000 / plxB_p)
    MA_p = mass_of_MG(z["phot_g_mean_mag"][ia].astype(float) - 5 * np.log10(dmean_p / 10))
    MB_p = mass_of_MG(z["phot_g_mean_mag"][ib].astype(float) - 5 * np.log10(dmean_p / 10))
    MC = mass_of_MG(G - 5 * np.log10(dmean_p[pid] / 10))
    Mtot = MA_p[pid] + MB_p[pid] + MC
    nearA = thA <= thB
    frames = []
    for dk, vra, vde in DECOYS:
        res = {}
        for tag, R, th in (("A", A, thA), ("B", B, thB)):
            off_ra = vra * R["plx"] / 4.74047  # km/s -> mas/yr at the reference distance
            off_de = vde * R["plx"] / 4.74047
            dpar, dmu, sdmu, orb = kin(R, nb, th, off_ra, off_de)
            d_ref = 1000 / R["plx"]
            s_AU = th * d_ref
            vrel = K * dmu * d_ref
            sv = K * sdmu * d_ref
            with np.errstate(invalid="ignore", divide="ignore"):
                vesc = 42.1 * np.sqrt(Mtot / s_AU)
            res[tag] = dict(dpar=dpar, dmu=dmu, sdmu=sdmu, orb=orb, vrel=vrel, sv=sv, vesc=vesc, th=th, s_AU=s_AU)
        # T0/T1: nearer component
        nr = {k: np.where(nearA, res["A"][k], res["B"][k]) for k in res["A"]}
        kin01 = fin & (nr["dpar"] < 3) & ((nr["dmu"] < 5 * nr["sdmu"]) | (nr["dmu"] < nr["orb"] + 2 * nr["sdmu"]))
        t0 = kin01 & (G < 20)
        t1 = kin01 & (G < 22)
        t2A = fin & (G < 22) & (res["A"]["dpar"] < 3) & (res["A"]["vrel"] - 2 * res["A"]["sv"] < res["A"]["vesc"])
        t2B = fin & (G < 22) & (res["B"]["dpar"] < 3) & (res["B"]["vrel"] - 2 * res["B"]["sv"] < res["B"]["vesc"])
        t2 = t2A | t2B
        m = t0 | t1 | t2
        idx = np.nonzero(m)[0]
        f = pd.DataFrame(dict(decoy=dk, row=idx, pair_id=pid[idx], source_id=nbsid[idx], G=G[idx],
                              ra=nb["ra"][idx], dec=nb["dec"][idx], plx=nb["parallax"][idx],
                              eplx=nb["parallax_error"][idx], pmra=nb["pmra"][idx], pmdec=nb["pmdec"][idx],
                              near=np.where(nearA[idx], "A", "B"), T0=t0[idx], T1=t1[idx], T2A=t2A[idx], T2B=t2B[idx],
                              M_C=MC[idx], M_tot=Mtot[idx]))
        for tag in ("A", "B"):
            for k in ("th", "s_AU", "dpar", "dmu", "sdmu", "vrel", "sv", "vesc"):
                f[f"{k}_{tag}"] = res[tag][k][idx]
            f[f"br_{tag}"] = f[f"vrel_{tag}"] / f[f"vesc_{tag}"]
        f["br_near"] = np.where(f.near == "A", f.br_A, f.br_B)
        frames.append(f)
        print(f"decoy {dk} ({vra:+.0f},{vde:+.0f} km/s): T0 rows {t0.sum()}, T1 {t1.sum()}, T2 {t2.sum()} "
              f"(A {t2A.sum()}, B {t2B.sum()}); unique stars T1 {len(np.unique(nbsid[t1]))}, T2 {len(np.unique(nbsid[t2]))}",
              flush=True)
    S = pd.concat(frames, ignore_index=True)
    S["sid_A"] = a_sid[S.pair_id.values]; S["sid_B"] = b_sid[S.pair_id.values]
    S["in_final_dr4"] = [(a, b) in kf for a, b in zip(S.sid_A, S.sid_B)]
    S["M_A"] = MA_p[S.pair_id.values]; S["M_B"] = MB_p[S.pair_id.values]
    S["plx_A"] = plxA_p[S.pair_id.values]; S["plx_B"] = plxB_p[S.pair_id.values]
    S["G_A"] = z["phot_g_mean_mag"][ia][S.pair_id.values]; S["G_B"] = z["phot_g_mean_mag"][ib][S.pair_id.values]
    S.to_csv(work / "sel_rows.csv", index=False)
    ids = np.unique(S.source_id.values)
    pd.Series(ids, name="source_id").to_csv(work / "ids_to_flag.csv", index=False)
    print("rows", len(S), "unique ids to flag", len(ids))


def tap(q, tries=5, timeout=300):
    for attempt in range(tries):
        r = subprocess.run(["curl", "-s", "-m", str(timeout), "-X", "POST", TAP, "--data-urlencode", "REQUEST=doQuery",
                            "--data-urlencode", "LANG=ADQL", "--data-urlencode", "FORMAT=csv",
                            "--data-urlencode", "QUERY=" + q], capture_output=True, text=True).stdout
        if r and not r.lstrip().startswith("<"):
            return r
        time.sleep(3 + 3 * attempt)
    raise RuntimeError("TAP failed: " + r[:300])


def stage_flags(work, chunk=350):
    ids = pd.read_csv(work / "ids_to_flag.csv").source_id.values.astype(np.int64)
    outf = work / "flags.csv"
    done = set(pd.read_csv(outf).source_id.astype(np.int64)) if outf.exists() else set()
    todo = np.array([i for i in ids if i not in done], dtype=np.int64)
    print(f"{len(ids)} ids, {len(done)} cached, {len(todo)} to fetch", flush=True)
    for i in range(0, len(todo), chunk):
        ch = todo[i:i + chunk]
        q = f"select {FLAG_COLS} from gaiadr4.all_source_astrometry where source_id in ({','.join(map(str, ch.tolist()))})"
        t = pd.read_csv(io.StringIO(tap(q)), dtype={"source_id": np.int64})
        t.to_csv(outf, mode="a", header=not outf.exists(), index=False)
        print(f"  batch {i // chunk}: {len(t)} rows", flush=True)


def tobool(s):
    return s.astype(str).str.lower().map({"true": True, "false": False, "1": True, "0": False})


def stage_grade(work):
    S = pd.read_csv(work / "sel_rows.csv")
    F = pd.read_csv(work / "flags.csv").drop_duplicates("source_id")
    for c in ("in_gaia_source", "unreliable_astrometry"):
        F[c] = tobool(F[c])
    F = F.rename(columns={c: c + "_asa" for c in F.columns if c != "source_id"})
    S = S.merge(F, on="source_id", how="left")
    S["R"] = (S.in_gaia_source_asa == True) & (S.quality_flag_asa == 0) & (S.unreliable_astrometry_asa == False)  # noqa: E712
    S["Q"] = S.R & (S.ruwe_asa <= 1.4) & (S.ipd_frac_multi_peak_asa <= 5) & (S.parallax_over_error_asa >= 5)
    S["T2"] = S.T2A | S.T2B
    S["bound_T01"] = S.br_near < 1
    S["bound_T2A"] = S.T2A & (S.br_A < 1)
    S["bound_T2B"] = S.T2B & (S.br_B < 1)
    S["bound_T2"] = S.bound_T2A | S.bound_T2B
    S["br_best"] = np.where(S.T2A & S.T2B, np.minimum(S.br_A, S.br_B), np.where(S.T2A, S.br_A, np.where(S.T2B, S.br_B, S.br_near)))
    S["hit_T0"] = S.T0 & S.R & S.bound_T01
    S["hit_T1"] = S.T1 & S.R & S.bound_T01
    S["hit_T2"] = S.T2 & S.R & S.bound_T2
    S["marg_T2"] = S.T2 & S.R & ~S.bound_T2
    S["hit_any"] = S.hit_T0 | S.hit_T1 | S.hit_T2
    npair = 8769
    # counts
    rows = []
    for dk in sorted(S.decoy.unique()):
        s = S[S.decoy == dk]
        r = dict(decoy=dk)
        for t in ("T0", "T1"):
            r[f"{t}_rows"] = int(s[t].sum()); r[f"{t}_uniq"] = s.loc[s[t], "source_id"].nunique()
            r[f"{t}_R"] = int((s[t] & s.R).sum()); r[f"{t}_hit_rows"] = int(s[f"hit_{t}"].sum())
            r[f"{t}_hit_pairs"] = s.loc[s[f"hit_{t}"], "pair_id"].nunique()
            r[f"{t}_hit_Q"] = int((s[f"hit_{t}"] & s.Q).sum())
        r["T2_rows"] = int(s.T2.sum()); r["T2_uniq"] = s.loc[s.T2, "source_id"].nunique()
        r["T2_R"] = int((s.T2 & s.R).sum()); r["T2_hit_rows"] = int(s.hit_T2.sum())
        r["T2_hit_pairs"] = s.loc[s.hit_T2, "pair_id"].nunique(); r["T2_hit_Q"] = int((s.hit_T2 & s.Q).sum())
        r["T2_marginal_rows"] = int(s.marg_T2.sum())
        r["any_hit_pairs"] = s.loc[s.hit_any, "pair_id"].nunique()
        r["any_hit_Q_pairs"] = s.loc[s.hit_any & s.Q, "pair_id"].nunique()
        rows.append(r)
    C = pd.DataFrame(rows)
    C.to_csv(HERE / "WBC5_counts_by_decoy.csv", index=False)
    print(C.T.to_string())
    dec = C[C.decoy > 0]
    ctrl = dict()
    for col in ("T0_hit_pairs", "T1_hit_pairs", "T2_hit_pairs", "any_hit_pairs", "any_hit_Q_pairs"):
        ctrl[col + "_per_cone"] = dec[col].mean() / npair
        ctrl[col + "_expected_in_real"] = dec[col].mean()
        ctrl[col + "_real"] = int(C.loc[C.decoy == 0, col].iloc[0])
    pd.Series(ctrl).to_csv(HERE / "WBC5_control_summary.csv", header=["value"])
    print(pd.Series(ctrl).to_string())
    # per-cone decoy matches
    dm = S[(S.decoy > 0) & S.hit_any].groupby("pair_id").size().rename("n_decoy_hits_in_cone")
    real = S[(S.decoy == 0) & (S.hit_any | S.marg_T2)].copy()
    real = real.merge(dm, left_on="pair_id", right_index=True, how="left").fillna({"n_decoy_hits_in_cone": 0})
    real = real.sort_values(["hit_any", "br_best"], ascending=[False, True])
    keep = ["pair_id", "source_id", "sid_A", "sid_B", "near", "G", "G_A", "G_B", "ra", "dec", "plx", "eplx", "plx_A", "plx_B",
            "pmra", "pmdec", "th_A", "th_B", "s_AU_A", "s_AU_B", "dpar_A", "dpar_B", "dmu_A", "dmu_B", "sdmu_A", "sdmu_B",
            "vrel_A", "vrel_B", "sv_A", "sv_B", "vesc_A", "vesc_B", "br_A", "br_B", "br_near", "br_best", "M_A", "M_B", "M_C",
            "T0", "T1", "T2A", "T2B", "hit_T0", "hit_T1", "hit_T2", "marg_T2", "R", "Q", "ruwe_asa", "ipd_frac_multi_peak_asa",
            "astrometric_excess_noise_asa", "parallax_over_error_asa", "matched_transits_asa", "in_final_dr4",
            "n_decoy_hits_in_cone"]
    real[keep].to_csv(HERE / "WBC5_reliable_bound_and_marginal.csv", index=False)
    print("real reliable+bound rows:", int(real.hit_any.sum()), "pairs", real.loc[real.hit_any, "pair_id"].nunique(),
          "unique stars", real.loc[real.hit_any, "source_id"].nunique(), "; marginal rows", int((real.marg_T2 & ~real.hit_any).sum()))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["select", "flags", "grade"], required=True)
    ap.add_argument("--work", default=os.environ.get("WBC5_WORK", str(Path(__import__("tempfile").gettempdir()) / "wbc5_work")))
    a = ap.parse_args()
    w = Path(a.work); w.mkdir(parents=True, exist_ok=True)
    {"select": stage_select, "flags": stage_flags, "grade": stage_grade}[a.stage](w)
