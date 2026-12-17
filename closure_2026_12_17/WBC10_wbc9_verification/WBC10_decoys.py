#!/usr/bin/env python3
"""WBC10 decoy control on all 10 WBC9 chunks (FROZEN_CRITERIA.md section 1).

Same selection as WBC9_screen_fw.py (cut-13 literal or orbit-aware vs the nearer host component,
G < 22, dpar < 3, mass_of_MG masses, Newtonian v_esc = 42.1 sqrt(M_tot/s_AU), a0-line
v_esc,fw = sqrt2 * 29.7847 sqrt(M_tot/s_AU) * (1 + 1/y)^(1/4), y = G M_tot / (s^2 a0), a0 = 9.36e-11)
and WBC9's cleaning (|dpi|/max(piA,piB) < 0.10, theta > 0.1", s <= 32,000 AU, pi_C > 0), run for the
real host proper motion (decoy 0) and 8 decoys (10 / 20 km/s in +RA, -RA, +Dec, -Dec).
DR4 flags from ESA TAP for every N-bound or FW-bound row; tiers graded with WBC9's clean cuts and
WBC5's Q.

Usage: python3 WBC10_decoys.py --work $WBC_WORK --targets WBC10_targets.csv --out-dir DIR
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "prep_2026/gaia_dr4_prep"))
sys.path.insert(0, str(REPO / "closure_2026_12_16/WBC2_wave7A_companion_sweep"))
from wide_binary_pipeline import mass_of_MG  # noqa: E402
from wbc2_screen import angsep, tap_flags  # noqa: E402

CHUNKS = [f"wb9_{i:02d}" for i in range(1, 11)]
DECOYS = [(0, 0, "real")] + [(k + 1, v, d) for k, (v, d) in enumerate([(v, d) for v in (10, 20) for d in ("+RA", "-RA", "+Dec", "-Dec")])]
GSI, MSUN, AU, A0 = 6.67430e-11, 1.98892e30, 1.495978707e11, 9.36e-11


def run_chunk(W, ch):
    Z = np.load(W / "stage_A_nss.npz")
    sid = Z["source_id"].astype(np.int64); order = np.argsort(sid); sid_s = sid[order]
    pairs = pd.read_csv(W / f"pairs_{ch}.csv", dtype={"source_id1": np.int64, "source_id2": np.int64})
    a_sid = pairs.source_id1.values; b_sid = pairs.source_id2.values
    ia = order[np.searchsorted(sid_s, a_sid)]; ib = order[np.searchsorted(sid_s, b_sid)]
    assert np.all(sid[ia] == a_sid) and np.all(sid[ib] == b_sid)
    g = lambda k, i: Z[k][i].astype(float)  # noqa: E731
    with fits.open(W / f"out_{ch}/bulk/q1_{ch}_neighbours.fits", memmap=True) as h:
        d = h[1].data
        nb = {k: np.asarray(d[k], dtype=np.float64 if d[k].dtype.kind == "f" else np.int64) for k in d.names}
    pid = nb["pair_id"].astype(np.int64); nsid = nb["source_id"].astype(np.int64)
    member = (nsid == a_sid[pid]) | (nsid == b_sid[pid])
    th1 = angsep(g("ra", ia)[pid], g("dec", ia)[pid], nb["ra"], nb["dec"])
    th2 = angsep(g("ra", ib)[pid], g("dec", ib)[pid], nb["ra"], nb["dec"])
    n1 = th1 <= th2
    pick = lambda k: np.where(n1, g(k, ia)[pid], g(k, ib)[pid])  # noqa: E731
    plxr, eplxr, pmrar0, pmdecr0 = pick("parallax"), pick("parallax_error"), pick("pmra"), pick("pmdec")
    epmrar, epmdecr = pick("pmra_error"), pick("pmdec_error")
    thr = np.minimum(th1, th2)
    plx, eplx, pmra, pmdec = nb["parallax"], nb["parallax_error"], nb["pmra"], nb["pmdec"]
    epmra, epmdec, G = nb["pmra_error"], nb["pmdec_error"], nb["phot_g_mean_mag"]
    fin = (np.isfinite(plx) & np.isfinite(pmra) & np.isfinite(pmdec) & np.isfinite(eplx) & np.isfinite(epmra)
           & np.isfinite(epmdec) & ~member & np.isfinite(G) & (G < 22.0))
    with np.errstate(invalid="ignore", divide="ignore"):
        dpar = np.abs(plxr - plx) / np.hypot(eplxr, eplx)
        orb = 0.44428 * plxr ** 1.5 * thr ** -0.5
    pA, pB = g("parallax", ia), g("parallax", ib)
    with np.errstate(invalid="ignore", divide="ignore"):
        dmean_pair = 0.5 * (1000.0 / pA + 1000.0 / pB)
        MA = mass_of_MG(g("phot_g_mean_mag", ia) - 5 * np.log10(dmean_pair / 10))
        MB = mass_of_MG(g("phot_g_mean_mag", ib) - 5 * np.log10(dmean_pair / 10))
        pair_rel = np.abs(pA - pB) / np.maximum(pA, pB)
    rows = []
    for k, v, dirn in DECOYS:
        dmu_shift = v * plxr / 4.74047
        sra = dmu_shift * (1 if dirn == "+RA" else -1 if dirn == "-RA" else 0)
        sde = dmu_shift * (1 if dirn == "+Dec" else -1 if dirn == "-Dec" else 0)
        with np.errstate(invalid="ignore", divide="ignore"):
            dra = (pmrar0 + sra) - pmra; dde = (pmdecr0 + sde) - pmdec
            dmu = np.hypot(dra, dde)
            sdmu = np.sqrt((epmrar ** 2 + epmra ** 2) * dra ** 2 + (epmdecr ** 2 + epmdec ** 2) * dde ** 2) / np.where(dmu > 0, dmu, 1.0)
            sdmu = np.where(dmu > 0, sdmu, np.sqrt(epmrar ** 2 + epmra ** 2 + epmdecr ** 2 + epmdec ** 2))
        m = fin & (dpar < 3) & ((dmu < 5 * sdmu) | (dmu < orb + 2 * sdmu))
        idx = np.flatnonzero(m)
        p = pid[idx]
        dm = dmean_pair[p]
        sep = thr[idx] * dm
        with np.errstate(invalid="ignore", divide="ignore"):
            MC = mass_of_MG(G[idx] - 5 * np.log10(dm / 10))
            Mt = MA[p] + MB[p] + MC
            vrel = 4.74047e-3 * dmu[idx] * dm
            vesc = 42.1 * np.sqrt(Mt / sep)
            y = GSI * Mt * MSUN / (sep * AU) ** 2 / A0
            vescfw = np.sqrt(2.0) * 29.7847 * np.sqrt(Mt / sep) * (1.0 + 1.0 / y) ** 0.25
        t = pd.DataFrame(dict(chunk=ch, decoy=k, v_shift=v, direction=dirn, pair_id=p, third_sid=nsid[idx], G=G[idx],
                              th_min=thr[idx], sep_AU=sep, plx=plx[idx], eplx=eplx[idx], dpar_sig=dpar[idx], dmu=dmu[idx],
                              v_rel=vrel, v_esc=vesc, v_esc_fw=vescfw, y_fw=y, bound_ratio=vrel / vesc, pair_plx_rel=pair_rel[p]))
        t = t.sort_values("th_min").drop_duplicates(["pair_id", "third_sid"])
        t["clean_geom"] = (t.pair_plx_rel < 0.10) & (t.th_min > 0.1) & (t.sep_AU <= 32000) & (t.plx > 0)
        t["N_bound"] = t.bound_ratio < 1
        t["FW_only"] = (t.bound_ratio >= 1) & (t.v_rel < t.v_esc_fw)
        rows.append(t)
        print(f"[{ch}] decoy {k} ({v} {dirn}): kin {len(t)}, N-bound {int(t.N_bound.sum())}, FW-only {int(t.FW_only.sum())}", flush=True)
    return pd.concat(rows, ignore_index=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True); ap.add_argument("--targets", required=True); ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    W = Path(a.work); out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)
    K = pd.concat([run_chunk(W, ch) for ch in CHUNKS], ignore_index=True)
    K.to_csv(out / "WBC10_kinematic_all.csv.gz", index=False)
    B = K[(K.N_bound | K.FW_only) & K.clean_geom].copy()
    F = tap_flags(B.third_sid.unique())
    B = B.merge(F.rename(columns={"source_id": "third_sid"}), on="third_sid", how="left")
    B["R"] = (B.in_gaia_source == True) & (B.quality_flag == 0) & (B.unreliable_astrometry == False)  # noqa: E712
    B["Q5"] = B.R & (B.ruwe <= 1.4) & (B.ipd_frac_multi_peak <= 5) & (B.parallax / B.parallax_error >= 5)
    B["Q9"] = B.R & (B.ruwe <= 1.2) & (B.astrometric_excess_noise <= 0.5) & (B.ipd_frac_multi_peak <= 10) & (B.matched_transits >= 30)
    B.to_csv(out / "WBC10_bound_rows_all_decoys.csv", index=False)
    S = []
    for k, v, dirn in DECOYS:
        s = B[B.decoy == k]
        S.append(dict(decoy=k, v_shift=v, direction=dirn,
                      **{f"{tier}_{q}": int((s[tier] & s[q]).sum()) for tier in ("N_bound", "FW_only") for q in ("R", "Q9", "Q5")}))
    S = pd.DataFrame(S); S.to_csv(out / "WBC10_counts_by_decoy.csv", index=False)
    real, dec = S[S.decoy == 0].iloc[0], S[S.decoy > 0]
    C = []
    for col in [c for c in S.columns if c.startswith(("N_bound", "FW_only"))]:
        mu = dec[col].mean()
        C.append(dict(tier=col, real=int(real[col]), decoy_mean=mu, decoy_min=int(dec[col].min()), decoy_max=int(dec[col].max()),
                      excess_sigma=(real[col] - mu) / np.sqrt(mu) if mu > 0 else np.inf))
    C = pd.DataFrame(C); C.to_csv(out / "WBC10_control_summary.csv", index=False)
    print(C.to_string(index=False))
    T = pd.read_csv(a.targets, dtype={"third_sid": np.int64})
    own = []
    for t in T.itertuples():
        o = B[(B.chunk == t.chunk) & (B.pair_id == t.pair_id) & (B.decoy > 0) & B.R]
        r = B[(B.chunk == t.chunk) & (B.pair_id == t.pair_id) & (B.third_sid == t.third_sid) & (B.decoy == 0)]
        own.append(dict(third_sid=t.third_sid, chunk=t.chunk, pair_id=t.pair_id, recovered=len(r) > 0,
                        N_bound=bool(r.N_bound.iloc[0]) if len(r) else None, FW_only=bool(r.FW_only.iloc[0]) if len(r) else None,
                        Q5=bool(r.Q5.iloc[0]) if len(r) else None, Q9=bool(r.Q9.iloc[0]) if len(r) else None,
                        own_cone_decoy_reliable=len(o)))
    pd.DataFrame(own).to_csv(out / "WBC10_targets_decoy.csv", index=False)


if __name__ == "__main__":
    sys.exit(main())
