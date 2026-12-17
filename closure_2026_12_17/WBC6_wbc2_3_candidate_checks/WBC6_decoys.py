#!/usr/bin/env python3
"""WBC6 decoy control (FROZEN_CRITERIA.md section 1) for the WBC2/WBC3 cone chunks.

For each chunk: re-run the wbc2_screen selection (cut-13 literal or orbit-aware vs the nearer
component, G < 22, dpar < 3, bound = v_rel < v_esc) with the nearer-component proper motion shifted
by 10 / 20 km/s in +RA, -RA, +Dec, -Dec (decoys 1-8; decoy 0 = real), then fetch DR4 reliability and
quality flags (ESA TAP) for every bound star and grade R and Q.

Usage: python3 WBC6_decoys.py --work $WBC_WORK --out-dir DIR
  (WBC_WORK holds out_<chunk>/bulk/*.fits, pairs_<chunk>.csv, stage_A_*.npz from WBC2/WBC3)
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

CHUNKS = {  # chunk -> (fits, pairs csv, stage A, wave)
    "c10": ("out_c10/bulk/q1_c10_neighbours.fits", "pairs_c10.csv", "stage_A_wave7A_extra.npz", "WBC2"),
    "c02": ("out_c02/bulk/q1_c02_neighbours.fits", "pairs_c02.csv", "stage_A_wave7A_extra.npz", "WBC2"),
    "ch03": ("out_chae_ch03/bulk/q1_chae_ch03_neighbours.fits", "pairs_ch03.csv", "stage_A_chae.npz", "WBC3"),
    "ch09": ("out_chae_ch09/bulk/q1_chae_ch09_neighbours.fits", "pairs_ch09.csv", "stage_A_chae.npz", "WBC3"),
    "wb7_10": ("out_wb7_10/bulk/q1_wb7_10_neighbours.fits", "pairs_wb7_10.csv", "stage_A_chae.npz", "WBC7"),  # addendum
    "wb8_07": ("out_wb8_07/bulk/q1_wb8_07_neighbours.fits", "pairs_wb8_07.csv", "stage_A_chae.npz", "WBC8"),  # addendum 2
    "wb8_09": ("out_wb8_09/bulk/q1_wb8_09_neighbours.fits", "pairs_wb8_09.csv", "stage_A_chae.npz", "WBC8"),  # addendum 3
}
DEFAULT_CHUNKS = ["c10", "c02", "ch03", "ch09"]
WAVE_CONES = {"WBC2": 13413, "WBC3": 10000, "WBC7": 10000, "WBC8": 10000}
DECOYS = [(0, 0, 0)] + [(k + 1, v, d) for k, (v, d) in enumerate([(v, d) for v in (10, 20) for d in ("+RA", "-RA", "+Dec", "-Dec")])]
TARGETS = {6798197072173560320: ("c10", 994), 1363126412484710656: ("c02", 89), 1683531286297878528: ("ch03", 346),
           5641219336032982144: ("ch09", 80), 5929389823190005504: ("ch09", 567), 6175059719104616064: ("ch09", 973),
           6233808717027514624: ("wb7_10", 5),  # addendum target wb7_10-5
           5083637095296287488: ("wb8_07", 900),  # addendum 2 target wb8_07-900
           6736271134195442304: ("wb8_09", 46)}  # addendum 3 target wb8_09-46


def run_chunk(W, ch):
    fz, pc, sa, wave = CHUNKS[ch]
    Z = np.load(W / sa)
    sid = Z["source_id"].astype(np.int64); order = np.argsort(sid); sid_s = sid[order]
    pairs = pd.read_csv(W / pc, dtype={"source_id1": np.int64, "source_id2": np.int64})
    a_sid = pairs.source_id1.values; b_sid = pairs.source_id2.values
    ia = order[np.searchsorted(sid_s, a_sid)]; ib = order[np.searchsorted(sid_s, b_sid)]
    assert np.all(sid[ia] == a_sid) and np.all(sid[ib] == b_sid)
    g = lambda k, i: Z[k][i].astype(float)  # noqa: E731
    with fits.open(W / fz, memmap=True) as h:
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
    dmean_pair = 0.5 * (1000.0 / g("parallax", ia) + 1000.0 / g("parallax", ib))
    MA = mass_of_MG(g("phot_g_mean_mag", ia) - 5 * np.log10(dmean_pair / 10))
    MB = mass_of_MG(g("phot_g_mean_mag", ib) - 5 * np.log10(dmean_pair / 10))
    rows = []
    for k, v, dirn in DECOYS:
        dmu_shift = v * plxr / 4.74047  # mas/yr for a tangential velocity v at the reference parallax
        sra = dmu_shift * (1 if dirn == "+RA" else -1 if dirn == "-RA" else 0)
        sde = dmu_shift * (1 if dirn == "+Dec" else -1 if dirn == "-Dec" else 0)
        with np.errstate(invalid="ignore", divide="ignore"):
            dra = (pmrar0 + sra) - pmra; dde = (pmdecr0 + sde) - pmdec
            dmu = np.hypot(dra, dde)
            sdmu = np.sqrt((epmrar ** 2 + epmra ** 2) * dra ** 2 + (epmdecr ** 2 + epmdec ** 2) * dde ** 2) / np.where(dmu > 0, dmu, 1.0)
            sdmu = np.where(dmu > 0, sdmu, np.sqrt(epmrar ** 2 + epmra ** 2 + epmdecr ** 2 + epmdec ** 2))
        m = fin & (dpar < 3) & ((dmu < 5 * sdmu) | (dmu < orb + 2 * sdmu))
        idx = np.flatnonzero(m)
        dm = dmean_pair[pid[idx]]
        sep = thr[idx] * dm
        MC = mass_of_MG(G[idx] - 5 * np.log10(dm / 10))
        vrel = 4.74047e-3 * dmu[idx] * dm
        vesc = 42.1 * np.sqrt((MA[pid[idx]] + MB[pid[idx]] + MC) / sep)
        t = pd.DataFrame(dict(chunk=ch, wave=wave, decoy=k, v_shift=v, direction=dirn, pair_id=pid[idx], third_sid=nsid[idx],
                              G=G[idx], th_min=thr[idx], sep_AU=sep, plx=plx[idx], eplx=eplx[idx], dpar_sig=dpar[idx],
                              dmu=dmu[idx], v_rel=vrel, v_esc=vesc, bound_ratio=vrel / vesc))
        t = t.sort_values("th_min").drop_duplicates(["pair_id", "third_sid"])
        rows.append(t.assign(kin=True))
        print(f"[{ch}] decoy {k} ({v} km/s {dirn}): kinematic rows {len(t)}, bound {(t.bound_ratio < 1).sum()}", flush=True)
    return pd.concat(rows, ignore_index=True), len(pairs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True); ap.add_argument("--out-dir", required=True)
    ap.add_argument("--chunks", default=",".join(DEFAULT_CHUNKS), help="comma list; default = the four WBC6 chunks")
    a = ap.parse_args()
    chunks = a.chunks.split(",")
    W = Path(a.work); out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)
    allk, ncones = [], {}
    for ch in chunks:
        t, n = run_chunk(W, ch); allk.append(t); ncones[ch] = n
    K = pd.concat(allk, ignore_index=True)
    B = K[K.bound_ratio < 1].copy()
    F = tap_flags(B.third_sid.unique())
    B = B.merge(F.rename(columns={"source_id": "third_sid"}), on="third_sid", how="left")
    B["R"] = (B.in_gaia_source == True) & (B.quality_flag == 0) & (B.unreliable_astrometry == False)  # noqa: E712
    B["Q"] = B.R & (B.ruwe <= 1.4) & (B.ipd_frac_multi_peak <= 5) & (B.parallax / B.parallax_error >= 5)
    B.to_csv(out / "WBC6_bound_rows_all_decoys.csv", index=False)
    summ = []
    for ch in chunks:
        for k, v, dirn in DECOYS:
            s = B[(B.chunk == ch) & (B.decoy == k)]
            summ.append(dict(chunk=ch, wave=CHUNKS[ch][3], n_cones=ncones[ch], decoy=k, v_shift=v, direction=dirn,
                             kin_rows=int(((K.chunk == ch) & (K.decoy == k)).sum()), bound_rows=len(s),
                             reliable_bound=int(s.R.sum()), reliable_bound_Q=int(s.Q.sum())))
    S = pd.DataFrame(summ); S.to_csv(out / "WBC6_counts_by_decoy.csv", index=False)
    dec = S[S.decoy > 0]
    ctl = []
    waves = sorted(dec.wave.unique())
    for wave, grp in [(w, dec[dec.wave == w]) for w in waves] + [("pooled", dec)]:
        cones = grp.drop_duplicates("chunk").n_cones.sum() * 8
        rb, rq = grp.reliable_bound.sum(), grp.reliable_bound_Q.sum()
        nwave = WAVE_CONES[wave] if wave in WAVE_CONES else sum(WAVE_CONES[w] for w in waves)
        ctl.append(dict(set=wave, decoy_cones=int(cones), rb_matches=int(rb), rbQ_matches=int(rq),
                        rb_rate_per_cone=rb / cones, rbQ_rate_per_cone=rq / cones,
                        rbQ_rate_95ul=(3.0 / cones if rq == 0 else np.nan),
                        expected_rb_in_wave=rb / cones * nwave, expected_rbQ_in_wave=rq / cones * nwave, wave_cones=nwave))
    pd.DataFrame(ctl).to_csv(out / "WBC6_control_summary.csv", index=False)
    per = []
    for sidc, (ch, p) in TARGETS.items():
        if ch not in chunks:
            continue
        real = B[(B.decoy == 0) & (B.third_sid == sidc) & (B.pair_id == p) & (B.chunk == ch)]
        own = K[(K.chunk == ch) & (K.pair_id == p) & (K.decoy > 0)]
        ownb = B[(B.chunk == ch) & (B.pair_id == p) & (B.decoy > 0)]
        r = real.iloc[0] if len(real) else None
        per.append(dict(third_sid=sidc, chunk=ch, pair_id=p, recovered_real=len(real) > 0,
                        R=bool(r.R) if r is not None else None, Q=bool(r.Q) if r is not None else None,
                        ruwe=r.ruwe if r is not None else np.nan, ipd=r.ipd_frac_multi_peak if r is not None else np.nan,
                        plx_over_err=(r.parallax / r.parallax_error) if r is not None else np.nan,
                        bound_ratio=r.bound_ratio if r is not None else np.nan,
                        own_cone_decoy_kin_rows=len(own), own_cone_decoy_bound=len(ownb),
                        own_cone_decoy_reliable_bound=int(ownb.R.sum())))
    P = pd.DataFrame(per); P.to_csv(out / "WBC6_targets_decoy_Q.csv", index=False)
    print(pd.DataFrame(ctl).to_string(index=False)); print(P.to_string(index=False))


if __name__ == "__main__":
    sys.exit(main())
