#!/usr/bin/env python3
"""WBC16 section 2: real-vs-decoy screen in each target's own DR4 field (FROZEN_CRITERIA.md).

Fetch: one gaiadr4.all_source_astrometry cone per target host pair by ESA TAP (G from gaiadr4.gaia_source),
centred on the pair midpoint, radius 30*plx_pair" + half the host separation; cached one CSV per pair.
Screen: WBC10's selection (cut-13 literal or orbit-aware vs the nearer host component, dpar < 3, G < 22,
mass_of_MG masses, Newtonian v_esc = 42.1 sqrt(M/s), a0-line v_esc,fw = sqrt2 29.7847 sqrt(M/s) (1+1/y)^(1/4),
a0 = 9.36e-11, WBC9 geometry cleaning) for the real host motion and 8 decoys (10/20 km/s in +-RA, +-Dec),
keeping stars within 30*plx_pair" of the nearer component. DR4 reliability flags for every bound row.

Usage: python3 WBC16_fields.py --targets WBC16_targets.csv --stage-a STAGE_A.npz --cache DIR --out-dir DIR [--workers 4]
"""
import argparse
import io
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "prep_2026/gaia_dr4_prep"))
sys.path.insert(0, str(REPO / "closure_2026_12_16/WBC2_wave7A_companion_sweep"))
from wide_binary_pipeline import mass_of_MG  # noqa: E402
from wbc2_screen import angsep, tap_flags  # noqa: E402

TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
DECOYS = [(0, 0, "real")] + [(k + 1, v, d) for k, (v, d) in enumerate([(v, d) for v in (10, 20) for d in ("+RA", "-RA", "+Dec", "-Dec")])]
GSI, MSUN, AU, A0 = 6.67430e-11, 1.98892e30, 1.495978707e11, 9.36e-11
COLS = "a.source_id,a.ra,a.dec,a.parallax,a.parallax_error,a.pmra,a.pmdec,a.pmra_error,a.pmdec_error,g.phot_g_mean_mag"


def hosts(T, stage_a):
    Z = np.load(stage_a)
    sid = Z["source_id"].astype(np.int64)
    H = pd.DataFrame({k: Z[k] for k in ("ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error", "phot_g_mean_mag")})
    H["source_id"] = sid
    H = H.drop_duplicates("source_id").set_index("source_id")
    P = T[["sid_A", "sid_B"]].drop_duplicates().reset_index(drop=True)
    A = H.loc[P.sid_A.values].reset_index(drop=True).add_suffix("_A")
    B = H.loc[P.sid_B.values].reset_index(drop=True).add_suffix("_B")
    P = pd.concat([P, A, B], axis=1)
    P["plx_pair"] = 0.5 * (P.parallax_A + P.parallax_B)
    P["th_AB"] = angsep(P.ra_A.values, P.dec_A.values, P.ra_B.values, P.dec_B.values)
    P["rmax"] = 30.0 * P.plx_pair
    P["ra_c"] = 0.5 * (P.ra_A + P.ra_B)
    P["dec_c"] = 0.5 * (P.dec_A + P.dec_B)
    P["rad_deg"] = (P.rmax + 0.5 * P.th_AB + 2.0) / 3600.0
    return P


def fname(cache, sa, sb):
    return cache / f"field_{int(sa)}_{int(sb)}.csv"


def fetch_one(row, cache):
    f = fname(cache, row.sid_A, row.sid_B)
    if f.exists() and f.stat().st_size > 0:
        return "cached"
    q = (f"select {COLS} from gaiadr4.all_source_astrometry a left join gaiadr4.gaia_source g on g.source_id=a.source_id "
         f"where 1=contains(point('ICRS',a.ra,a.dec),circle('ICRS',{row.ra_c:.8f},{row.dec_c:.8f},{row.rad_deg:.6f}))")
    r = ""
    for attempt in range(8):
        r = subprocess.run(["curl", "-s", "-m", "600", "-X", "POST", TAP, "--data-urlencode", "REQUEST=doQuery",
                            "--data-urlencode", "LANG=ADQL", "--data-urlencode", "FORMAT=csv", "--data-urlencode", "QUERY=" + q],
                           capture_output=True, text=True).stdout
        if r.startswith("source_id"):
            tmp = f.with_suffix(".tmp")
            tmp.write_text(r)
            tmp.rename(f)
            return "ok"
        time.sleep(10 * (attempt + 1))
    return "FAILED " + r[:120].replace("\n", " ")


def screen(P, cache):
    rows = []
    for i, h in P.iterrows():
        sa, sb = int(P.at[i, "sid_A"]), int(P.at[i, "sid_B"])  # exact int64 ids (iterrows casts the row to float64)
        f = fname(cache, sa, sb)
        if not f.exists():
            continue
        nb = pd.read_csv(f, dtype={"source_id": np.int64})
        nb = nb[(nb.source_id != sa) & (nb.source_id != sb)]
        th1 = angsep(h.ra_A, h.dec_A, nb.ra.values, nb.dec.values)
        th2 = angsep(h.ra_B, h.dec_B, nb.ra.values, nb.dec.values)
        n1 = th1 <= th2
        X = lambda k: np.where(n1, h[k + "_A"], h[k + "_B"])  # noqa: E731
        plxr, eplxr, pmrar0, pmdecr0, epmrar, epmdecr = (X(k) for k in ("parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error"))
        thr = np.minimum(th1, th2)
        plx, eplx, pmra, pmdec = (nb[k].values.astype(float) for k in ("parallax", "parallax_error", "pmra", "pmdec"))
        epmra, epmdec, G = (nb[k].values.astype(float) for k in ("pmra_error", "pmdec_error", "phot_g_mean_mag"))
        fin = (np.isfinite(plx) & np.isfinite(pmra) & np.isfinite(pmdec) & np.isfinite(eplx) & np.isfinite(epmra)
               & np.isfinite(epmdec) & np.isfinite(G) & (G < 22.0) & (thr <= h.rmax))
        with np.errstate(invalid="ignore", divide="ignore"):
            dpar = np.abs(plxr - plx) / np.hypot(eplxr, eplx)
            orb = 0.44428 * plxr ** 1.5 * thr ** -0.5
            dm = 0.5 * (1000.0 / h.parallax_A + 1000.0 / h.parallax_B)
            MA = mass_of_MG(np.array([h.phot_g_mean_mag_A - 5 * np.log10(dm / 10)]))[0]
            MB = mass_of_MG(np.array([h.phot_g_mean_mag_B - 5 * np.log10(dm / 10)]))[0]
            if sa == sb:  # WBC16: a single (acceleration-solution) host enters once
                MB = 0.0
            pair_rel = abs(h.parallax_A - h.parallax_B) / max(h.parallax_A, h.parallax_B)
        for k, v, dirn in DECOYS:
            sh = v * plxr / 4.74047
            sra = sh * (1 if dirn == "+RA" else -1 if dirn == "-RA" else 0)
            sde = sh * (1 if dirn == "+Dec" else -1 if dirn == "-Dec" else 0)
            with np.errstate(invalid="ignore", divide="ignore"):
                dra = (pmrar0 + sra) - pmra
                dde = (pmdecr0 + sde) - pmdec
                dmu = np.hypot(dra, dde)
                sdmu = np.sqrt((epmrar ** 2 + epmra ** 2) * dra ** 2 + (epmdecr ** 2 + epmdec ** 2) * dde ** 2) / np.where(dmu > 0, dmu, 1.0)
                sdmu = np.where(dmu > 0, sdmu, np.sqrt(epmrar ** 2 + epmra ** 2 + epmdecr ** 2 + epmdec ** 2))
            m = fin & (dpar < 3) & ((dmu < 5 * sdmu) | (dmu < orb + 2 * sdmu))
            idx = np.flatnonzero(m)
            if not len(idx):
                continue
            sep = thr[idx] * dm
            with np.errstate(invalid="ignore", divide="ignore"):
                MC = mass_of_MG(G[idx] - 5 * np.log10(dm / 10))
                Mt = MA + MB + MC
                vrel = 4.74047e-3 * dmu[idx] * dm
                vesc = 42.1 * np.sqrt(Mt / sep)
                y = GSI * Mt * MSUN / (sep * AU) ** 2 / A0
                vescfw = np.sqrt(2.0) * 29.7847 * np.sqrt(Mt / sep) * (1.0 + 1.0 / y) ** 0.25
            rows.append(pd.DataFrame(dict(sid_A=sa, sid_B=sb, decoy=k, v_shift=v, direction=dirn,
                                          third_sid=nb.source_id.values[idx], G=G[idx], th_min=thr[idx], sep_AU=sep,
                                          plx=plx[idx], v_rel=vrel, v_esc=vesc, v_esc_fw=vescfw, bound_ratio=vrel / vesc,
                                          pair_plx_rel=pair_rel)))
    K = pd.concat(rows, ignore_index=True)
    K["clean_geom"] = (K.pair_plx_rel < 0.10) & (K.th_min > 0.1) & (K.sep_AU <= 32000) & (K.plx > 0)
    K["N_bound"] = K.bound_ratio < 1
    K["FW_only"] = (K.bound_ratio >= 1) & (K.v_rel < K.v_esc_fw)
    return K


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", required=True); ap.add_argument("--stage-a", required=True)
    ap.add_argument("--cache", required=True); ap.add_argument("--out-dir", required=True)
    ap.add_argument("--workers", type=int, default=4); ap.add_argument("--fetch-only", action="store_true")
    ap.add_argument("--reverse", action="store_true", help="fetch the fields in reverse order (a second fetcher sharing the cache)")
    a = ap.parse_args()
    cache = Path(a.cache); cache.mkdir(parents=True, exist_ok=True)
    out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)
    T = pd.read_csv(a.targets, dtype={"third_sid": np.int64, "sid_A": np.int64, "sid_B": np.int64})
    P = hosts(T, a.stage_a)
    print(f"{len(T)} targets in {len(P)} host fields", flush=True)
    with ThreadPoolExecutor(a.workers) as ex:
        res = list(ex.map(lambda r: fetch_one(r, cache), list((P.iloc[::-1] if a.reverse else P).itertuples(index=False))))
    bad = [r for r in res if r.startswith("FAILED")]
    print(f"fetch: {sum(r == 'ok' for r in res)} new, {sum(r == 'cached' for r in res)} cached, {len(bad)} failed", flush=True)
    if a.fetch_only or bad:
        for b in bad[:5]:
            print(b)
        return 2 if bad else 0
    K = screen(P, cache)
    B = K[(K.N_bound | K.FW_only) & K.clean_geom].copy()
    F = tap_flags(B.third_sid.unique())
    B = B.merge(F.rename(columns={"source_id": "third_sid"}), on="third_sid", how="left")
    B["R"] = (B.in_gaia_source == True) & (B.quality_flag == 0) & (B.unreliable_astrometry == False)  # noqa: E712
    keep = ["sid_A", "sid_B", "decoy", "v_shift", "direction", "third_sid", "G", "th_min", "sep_AU", "plx", "v_rel", "v_esc",
            "v_esc_fw", "bound_ratio", "N_bound", "FW_only", "R"]
    B[keep].to_csv(out / "WBC16_field_bound_rows.csv", index=False)
    S = []
    for k, v, dirn in DECOYS:
        s = B[(B.decoy == k) & B.R]
        S.append(dict(decoy=k, v_shift=v, direction=dirn, N_bound_R=int(s.N_bound.sum()), FW_only_R=int(s.FW_only.sum())))
    S = pd.DataFrame(S)
    S.to_csv(out / "WBC16_field_counts_by_decoy.csv", index=False)
    real, dec = S[S.decoy == 0].iloc[0], S[S.decoy > 0]
    C = []
    for col in ("N_bound_R", "FW_only_R"):
        mu = dec[col].mean()
        C.append(dict(tier=col, fields=len(P), real=int(real[col]), decoy_mean=mu, chance_fraction=mu / real[col] if real[col] else np.nan,
                      excess_sigma=(real[col] - mu) / np.sqrt(mu) if mu > 0 else np.inf))
    C = pd.DataFrame(C)
    C.to_csv(out / "WBC16_field_control_summary.csv", index=False)
    print(C.to_string(index=False))
    own = []
    for t in T.itertuples():
        f = B[(B.sid_A == t.sid_A) & (B.sid_B == t.sid_B)]
        r = f[(f.third_sid == t.third_sid) & (f.decoy == 0)]
        tier_col = "FW_only" if t.tier == "framework_only" else "N_bound"
        own.append(dict(third_sid=t.third_sid, tier=t.tier, recovered=bool(len(r) and r[tier_col].iloc[0]),
                        own_field_decoy_R=int(((f.decoy > 0) & f.R).sum()),
                        own_field_decoy_R_same_tier=int(((f.decoy > 0) & f.R & f[tier_col]).sum())))
    O = pd.DataFrame(own)
    O["BUSY_FIELD"] = O.own_field_decoy_R_same_tier >= 1
    O.to_csv(out / "WBC16_targets_decoy.csv", index=False)
    print(f"recovered {int(O.recovered.sum())}/{len(O)}; BUSY_FIELD {int(O.BUSY_FIELD.sum())}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
