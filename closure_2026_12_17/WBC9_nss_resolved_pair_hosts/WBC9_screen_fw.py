#!/usr/bin/env python3
"""WBC2 companion screen for a cone-neighbour FITS (wave7A / any pair list).

Given:
  --fits      neighbour cone FITS from w3_cones.py (columns pair_id, comp, source_id, ra, dec,
              parallax, parallax_error, pmra, pmdec, pmra_error, pmdec_error, phot_g_mean_mag)
  --pairs-csv the chunk pairs CSV whose row index is pair_id (source_id1, source_id2)
  --stage-a   stage_A npz with source_id, ra, dec, parallax, parallax_error, pmra, pmdec,
              pmra_error, pmdec_error, ruwe, ipd_frac_multi_peak, astrometric_excess_noise,
              phot_g_mean_mag for the pair stars (ra/dec/plx only are needed for planning)
  --out-dir   output directory
  --tag       tag for output filenames

It applies the cut-13 criteria (literal: dpar<3s & dmu<5*sdmu; orbit-aware:
dmu < 0.44428 plx^1.5 theta^-0.5 + 2 sdmu) relative to the nearer pair component, excludes
pair members, keeps G < --gmax (default 22), then queries Gaia DR4 all_source_astrometry
reliability flags for the flagged third-star ids and reports the reliable+bound ones
(v_rel < v_esc, masses via wide_binary_pipeline.mass_of_MG).

Writes {tag}_candidates.csv (all cut rows with flags/metrics) and {tag}_reliable_bound.csv.
"""
import argparse
import io
import os
import sys
import time
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

REPO = Path(os.environ.get("WBC_REPO", Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(REPO / "prep_2026/gaia_dr4_prep"))
from wide_binary_pipeline import mass_of_MG  # noqa: E402

TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
FLAG_COLS = ("source_id,in_gaia_source,quality_flag,spurious_class,unreliable_astrometry,astro_pipeline,"
             "parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,ruwe,ipd_frac_multi_peak,"
             "astrometric_excess_noise,matched_transits,visibility_periods_used")


def tap_flags(ids, chunk=350):
    """Query DR4 all_source_astrometry reliability flags for a list of int64 source ids."""
    ids = np.unique(np.asarray(ids, dtype=np.int64))
    parts = []
    for i in range(0, len(ids), chunk):
        ch = ids[i:i + chunk]
        q = f"select {FLAG_COLS} from gaiadr4.all_source_astrometry where source_id in ({','.join(map(str, ch.tolist()))})"
        out = None
        for attempt in range(4):
            cmd = ["curl", "-s", "-m", "300", "-X", "POST", TAP,
                   "--data-urlencode", "REQUEST=doQuery", "--data-urlencode", "LANG=ADQL",
                   "--data-urlencode", "FORMAT=csv", "--data-urlencode", "QUERY=" + q]
            r = subprocess.run(cmd, capture_output=True, text=True).stdout
            if r.startswith("source_id"):
                out = r
                break
            time.sleep(2 + 2 * attempt)
        if out is None:
            raise RuntimeError(f"TAP flags query failed for chunk starting {ch[0]}: {r[:200]}")
        parts.append(pd.read_csv(io.StringIO(out), dtype={"source_id": np.int64}))
    F = pd.concat(parts).drop_duplicates("source_id") if parts else pd.DataFrame(columns=["source_id"])
    if len(F) and F["unreliable_astrometry"].dtype != bool:
        F["unreliable_astrometry"] = F["unreliable_astrometry"].astype(str).str.lower().map({"true": True, "false": False})
    return F


def angsep(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    h = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(h, 0, 1)))) * 3600


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fits", required=True)
    ap.add_argument("--pairs-csv", required=True)
    ap.add_argument("--stage-a", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--gmax", type=float, default=22.0)
    ap.add_argument("--skip-tap", action="store_true")
    a = ap.parse_args()
    out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)

    Z = np.load(a.stage_a)
    sid = Z["source_id"].astype(np.int64)
    order = np.argsort(sid); sid_s = sid[order]

    def rows_of(s):
        s = np.asarray(s, dtype=np.int64)
        idx = np.searchsorted(sid_s, s)
        assert np.all(sid_s[idx] == s), "pair source id missing from stage_A"
        return order[idx]

    pairs = pd.read_csv(a.pairs_csv, dtype={"source_id1": np.int64, "source_id2": np.int64})
    a_sid = pairs.source_id1.values; b_sid = pairs.source_id2.values
    ia, ib = rows_of(a_sid), rows_of(b_sid)
    ra1, dec1 = Z["ra"][ia].astype(float), Z["dec"][ia].astype(float)
    ra2, dec2 = Z["ra"][ib].astype(float), Z["dec"][ib].astype(float)
    plx1, eplx1 = Z["parallax"][ia].astype(float), Z["parallax_error"][ia].astype(float)
    plx2, eplx2 = Z["parallax"][ib].astype(float), Z["parallax_error"][ib].astype(float)
    pm1ra, pm1dec = Z["pmra"][ia].astype(float), Z["pmdec"][ia].astype(float)
    pm2ra, pm2dec = Z["pmra"][ib].astype(float), Z["pmdec"][ib].astype(float)
    e1ra, e1dec = Z["pmra_error"][ia].astype(float), Z["pmdec_error"][ia].astype(float)
    e2ra, e2dec = Z["pmra_error"][ib].astype(float), Z["pmdec_error"][ib].astype(float)
    G1, G2 = Z["phot_g_mean_mag"][ia].astype(float), Z["phot_g_mean_mag"][ib].astype(float)

    with fits.open(a.fits, memmap=True) as h:
        d = h[1].data
        nb = {k: np.asarray(d[k], dtype=np.float64 if d[k].dtype.kind == "f" else np.int64) for k in d.names}
    pid = nb["pair_id"].astype(np.int64)
    nsid = nb["source_id"].astype(np.int64)
    member = (nsid == a_sid[pid]) | (nsid == b_sid[pid])

    th1 = angsep(ra1[pid], dec1[pid], nb["ra"], nb["dec"])
    th2 = angsep(ra2[pid], dec2[pid], nb["ra"], nb["dec"])
    near1 = th1 <= th2
    plxr = np.where(near1, plx1[pid], plx2[pid]); eplxr = np.where(near1, eplx1[pid], eplx2[pid])
    pmrar = np.where(near1, pm1ra[pid], pm2ra[pid]); pmdecr = np.where(near1, pm1dec[pid], pm2dec[pid])
    epmrar = np.where(near1, e1ra[pid], e2ra[pid]); epmdecr = np.where(near1, e1dec[pid], e2dec[pid])
    thr = np.minimum(th1, th2)
    plx = nb["parallax"]; eplx = nb["parallax_error"]
    pmra = nb["pmra"]; pmdec = nb["pmdec"]; epmra = nb["pmra_error"]; epmdec = nb["pmdec_error"]
    G = nb["phot_g_mean_mag"]

    with np.errstate(invalid="ignore", divide="ignore"):
        dpar = np.abs(plxr - plx) / np.hypot(eplxr, eplx)
        dra = pmrar - pmra; dde = pmdecr - pmdec
        dmu = np.hypot(dra, dde)
        sdmu = np.sqrt((epmrar ** 2 + epmra ** 2) * dra ** 2 + (epmdecr ** 2 + epmdec ** 2) * dde ** 2) / np.where(dmu > 0, dmu, 1.0)
        sdmu = np.where(dmu > 0, sdmu, np.sqrt(epmrar ** 2 + epmra ** 2 + epmdecr ** 2 + epmdec ** 2))
        orb = 0.44428 * plxr ** 1.5 * thr ** -0.5

    fin = (np.isfinite(plx) & np.isfinite(pmra) & np.isfinite(pmdec) & np.isfinite(eplx)
           & np.isfinite(epmra) & np.isfinite(epmdec) & ~member & np.isfinite(G) & (G < a.gmax))
    lit = fin & (dpar < 3) & (dmu < 5 * sdmu)
    orbm = fin & (dpar < 3) & (dmu < orb + 2 * sdmu)
    mask = lit | orbm
    n_rows = len(pid); n_cand = int(mask.sum())

    t = pd.DataFrame({
        "pair_id": pid[mask], "near_comp": np.where(near1[mask], 0, 1),
        "third_sid": nsid[mask], "G": G[mask], "plx": plx[mask], "eplx": eplx[mask],
        "pmra": pmra[mask], "pmdec": pmdec[mask], "epmra": epmra[mask], "epmdec": epmdec[mask],
        "ra": nb["ra"][mask], "dec": nb["dec"][mask],
        "th_AC": th1[mask], "th_BC": th2[mask], "th_min": thr[mask],
        "dpar_sig": dpar[mask], "dmu": dmu[mask], "sdmu": sdmu[mask],
        "ratio_orb": dmu[mask] / (orb[mask] + 2 * sdmu[mask]),
        "literal": lit[mask], "orbit_aware": orbm[mask],
    })
    t["sid_A"] = a_sid[t.pair_id.values]; t["sid_B"] = b_sid[t.pair_id.values]
    dmean = 0.5 * (1000.0 / plx1[t.pair_id.values] + 1000.0 / plx2[t.pair_id.values])
    t["d_pc"] = dmean
    t["sep_AU"] = t["th_min"].values * dmean
    t = t.sort_values(["pair_id", "third_sid", "th_min"]).drop_duplicates(["pair_id", "third_sid"]).reset_index(drop=True)

    if len(t):
        dmean = t["d_pc"].values.astype(float)
        M1 = np.array([float(mass_of_MG(float(g) - 5 * np.log10(dd / 10))) for g, dd in zip(G1[t.pair_id.values], dmean)])
        M2 = np.array([float(mass_of_MG(float(g) - 5 * np.log10(dd / 10))) for g, dd in zip(G2[t.pair_id.values], dmean)])
        M3 = np.array([float(mass_of_MG(float(g) - 5 * np.log10(dd / 10))) for g, dd in zip(t.G.values, dmean)])
        t["M_A"] = M1; t["M_B"] = M2; t["M_C"] = M3
        t["v_rel"] = 4.74047e-3 * t["dmu"].values * dmean
        t["v_esc"] = 42.1 * np.sqrt((M1 + M2 + M3) / t["sep_AU"].values)
        t["bound_ratio"] = t["v_rel"].values / t["v_esc"].values
        t["bound"] = t["bound_ratio"] < 1.0
        # ---- Zimmerman framework columns: a0-line g_obs^2 = g_N^2 + a0 g_N (A0_CAN = 9.36e-11) ----
        GSI = 6.67430e-11; MSUN = 1.98892e30; AU = 1.495978707e11; A0_CAN = 9.36e-11
        Mtot = M1 + M2 + M3
        t["M_tot"] = Mtot
        t["v_circ_N"] = 29.7847 * np.sqrt(Mtot / t["sep_AU"].values)
        t["y_fw"] = GSI * (Mtot * MSUN) / ((t["sep_AU"].values * AU) ** 2) / A0_CAN
        with np.errstate(divide="ignore", invalid="ignore"):
            t["boost_fw"] = (1.0 + 1.0 / t["y_fw"].values) ** 0.25
        t["v_circ_fw"] = t["v_circ_N"].values * t["boost_fw"].values
        t["v_esc_fw"] = np.sqrt(2.0) * t["v_circ_fw"]
        t["vtilde_N"] = t["v_rel"].values / t["v_circ_N"].values
        t["vtilde_fw"] = t["v_rel"].values / t["v_circ_fw"].values
        t["bound_fw"] = t["v_rel"].values < t["v_esc_fw"].values
        if not a.skip_tap:
            F = tap_flags(t.third_sid.values)
            F = F.rename(columns={c: c + "_asa" for c in F.columns if c != "source_id"})
            t = t.merge(F, left_on="third_sid", right_on="source_id", how="left").drop(columns=["source_id"])
            rel = (t["in_gaia_source_asa"] == True) & (t["quality_flag_asa"] == 0) & (t["unreliable_astrometry_asa"] == False)  # noqa: E712
            t["reliable"] = rel
        else:
            t["reliable"] = np.nan
    t.to_csv(out / f"{a.tag}_candidates.csv", index=False)
    rb = t[t.get("reliable") == True] if len(t) and "reliable" in t else t.iloc[0:0]
    rb = rb[rb["bound"] == True] if len(rb) else rb
    rb.to_csv(out / f"{a.tag}_reliable_bound.csv", index=False)
    rbfw = t[t.get("reliable") == True] if len(t) and "reliable" in t else t.iloc[0:0]
    if len(rbfw) and "bound_fw" in rbfw:
        rbfw = rbfw[rbfw["bound_fw"] == True]
    rbfw.to_csv(out / f"{a.tag}_reliable_bound_fw.csv", index=False)
    print(f"[{a.tag}] cone rows {n_rows:,d}; cut candidates {n_cand}; unique third stars {t.third_sid.nunique()}; "
          f"reliable {int((t.get('reliable')==True).sum()) if len(t) else 0}; reliable+bound {len(rb)}; reliable+bound_fw {len(rbfw)}")
    if len(rb):
        cols = ["pair_id", "sid_A", "sid_B", "third_sid", "G", "th_min", "sep_AU", "d_pc", "dmu", "v_rel", "v_esc", "bound_ratio", "M_C"]
        print(rb[cols].sort_values("bound_ratio").round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
