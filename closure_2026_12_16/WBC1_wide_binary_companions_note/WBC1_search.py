#!/usr/bin/env python3
"""WBC1: co-moving companion search in the Gaia DR4 all-source neighbourhood cones of our
wide-binary candidates (wide_binaries_dr4.csv / candidates_dr4.csv).

Reads (repo-relative):
  real_research/data/widebinaries/dr4_extract_bulk/dp3_q1_bulk_early/q1_dr4_all_neighbours.fits
  dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/{stage_A_nss0.npz,candidates_dr4.csv,
                                                          wide_binaries_dr4.csv}
Writes (this directory unless --out):
  WBC1_flagged28.csv   one row per (pair, third-star) candidate in the cones that passes the
                       literal (5 sigma_dmu) or the orbit-aware (orb + 2 sigma_dmu) criterion
                       with G<20, plus reliability, physical bound and final-catalogue flags.
  WBC1_seven_systems.csv the seven reliable, bound candidates (A, B, C tables and derived numbers).
Flags pairs whose third star is a previously uncatalogued companion (BD+17 3346 C).
Provenance: the cones are the release-day Q1 cones built by the DR4 pipeline; the two cut-13
criteria are those of prep_2026/gaia_dr4_prep/catalog_builder_dr4/cut13.py.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

HERE = Path(__file__).resolve().parent
REPO = (HERE.parents[1] if (HERE.parents[1] / "dr4_push_2026_11_05").exists()
        else HERE.parents[2] if (HERE.parents[2] / "dr4_push_2026_11_05").exists() else Path.cwd())
if __import__("os").environ.get("WBC1_REPO"):
    REPO = Path(__import__("os").environ["WBC1_REPO"])
REL = REPO / "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02"
CONES = REPO / "real_research/data/widebinaries/dr4_extract_bulk/dp3_q1_bulk_early/q1_dr4_all_neighbours.fits"
sys.path.insert(0, str(REPO / "prep_2026/gaia_dr4_prep"))
from wide_binary_pipeline import mass_of_MG  # noqa: E402


def angsep(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    h = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(h, 0, 1)))) * 3600


def pa(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    y = np.sin(r2 - r1) * np.cos(d2)
    x = np.cos(d1) * np.sin(d2) - np.sin(d1) * np.cos(d2) * np.cos(r2 - r1)
    return np.degrees(np.arctan2(y, x)) % 360


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(HERE))
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    z = np.load(REL / "stage_A_nss0.npz")
    sid = z["source_id"]
    order = np.argsort(sid)
    sid_s = sid[order]

    def row_of(s):
        s = np.array([int(x) for x in s], dtype=np.int64)
        idx = np.searchsorted(sid_s, s)
        assert np.all(sid_s[idx] == s), "source id not in stage_A"
        return order[idx]

    cand = pd.read_csv(REL / "candidates_dr4.csv")
    final = pd.read_csv(REL / "wide_binaries_dr4.csv")
    kf = set(zip(final.source_id1.astype(str), final.source_id2.astype(str)))
    a_sid = cand.source_id1.values.astype(np.int64)
    b_sid = cand.source_id2.values.astype(np.int64)
    ia, ib = row_of(a_sid), row_of(b_sid)

    with fits.open(CONES, memmap=True) as h:
        d = h[1].data
        nb = {k: (np.asarray(d[k], dtype=np.float64) if d[k].dtype.kind == "f" else np.asarray(d[k]))
              for k in ["pair_id", "comp", "source_id", "ra", "dec", "parallax", "parallax_error",
                        "pmra", "pmdec", "pmra_error", "pmdec_error", "phot_g_mean_mag"]}
    pid = nb["pair_id"].astype(int)
    nbsid = nb["source_id"].astype(np.int64)
    is_member = (nbsid == a_sid[pid]) | (nbsid == b_sid[pid])

    ra1, dec1 = z["ra"][ia][pid], z["dec"][ia][pid]
    ra2, dec2 = z["ra"][ib][pid], z["dec"][ib][pid]
    plx1 = z["parallax"][ia][pid].astype(float); eplx1 = z["parallax_error"][ia][pid].astype(float)
    plx2 = z["parallax"][ib][pid].astype(float); eplx2 = z["parallax_error"][ib][pid].astype(float)
    pm1ra = z["pmra"][ia][pid].astype(float); pm1dec = z["pmdec"][ia][pid].astype(float)
    pm2ra = z["pmra"][ib][pid].astype(float); pm2dec = z["pmdec"][ib][pid].astype(float)
    e1ra = z["pmra_error"][ia][pid].astype(float); e1dec = z["pmdec_error"][ia][pid].astype(float)
    e2ra = z["pmra_error"][ib][pid].astype(float); e2dec = z["pmdec_error"][ib][pid].astype(float)

    th1 = angsep(ra1, dec1, nb["ra"], nb["dec"])
    th2 = angsep(ra2, dec2, nb["ra"], nb["dec"])
    near1 = th1 <= th2
    plxr = np.where(near1, plx1, plx2); eplxr = np.where(near1, eplx1, eplx2)
    pmrar = np.where(near1, pm1ra, pm2ra); pmdecr = np.where(near1, pm1dec, pm2dec)
    epmrar = np.where(near1, e1ra, e2ra); epmdecr = np.where(near1, e1dec, e2dec)
    thr = np.minimum(th1, th2)
    plx = nb["parallax"]; eplx = nb["parallax_error"]
    pmra = nb["pmra"]; pmdec = nb["pmdec"]; epmra = nb["pmra_error"]; epmdec = nb["pmdec_error"]
    G = nb["phot_g_mean_mag"]

    with np.errstate(invalid="ignore", divide="ignore"):
        dpar = np.abs(plxr - plx) / np.hypot(eplxr, eplx)
        dra = pmrar - pmra; dde = pmdecr - pmdec
        dmu = np.hypot(dra, dde)
        sdmu = np.sqrt((epmrar ** 2 + epmra ** 2) * dra ** 2 + (epmdecr ** 2 + epmdec ** 2) * dde ** 2) / dmu
        sdmu = np.where(dmu > 0, sdmu, np.sqrt(epmrar ** 2 + epmra ** 2 + epmdecr ** 2 + epmdec ** 2))
        orb = 0.44428 * np.where(near1, plx1, plx2) ** 1.5 * thr ** -0.5

    fin = (np.isfinite(plx) & np.isfinite(pmra) & np.isfinite(pmdec) & np.isfinite(eplx)
           & np.isfinite(epmra) & np.isfinite(epmdec) & ~is_member)
    kin_lit = fin & (dpar < 3) & (dmu < 5 * sdmu)
    kin_orb = fin & (dpar < 3) & (dmu < orb + 2 * sdmu)

    def table(mask, tag):
        t = pd.DataFrame({
            "pair_id": pid[mask], "near_comp": np.where(near1[mask], 0, 1),
            "source_id": nbsid[mask], "G": G[mask], "plx": plx[mask], "eplx": eplx[mask],
            "pmra": pmra[mask], "pmdec": pmdec[mask], "epmra": epmra[mask], "epmdec": epmdec[mask],
            "ra": nb["ra"][mask], "dec": nb["dec"][mask], "th1": th1[mask], "th2": th2[mask],
            "th_min": thr[mask], "dpar_sig": dpar[mask], "dmu": dmu[mask], "sdmu": sdmu[mask],
            "orb": orb[mask], "ratio_orb": dmu[mask] / (orb[mask] + 2 * sdmu[mask]),
        })
        t["d_pc"] = 1000 / np.where(near1[mask], plx1[mask], plx2[mask])
        t["sep_AU"] = t["th_min"] * t["d_pc"]
        t["primary_sid"] = a_sid[pid[mask]]; t["secondary_sid"] = b_sid[pid[mask]]
        return t.sort_values(["pair_id", "source_id", "th_min"]).drop_duplicates(["pair_id", "source_id"])

    lit = table(kin_lit & (G < 20), "literal")
    orb_ = table(kin_orb & (G < 20), "orbit")

    # G<20 flagged pair sets (literal / orbit-aware) as in cut13
    L = lit[(lit.dpar_sig < 3) & (lit.dmu < 5 * lit.sdmu)]
    O = orb_.copy()
    lp, op = set(L.pair_id.tolist()), set(O.pair_id.tolist())
    cands = pd.concat([L[L.pair_id.isin(lp)], O[O.pair_id.isin(op)]]).drop_duplicates(["pair_id", "source_id"]).reset_index(drop=True)

    rows = []
    for j in range(len(cands)):
        col = {k: cands[k].values[j] for k in cands.columns}
        p_id = int(col["pair_id"]); pr = int(col["primary_sid"]); se = int(col["secondary_sid"]); th = int(col["source_id"])
        i = row_of([pr, se]); ipr, ise = i[0], i[1]
        dmean = 0.5 * (1000 / float(z["parallax"][ipr]) + 1000 / float(z["parallax"][ise]))
        M1 = float(mass_of_MG(float(z["phot_g_mean_mag"][ipr]) - 5 * np.log10(dmean / 10)))
        M2 = float(mass_of_MG(float(z["phot_g_mean_mag"][ise]) - 5 * np.log10(dmean / 10)))
        M3 = float(mass_of_MG(col["G"] - 5 * np.log10(dmean / 10)))
        cref = float(z["parallax"][ipr]) if col["near_comp"] == 0 else float(z["parallax"][ise])
        dref = 1000 / cref
        vrel = 4.74047e-3 * col["dmu"] * dref
        vesc = 42.1 * np.sqrt((M1 + M2 + M3) / col["sep_AU"])
        r1 = cand.iloc[p_id]
        rows.append(dict(pair_id=p_id, sid_A=pr, sid_B=se, sid_C=th,
                         G_A=float(z["phot_g_mean_mag"][ipr]), G_B=float(z["phot_g_mean_mag"][ise]), G_C=col["G"],
                         plx_A=float(z["parallax"][ipr]), plx_B=float(z["parallax"][ise]), plx_C=col["plx"],
                         th_AC=col["th1"], th_BC=col["th2"], sep_AU=col["sep_AU"], d_pc=dmean,
                         dmu=col["dmu"], sdmu=col["sdmu"], dpar_sig=col["dpar_sig"], ratio_orb=col["ratio_orb"],
                         v_rel=vrel, v_esc=vesc, bound_ratio=vrel / vesc if vesc > 0 else np.nan,
                         M_A=M1, M_B=M2, M_C=M3,
                         in_literal=p_id in lp, in_orbit=p_id in op,
                         in_final_dr4=(str(r1.source_id1), str(r1.source_id2)) in kf))
    out28 = pd.DataFrame(rows)

    # reliability from the DR4 all_source_astrometry flag file if present (written by the WBC1 run);
    # otherwise derive from stage_A where possible
    flagf = HERE / "third_asa_flags.csv"
    if flagf.exists():
        fl = pd.read_csv(flagf)
        ok = set(int(x) for x in fl.loc[(fl.unreliable_astrometry == False) & (fl.in_gaia_source == True) & (fl.quality_flag == 0), "source_id"])
        out28["reliable"] = out28.sid_C.isin(ok)
    else:
        out28["reliable"] = np.nan
    out28["bound"] = out28.bound_ratio < 1.0
    out28.to_csv(out / "WBC1_flagged28.csv", index=False)

    seven = out28[out28.reliable & out28.bound].copy()
    det = []
    for j in range(len(seven)):
        r = seven.iloc[j]
        i = row_of([int(r.sid_A), int(r.sid_B)]); ipr, ise = i[0], i[1]
        RA_A, Dec_A = float(z["ra"][ipr]), float(z["dec"][ipr])
        RA_B, Dec_B = float(z["ra"][ise]), float(z["dec"][ise])
        RA_C, Dec_C = float(orb_.loc[(orb_.pair_id == r.pair_id) & (orb_.source_id == r.sid_C), "ra"].iloc[0]), \
                      float(orb_.loc[(orb_.pair_id == r.pair_id) & (orb_.source_id == r.sid_C), "dec"].iloc[0])
        sAC = angsep(RA_A, Dec_A, RA_C, Dec_C); sAB = angsep(RA_A, Dec_A, RA_B, Dec_B); sBC = angsep(RA_B, Dec_B, RA_C, Dec_C)
        det.append(dict(
            pair_id=int(r.pair_id), sid_A=int(r.sid_A), sid_B=int(r.sid_B), sid_C=int(r.sid_C),
            RA_A=RA_A, Dec_A=Dec_A, RA_B=RA_B, Dec_B=Dec_B, RA_C=RA_C, Dec_C=Dec_C,
            G_A=r.G_A, G_B=r.G_B, G_C=r.G_C,
            plx_A=r.plx_A, plx_B=r.plx_B, plx_C=r.plx_C,
            d_pc=r.d_pc, d_C_pc=1000.0 / r.plx_C,
            sep_AB=sAB, PA_AB=pa(RA_A, Dec_A, RA_B, Dec_B),
            sep_AC=sAC, PA_AC=pa(RA_A, Dec_A, RA_C, Dec_C),
            sep_BC=sBC, PA_BC=pa(RA_B, Dec_B, RA_C, Dec_C),
            sep_AB_AU=sAB * 1000 / r.plx_A, sep_AC_AU=sAC * 1000 / r.plx_A, sep_BC_AU=sBC * 1000 / r.plx_B,
            dmu_AC=r.dmu, dpar_sig=r.dpar_sig, vrel_AC=r.v_rel, vesc_AC=r.v_esc, bound_ratio_AC=r.bound_ratio,
            dmu_AB=float(np.hypot(float(z["pmra"][ipr]) - float(z["pmra"][ise]), float(z["pmdec"][ipr]) - float(z["pmdec"][ise]))),
            vrel_AB=4.74047e-3 * float(np.hypot(float(z["pmra"][ipr]) - float(z["pmra"][ise]), float(z["pmdec"][ipr]) - float(z["pmdec"][ise]))) * r.d_pc,
            vesc_AB=42.1 * np.sqrt((r.M_A + r.M_B + r.M_C) / (sAB * 1000 / r.plx_A)),
            M_A=r.M_A, M_B=r.M_B, M_C=r.M_C, in_final_dr4=bool(r.in_final_dr4),
            ruwe_A=float(z["ruwe"][ipr]), ruwe_B=float(z["ruwe"][ise]),
            rv_A=float(z["radial_velocity"][ipr]), rv_B=float(z["radial_velocity"][ise]),
        ))
    T = pd.DataFrame(det)
    status = {1890: "Tian+2020 & SUPERWIDE (all 3 pairs)", 4121: "WDS 04236-0534", 5208: "WDS 11372+2107; SUPERWIDE",
              5421: "WDS 20253+0453", 5762: "A-B only: El-Badry & Rix 2018 MSMS, Tian+2020; C uncatalogued",
              6157: "WDS 04519-3414; SUPERWIDE; Moschella+2022", 7515: "WDS 14462-3058; HD 129927/HD 129927B"}
    T["catalogue_status"] = [status.get(int(x), "") for x in T.pair_id]
    T.to_csv(out / "WBC1_seven_systems.csv", index=False)
    print(f"cones: {len(np.unique(pid))} pairs, {len(pid)} neighbour rows")
    print(f"G<20 flagged pairs: literal {len(lp)}, orbit-aware {len(op)}, union {len(lp | op)}, rows {len(out28)}")
    print(f"reliable+bound rows: {len(seven)} ({seven.pair_id.nunique()} pairs); in final DR4: {int(seven.in_final_dr4.sum())}")
    print(seven[["pair_id", "sid_C", "G_C", "sep_AU", "v_rel", "v_esc", "bound_ratio", "in_final_dr4"]].round(3).to_string(index=False))
    print("wrote", out / "WBC1_flagged28.csv", "and", out / "WBC1_seven_systems.csv")


if __name__ == "__main__":
    main()
