#!/usr/bin/env python3
"""DR4RW1 inventory (before the criteria): columns and counts only; nothing is fitted.

Information only; the registered Gaia DR4 wide-binary label stays UNDECIDED on both footings; kappa = 1/2 and 5.41 FITTED;
adopts nothing.
  python3 -I -B rw1_inventory.py   (needs work/nbr.npz and work/samples.npz)
"""
import sys
sys.dont_write_bytecode = True
import json, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rw1_io as IO  # noqa: E402

GB = [0, 10, 13, 16, 17, 18, 19, 20, 21, 25]


def chance_mask(Z):
    """chance-alignment definition (also frozen in the criteria): exactly one extract neighbour within 30 arcsec, parallaxes
    differ by > 5 combined sigma AND the inverse parallaxes differ by > 25 % of the evaluated star's."""
    p, e, pn, en = Z["parallax"], Z["parallax_error"], Z["nbr_plx"].astype(float), Z["nbr_plxe"].astype(float)
    with np.errstate(invalid="ignore", divide="ignore"):
        inc = (np.abs(p - pn) > 5 * np.hypot(e, en)) & (np.abs(1 / p - 1 / pn) > 0.25 / p)
    return np.isfinite(Z["d1"]) & ~np.isfinite(Z["d2"]) & inc


def base_mask(Z):
    """star-level registered cuts that do not involve RUWE or ipd: |b| > 15, G < 17, parallax S/N >= 40, d < 500 pc."""
    return (Z["absb"] > 15) & (Z["phot_g_mean_mag"] < 17) & (Z["parallax"] / Z["parallax_error"] >= 40) & (Z["parallax"] > 2.0)


def main():
    out = {"hdr": IO.HDR}
    from astropy.io import fits
    with fits.open(os.path.join(IO.EXT_MAIN, "chunk_00.fits"), memmap=True) as h:
        out["chunk_columns"] = [c.name for c in h[1].columns]
    chunks = {}
    for k in range(12):
        with fits.open(os.path.join(IO.EXT_MAIN, f"chunk_{k:02d}.fits"), memmap=True) as h:
            chunks[k] = int(h[1].header["NAXIS2"])
    out["main_chunk_rows"] = chunks; out["main_chunk_rows_total"] = int(sum(chunks.values()))
    zA = np.load(os.path.join(IO.EXT_SHELL, "stage_A.npz"))
    out["shell_stage_A_columns"] = list(zA.files)
    S = IO.load_stars(("parallax", "phot_g_mean_mag", "bp_rp", "ruwe", "ipd_frac_multi_peak", "parallax_error"))
    r, g, br, ipd = S["ruwe"], S["phot_g_mean_mag"], S["bp_rp"], S["ipd_frac_multi_peak"]
    m = np.isnan(r)
    out["shell_rows"] = int(len(r)); out["main_rows_plx_gt_3p5"] = int((S["parallax"] > 3.5).sum())
    out["missing_ruwe"] = {"shell": int(m.sum()), "shell_rate": float(m.mean()),
                           "main": int(m[S["parallax"] > 3.5].sum()), "main_rate": float(m[S["parallax"] > 3.5].mean())}
    rows = []
    for lo, hi in zip(GB[:-1], GB[1:]):
        s = (g >= lo) & (g < hi)
        rows.append(dict(G=[lo, hi], n=int(s.sum()), missing_rate=float(m[s].mean()),
                         bp_rp_nan_if_missing=float(np.isnan(br[s & m]).mean()) if (s & m).any() else None,
                         bp_rp_nan_if_present=float(np.isnan(br[s & ~m]).mean()),
                         plxerr_ratio_missing_over_present=float(np.median(S["parallax_error"][s & m]) / np.median(S["parallax_error"][s & ~m]))
                         if (s & m).any() else None))
    out["missing_by_G"] = rows
    out["ipd_gt0_share"] = {"missing_ruwe": float((ipd[m] > 0).mean()), "ruwe_present": float((ipd[~m] > 0).mean())}
    del S, r, g, br, ipd, m
    Z = dict(np.load(os.path.join(IO.WORK, "samples.npz")))
    ev = Z["ruwe"]
    mm = np.isnan(ev)
    d1 = Z["d1"]
    nb = []
    for lo, hi in ((0, 2), (2, 4), (4, 10), (10, 30), (30, np.inf)):
        s = (d1 >= lo) & (d1 < hi) if np.isfinite(hi) else ~np.isfinite(d1)
        nb.append(dict(nearest_arcsec=[lo, None if not np.isfinite(hi) else hi], n=int(s.sum()), missing_rate=float(mm[s].mean())))
    out["evaluable"] = int(len(ev)); out["missing_by_nearest_neighbour_evaluable"] = nb
    bm = base_mask(Z)
    out["base_cuts_evaluable"] = int(bm.sum())
    iso = bm & ~np.isfinite(d1) & ~Z["in_candD"] & ~Z["in_UV"]
    out["field_isolated"] = {"all": int(iso.sum()), "fit": int((iso & (Z["half"] == 0)).sum()), "val": int((iso & (Z["half"] == 1)).sum())}
    ch = bm & chance_mask(Z) & ~Z["in_candD"] & ~Z["in_UV"]
    TH = [0.0, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0, 10.0, 20.0, 30.0]
    out["chance_pairs_by_theta"] = [dict(theta=[a, b], fit=int((ch & (d1 >= a) & (d1 < b) & (Z["half"] == 0)).sum()),
                                         val=int((ch & (d1 >= a) & (d1 < b) & (Z["half"] == 1)).sum())) for a, b in zip(TH[:-1], TH[1:])]
    phys = bm & np.isfinite(d1) & ~np.isfinite(Z["d2"]) & ~chance_mask(Z)
    out["one_neighbour_not_chance_by_theta"] = [int((phys & (d1 >= a) & (d1 < b)).sum()) for a, b in zip(TH[:-1], TH[1:])]
    for t in ("U", "V"):
        s = Z[f"{t}_s"]; ph = Z[f"{t}_ph"]
        out[t] = dict(n=int(len(s)), close=int(((s >= 0.3) & (s < 2)).sum()), wide=int(((s >= 2) & (s < 30)).sum()),
                      close_val=int(((s >= 0.3) & (s < 2) & (ph == 1)).sum()), wide_val=int(((s >= 2) & (s < 30) & (ph == 1)).sum()),
                      registered=int(Z[f"{t}_reg"].sum()), theta_min=float(Z[f"{t}_th"].min()))
    out["candidate_flow"] = dict(zip([str(x) for x in Z["flow_names"]], [int(x) for x in Z["flow_counts"]]))
    rw = Z["row_of_star"]
    c1, c2 = rw[Z["C_k1"]], rw[Z["C_k2"]]
    assert (c1 >= 0).all() and (c2 >= 0).all()
    miss_pair = np.isnan(Z["ruwe"][c1]) | np.isnan(Z["ruwe"][c2])
    s = Z["C_s"]; d = Z["C_d"]
    out["candidates"] = dict(n=int(len(s)), d_lt_250=int((d < 250).sum()), d_250_500=int((d >= 250).sum()),
                             pairs_with_a_missing_ruwe=int(miss_pair.sum()), val=int((Z["C_ph"] == 1).sum()))
    # NSS lists
    N = IO.nss_ids()
    out["nss_rows"] = {k: int(len(v)) for k, v in N.items()}
    sidv = Z["sid"]
    uv_sid = np.unique(np.concatenate([sidv[rw[Z["U_k1"]]], sidv[rw[Z["U_k2"]]], sidv[rw[Z["V_k1"]]], sidv[rw[Z["V_k2"]]]]))
    cand_sid = np.unique(np.concatenate([sidv[c1], sidv[c2]]))
    allN = np.unique(np.concatenate(list(N.values())))
    astro = np.unique(np.concatenate([N[k] for k in IO.ASTRO_TABLES if k in N]))
    out["nss_union"] = dict(any=int(len(allN)), astrometric=int(len(astro)), any_in_UV=int(np.isin(allN, uv_sid).sum()),
                            any_in_candidates=int(np.isin(allN, cand_sid).sum()), UV_component_ids=int(len(uv_sid)),
                            candidate_component_ids=int(len(cand_sid)), fetch_report_n_ids=45944)
    # where do the listed ids sit? (the queried id list itself is not on disk; its coverage is inferred from this)
    cs = np.concatenate([sidv[c1], sidv[c2]]); cdist = np.concatenate([d, d])
    out["nss_any_listed_share_of_candidate_components_by_d"] = [
        dict(d=[a_, b_], n=int(((cdist >= a_) & (cdist < b_)).sum()),
             listed=float(np.isin(cs[(cdist >= a_) & (cdist < b_)], allN).mean())) for a_, b_ in ((0, 150), (150, 250), (250, 350), (350, 500))]
    print(json.dumps(out, indent=1))
    json.dump(out, open(os.path.join(IO.HERE, "rw1_inventory.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
