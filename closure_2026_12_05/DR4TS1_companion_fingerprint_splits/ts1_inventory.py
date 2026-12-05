#!/usr/bin/env python3
"""DR4TS1 inventory (velocity-free).  Reads only non-velocity columns: separations, distances, latitudes, photometry, colours,
flags and table memberships.  No proper motion, v_perp, vtilde or r_b is read or formed here.
  caffeinate -i nice -n 17 python3 -I -B ts1_inventory.py
POST HOC lane, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import csv, glob, json, os, socket
import numpy as np


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (DR4TS1)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
W = os.path.join(ROOT, "real_research/data/widebinaries")
EXT_U = os.path.join(W, "dr4_extract")
EXT_V = os.path.join(W, "dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract")
CAT_U = os.path.join(W, "dr4_extract_bulk/sx1/sx1_sample_U.csv")
CAT_V = os.path.join(ROOT, "_external_data/dr4pz1_inputs/asx1_sample_V_copy.csv")
PMA1 = os.path.join(W, "dr4_extract_bulk/pma1/pma1_stars.npz")
VIM3 = os.path.join(W, "dr3_extract/dr4_ready_1/q2_nss_vim_fl.fits")
KEEP = ("sep_kAU", "d_pc", "b_gal", "source_id1", "source_id2", "ruwe_max")   # velocity-free columns only
lines = []


def P(s=""):
    print(s, flush=True); lines.append(s)


def load_cat(path):
    with open(path) as f:
        rd = csv.DictReader(f)
        cols = {k: [] for k in KEEP}
        for r in rd:
            for k in KEEP:
                cols[k].append(r[k])
    out = {k: np.array([float(x) for x in cols[k]]) for k in ("sep_kAU", "d_pc", "b_gal", "ruwe_max")}
    out["sid1"] = np.array([int(x) for x in cols["source_id1"]]); out["sid2"] = np.array([int(x) for x in cols["source_id2"]])
    return out


def star_cols(ext, sids, fields):
    S = np.load(os.path.join(ext, "stage_A.npz"))
    sid = S["source_id"]; o = np.argsort(sid)
    out = {}
    for t, x in sids.items():
        k = o[np.searchsorted(sid[o], x)]
        assert np.all(sid[k] == x)
        for f in fields:
            out[f + t] = np.asarray(S[f][k], float)
    av = np.load(os.path.join(ext, "AV_sfd98.npz"))["av"]
    for t, x in sids.items():
        k = o[np.searchsorted(sid[o], x)]
        out["av" + t] = np.asarray(av[k], float)
    return out


def nss_union(ext):
    from astropy.io import fits
    ids, per = [], {}
    for f in sorted(glob.glob(os.path.join(ext, "nss_ids", "*_ids.fits"))):
        d = fits.open(f)[1].data
        x = [np.asarray(d["source_id"], np.int64)]
        if "source_id_secondary" in d.columns.names:
            x.append(np.asarray(d["source_id_secondary"], np.int64))
        x = np.unique(np.concatenate(x))
        per[os.path.basename(f).replace("_ids.fits", "")] = x
        ids.append(x)
    return np.unique(np.concatenate(ids)) if ids else np.zeros(0, np.int64), per


def ridge_offsets(MG, col):
    """median M_G in bp_rp bins of 0.1 mag (-0.5 to 5.0), bins with >= 20 stars, linear interpolation between bin centres."""
    ok = np.isfinite(MG) & np.isfinite(col)
    e = np.arange(-0.5, 5.0001, 0.1)
    cen, med = [], []
    for lo, hi in zip(e[:-1], e[1:]):
        m = ok & (col >= lo) & (col < hi)
        if m.sum() >= 20:
            cen.append(0.5 * (lo + hi)); med.append(np.median(MG[m]))
    cen, med = np.array(cen), np.array(med)
    inside = ok & (col >= cen[0]) & (col <= cen[-1])
    r = np.full(len(MG), np.nan)
    r[inside] = MG[inside] - np.interp(col[inside], cen, med)
    return r, (float(cen[0]), float(cen[-1]))


def main():
    P("DR4TS1 inventory: velocity-free counts (no proper motion, v_perp, vtilde or r_b read or formed).")
    P("POST HOC lane, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings.")
    res = {}
    for tag, cat, ext in (("U", CAT_U, EXT_U), ("V", CAT_V, EXT_V)):
        c = load_cat(cat)
        n = len(c["sep_kAU"])
        s = c["sep_kAU"]
        win = (s >= 0.3) & (s < 30.0)
        close, wide, far5 = (s >= 0.3) & (s < 2.0), (s >= 2.0) & (s < 30.0), (s >= 5.0) & (s < 30.0)
        st = star_cols(ext, {"1": c["sid1"], "2": c["sid2"]}, ("phot_g_mean_mag", "bp_rp", "ipd_frac_multi_peak", "b"))
        r = dict(n=n, n_0p3_30=int(win.sum()), n_close=int(close.sum()), n_wide=int(wide.sum()), n_5_30=int(far5.sum()))
        # T1 ridge (catalogue distance; the lane's statistic uses the builder's distance, equal to it at S0)
        MG1 = st["phot_g_mean_mag1"] - 5 * np.log10(c["d_pc"] / 10); MG2 = st["phot_g_mean_mag2"] - 5 * np.log10(c["d_pc"] / 10)
        allMG = np.concatenate([MG1[win], MG2[win]]); allc = np.concatenate([st["bp_rp1"][win], st["bp_rp2"][win]])
        rr, rng_c = ridge_offsets(allMG, allc)
        d1, d2 = rr[:win.sum()], rr[win.sum():]
        above = (d1 <= -0.35) | (d2 <= -0.35)
        onr = (np.abs(d1) <= 0.20) & (np.abs(d2) <= 0.20)
        elig = np.isfinite(d1) & np.isfinite(d2)
        r["T1"] = dict(colour_range=rng_c, eligible=int(elig.sum()), above=int((above & elig).sum()), on_ridge=int((onr & elig).sum()),
                       close_above=int((above & elig & close[win]).sum()), close_on=int((onr & elig & close[win]).sum()),
                       wide_above=int((above & elig & wide[win]).sum()), wide_on=int((onr & elig & wide[win]).sum()),
                       ridge_rms_robust=float(1.4826 * np.nanmedian(np.abs(rr))))
        # T7 twins
        dc = np.abs(st["bp_rp1"] - st["bp_rp2"]); dg = np.abs(st["phot_g_mean_mag1"] - st["phot_g_mean_mag2"])
        ct = win & np.isfinite(dc) & (dc <= 0.05)
        r["T7"] = dict(colour_twins=int(ct.sum()), mag_twins_dG_lt_0p10=int((ct & (dg < 0.10)).sum()),
                       lifted_dG_ge_0p25=int((ct & (dg >= 0.25)).sum()),
                       wide_mag_twins=int((ct & (dg < 0.10) & wide).sum()), wide_lifted=int((ct & (dg >= 0.25) & wide).sum()),
                       close_mag_twins=int((ct & (dg < 0.10) & close).sum()), close_lifted=int((ct & (dg >= 0.25) & close).sum()))
        # T8 latitude and extinction
        ab = np.abs(c["b_gal"])
        AG = 0.83 * 0.5 * (np.nan_to_num(st["av1"]) + np.nan_to_num(st["av2"])) * (1 - np.exp(-c["d_pc"] * np.abs(np.sin(np.radians(c["b_gal"]))) / 125.0))
        r["T8"] = dict(low_lat_lt20=int((win & (ab < 20)).sum()), high_lat_ge40=int((win & (ab >= 40)).sum()),
                       wide_low=int((wide & (ab < 20)).sum()), wide_high=int((wide & (ab >= 40)).sum()),
                       AG_median_low=float(np.median(AG[win & (ab < 20)])), AG_median_high=float(np.median(AG[win & (ab >= 40)])),
                       AG_quantiles_win=[float(x) for x in np.quantile(AG[win], [0.1, 0.5, 0.9])])
        # T2 multiplicity entries on disk
        ipd = (st["ipd_frac_multi_peak1"] >= 1) | (st["ipd_frac_multi_peak2"] >= 1)
        r["T2"] = dict(ipd_ge1=int((win & ipd).sum()))
        if tag == "U":
            uni, per = nss_union(EXT_U)
            in1, in2 = np.isin(c["sid1"], uni), np.isin(c["sid2"], uni)
            r["T2"]["nss_ids_any"] = int((win & (in1 | in2)).sum())
            r["T2"]["per_table_pairs"] = {k: int((win & (np.isin(c["sid1"], v) | np.isin(c["sid2"], v))).sum()) for k, v in per.items()}
            z = np.load(PMA1)
            ps = z["source_id"]; o = np.argsort(ps)
            def look(x, key):
                k = o[np.clip(np.searchsorted(ps[o], x), 0, len(ps) - 1)]
                hit = ps[k] == x
                return np.where(hit, np.asarray(z[key][k], float), np.nan), hit
            n31, h1 = look(c["sid1"], "nss3"); n32, h2 = look(c["sid2"], "nss3")
            S1, _ = look(c["sid1"], "S"); S2, _ = look(c["sid2"], "S")
            dr3n = (np.nan_to_num(n31) > 0) | (np.nan_to_num(n32) > 0)
            union = in1 | in2 | dr3n | ipd
            r["T2"].update(dr3_non_single_star=int((win & dr3n).sum()), union=int((win & union).sum()),
                           union_close=int((union & close).sum()), union_5_30=int((union & far5).sum()),
                           clean_close=int((~union & close).sum()), clean_5_30=int((~union & far5).sum()))
            both = h1 & h2
            Smax = np.fmax(S1, S2)
            r["T5"] = dict(pairs_with_S_both=int((win & both).sum()), Smax_gt3=int((win & both & (Smax > 3)).sum()),
                           Smax_gt3_close=int((close & both & (Smax > 3)).sum()), Smax_gt3_wide=int((wide & both & (Smax > 3)).sum()))
            from astropy.io import fits
            v4 = fits.open(os.path.join(EXT_U, "nss_ids", "nss_vim_fl_ids.fits"))[1].data
            v3 = fits.open(VIM3)[1].data
            vim = np.concatenate([np.asarray(v4["source_id"], np.int64), np.asarray(v3["source_id"], np.int64)])
            r["T6"] = dict(dr4_vim_rows=int(len(v4)), dr3_vim_rows_on_disk=int(len(v3)),
                           pairs_hit=int((win & (np.isin(c["sid1"], vim) | np.isin(c["sid2"], vim))).sum()))
        res[tag] = r
        P(f"\n[{tag}] {json.dumps(r, indent=1)}")
    json.dump(res, open(os.path.join(HERE, "ts1_inventory.json"), "w"), indent=1)
    open(os.path.join(HERE, "ts1_inventory.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
