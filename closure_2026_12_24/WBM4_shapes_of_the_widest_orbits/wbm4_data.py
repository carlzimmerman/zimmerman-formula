#!/usr/bin/env python3
"""WBM4, the pairs (rules: FROZEN_CRITERIA.md).  Prints counts and medians of errors only, no angle.
  python3 -B wbm4_data.py own     own pairs: properties for the splits, angles with DR3 motions            -> own.npz
  python3 -B wbm4_data.py eb      columns of the DR3 pair catalogue that are needed                         -> eb.npz
  python3 -B wbm4_data.py fresh   fresh pairs                                                               -> fresh.npz
Files go to _external_data/wbm4. Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import csv, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
for p in ("closure_2026_12_23/WBM2_every_repair_at_once",):
    sys.path.insert(0, os.path.join(ROOT, p))
import wbm2_data as D, wbm2 as X  # noqa: E402
W, H, M, K, wbp = X.W, X.H, X.M, 4.74047, X.wbp
OUT = os.path.join(ROOT, "_external_data/wbm4"); SHARED = os.path.join(ROOT, "_external_data/wbm_shared")


def vc(c):
    return np.sqrt(H.G * (c["M1_msun"] + c["M2_msun"]) * H.MSUN / (c["sep_kAU"] * H.KAU)) / 1e3


def ecl_lat(ra, de):
    ra, de, e = np.radians(ra), np.radians(de), np.radians(23.4392911); return np.degrees(np.arcsin(np.sin(de) * np.cos(e) - np.cos(de) * np.sin(e) * np.sin(ra)))


def frame_size(st, d):
    """size of (plain minus vector) difference of the motions, mas/yr"""
    a = D.motion(st, d, True); b = D.motion(st, d, False); return np.hypot(a[0] - b[0], a[1] - b[1])


def dr3_own(s, st):
    """DR3 motions and errors of the same stars where on disk (sources as in WBJ4)."""
    ids = {n: st["source_id" + n] for n in "12"}; want = set(ids["1"].tolist()) | set(ids["2"].tolist()); T = {}
    if s == "U":
        z = np.load(os.path.join(W.W, "dr4_extract_bulk/pma1/pma1_stars.npz")); sid = z["source_id"]; a, d, c3 = z["pm3a"], z["pm3d"], z["cov3"]
        for i in np.flatnonzero(np.isin(sid, np.array(sorted(want), dtype=np.int64))):
            T[int(sid[i])] = (a[i], d[i], c3[0][i], c3[1][i])
    else:
        for r in csv.DictReader(open(os.path.join(W.SH, "ids/cs1_dr3_pm.csv"))):
            if int(r["source_id"]) in want and r["pmra"] not in ("", "nan", "NaN", "null"):
                T[int(r["source_id"])] = tuple(float(r[k]) for k in ("pmra", "pmdec", "pmra_error", "pmdec_error"))
    x = {n: np.array([T.get(int(i), (np.nan,) * 4) for i in ids[n]], float) for n in "12"}; return x


def own():
    Z = np.load(os.path.join(SHARED, "pairs.npz")); o = {}
    for s in ("U", "R", "cU", "cR"):
        c = {k: Z["%s_main|%s" % (s, k)] for k in W.COLS}; st = D.stars(s[-1], c["source_id1"], c["source_id2"], D.FIELDS + ("ruwe", "parallax_error")); d = c["d_pc"]; v = vc(c)
        var = sum(st["pm%s_error%s" % (x, n)] ** 2 for x in ("ra", "dec") for n in "12") / 2; o[s + "|noise"] = K * d / 1000 * np.sqrt(var) / v
        o[s + "|snr"] = np.hypot(st["pmra1"] - st["pmra2"], st["pmdec1"] - st["pmdec2"]) / np.sqrt(var)
        o[s + "|frame"] = K * d / 1000 * frame_size(st, d) / v; o[s + "|dist"] = d; o[s + "|b"] = abs(c["b_gal"]); o[s + "|ecl"] = abs(ecl_lat(st["ra1"], st["dec1"]))
        o[s + "|rv"] = (np.isfinite(st["radial_velocity1"]) | np.isfinite(st["radial_velocity2"])).astype(float); o[s + "|ruwe"] = np.maximum(st["ruwe1"], st["ruwe2"]); o[s + "|bright"] = np.minimum(st["phot_g_mean_mag1"], st["phot_g_mean_mag2"])
        o[s + "|faint"] = np.maximum(st["phot_g_mean_mag1"], st["phot_g_mean_mag2"])
        o[s + "|dplx"] = abs((st["parallax1"] - Z[s + "_main|bias1"]) - (st["parallax2"] - Z[s + "_main|bias2"])) / np.hypot(st["parallax_error1"], st["parallax_error2"])
        for n in "12":
            o[s + "|ra" + n], o[s + "|dec" + n] = st["ra" + n], st["dec" + n]
        a, t, _, _ = D.motion(st, d, False); o[s + "|q_plain"] = 2 * a ** 2 / (a ** 2 + t ** 2) - 1
        if s in "UR":
            x = dr3_own(s, st); ok = np.isfinite(x["1"]).all(1) & np.isfinite(x["2"]).all(1); s3 = dict(st)
            for n in "12":
                s3["pmra" + n], s3["pmdec" + n] = x[n][:, 0], x[n][:, 1]
            for nm, vec in (("q3_plain", False), ("q3", True)):
                a, t, _, _ = D.motion(s3, d, vec); o[s + "|" + nm] = np.where(ok, 2 * a ** 2 / (a ** 2 + t ** 2) - 1, np.nan)
            v3 = sum(x[n][:, j] ** 2 for n in "12" for j in (2, 3)) / 2; o[s + "|snr3"] = np.hypot(x["1"][:, 0] - x["2"][:, 0], x["1"][:, 1] - x["2"][:, 1]) / np.sqrt(v3); o[s + "|noise3"] = K * d / 1000 * np.sqrt(v3) / v
            print(s, "both stars with DR3 motions", int(ok.sum()), "of", len(ok))
        far = c["sep_kAU"] > 4.5 if s in "UR" else c["sep_kAU"] > 0
        print(s, "pairs", len(d), " beyond 4.5 kAU (close: all)", int(far.sum()), " medians there: noise/orbital speed %.3f  frame error/orbital speed %.3f  motion over error %.1f  line-of-sight speed known %.2f" % (np.median(o[s + "|noise"][far]), np.median(o[s + "|frame"][far]), np.median(o[s + "|snr"][far]), o[s + "|rv"][far].mean()))
    np.savez(os.path.join(OUT, "own.npz"), **o)


COLS = ["source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error", "parallax_pmra_corr", "parallax_pmdec_corr", "pmra_pmdec_corr", "phot_g_mean_mag", "ruwe", "ipd_frac_multi_peak", "l", "b"]


def eb():
    from astropy.io import fits
    with fits.open(os.path.join(W.W, "all_columns_catalog.fits.gz"), memmap=False) as h:
        t = h[1].data; o = {k + n: np.array(t[k + n]).astype("i8" if k == "source_id" else "f8") for k in COLS for n in "12"}
        o.update({k: np.array(t[k]).astype("f8") for k in ("pairdistance", "sep_AU", "R_chance_align")}); o["ms"] = np.array([str(x).strip() == "MSMS" for x in t["binary_type"]])
    np.savez(os.path.join(OUT, "eb.npz"), **o); print("pairs", len(o["ms"]), "both on the main sequence", int(o["ms"].sum()))


def eb_pairs(E, m):
    """catalogue columns in the engine's names; motions as vectors (no line-of-sight speed) and plain."""
    g = {k: E[k][m] for k in E}; d = 500 / g["parallax1"] + 500 / g["parallax2"]; nan = np.full(len(d), np.nan); st = dict(g, **{k + n: nan for k in ("radial_velocity", "radial_velocity_error") for n in "12"}); o = {}
    for nm, vec in (("q", True), ("q_plain", False)):
        a, t, mu, th = D.motion(st, d, vec); o[nm] = 2 * a ** 2 / np.maximum(a ** 2 + t ** 2, 1e-30) - 1
    ra = np.radians(g["ra2"] - g["ra1"]); d1, d2 = np.radians(g["dec1"]), np.radians(g["dec2"])
    o.update(sep_kAU=th * 206264.80624709636 / g["parallax1"], d_pc=d, l_gal=g["l1"], b_gal=g["b1"], source_id1=g["source_id1"], source_id2=g["source_id2"], R_chance=g["R_chance_align"],
             pa_deg=np.degrees(np.arctan2(np.sin(ra) * np.cos(d2), np.cos(d1) * np.sin(d2) - np.sin(d1) * np.cos(d2) * np.cos(ra))) % 360)
    for n in "12":
        o["M%s_msun" % n] = wbp.mass_of_MG(g["phot_g_mean_mag" + n] - 5 * np.log10(d / 10))
    return g, o


def fresh():
    from scipy.spatial import cKDTree
    E = dict(np.load(os.path.join(OUT, "eb.npz"))); O = np.load(os.path.join(OUT, "own.npz")); xyz = lambda ra, de: np.stack([np.cos(np.radians(de)) * np.cos(np.radians(ra)), np.cos(np.radians(de)) * np.sin(np.radians(ra)), np.sin(np.radians(de))], 1)
    T = cKDTree(np.concatenate([xyz(O["%s|ra%s" % (s, n)], O["%s|dec%s" % (s, n)]) for s in ("U", "R", "cU", "cR") for n in "12"])); d = 500 / E["parallax1"] + 500 / E["parallax2"]
    m = E["ms"] & (d < 500) & (d > 0) & (E["R_chance_align"] < .01) & (E["sep_AU"] > 300) & (E["sep_AU"] < 30000)
    for n in "12":
        m &= (E["ruwe" + n] < 1.4) & (E["parallax" + n] / E["parallax_error" + n] > 20)
    i = np.flatnonzero(m); own_ = np.zeros(len(i), bool)
    for n in "12":
        own_ |= T.query(xyz(E["ra" + n][i], E["dec" + n][i]))[0] < 2 / 206264.8
    print("candidates", len(i), " with a star of an own pair", int(own_.sum())); i = i[~own_]; g, c = eb_pairs(E, i)
    star = {k + n: g[k + n] for k in ("parallax", "parallax_error", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag") for n in "12"}
    for n in "12":
        star["r_pa" + n], star["r_pd" + n] = g["parallax_pmra_corr" + n], g["parallax_pmdec_corr" + n]
    Mt = c["M1_msun"] + c["M2_msun"]; o = dict(p1=g["parallax1"], p2=g["parallax2"], pm1=np.stack([g["pmra1"], g["pmdec1"]], 1), pm2=np.stack([g["pmra2"], g["pmdec2"]], 1), dist=c["d_pc"], th=c["sep_kAU"] * g["parallax1"], Mt=Mt)
    v = vc(c); var = sum(g["pm%s_error%s" % (x, n)] ** 2 for x in ("ra", "dec") for n in "12") / 2; c["noise"] = K * c["d_pc"] / 1000 * np.sqrt(var) / v; dm = np.hypot(g["pmra1"] - g["pmra2"], g["pmdec1"] - g["pmdec2"]); c["snr"] = dm / np.sqrt(var)
    o["vt"] = K * c["d_pc"] / 1000 * dm / v; L1, L2 = X.nz.chol(star, "1"), X.nz.chol(star, "2"); j = np.arange(len(Mt)); ok = (Mt > .464) & (Mt < 4.31) & (c["sep_kAU"] > .3) & (c["sep_kAU"] < 30) & (abs(c["b_gal"]) > 0); ok &= M.vt_cut_pass(o, star, L1, L2, j, np.random.default_rng(4))
    c["dplx"] = abs(g["parallax1"] - g["parallax2"]) / np.hypot(g["parallax_error1"], g["parallax_error2"]); c["ruwe"] = np.maximum(g["ruwe1"], g["ruwe2"]); c["bright"] = np.minimum(g["phot_g_mean_mag1"], g["phot_g_mean_mag2"])
    Z = {k: v[ok] for k, v in c.items()}; Z.update({"star|" + k: v[ok] for k, v in star.items()}); np.savez(os.path.join(OUT, "fresh.npz"), **Z); s = Z["sep_kAU"]
    print("fresh pairs", len(s), " in WBM2's bins", np.histogram(s, [.3, .6, 1.2, 2, 3, 4.5, 7, 11, 30])[0].tolist(), " median distance %.0f pc, noise over orbital speed beyond 4.5 kAU %.3f" % (np.median(Z["d_pc"]), np.median(Z["noise"][s > 4.5])))


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True); {"own": own, "eb": eb, "fresh": fresh}[sys.argv[1]]()
