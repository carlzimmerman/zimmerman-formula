#!/usr/bin/env python3
"""WBM6, signs of trouble for every star and the cut of part B (rules: FROZEN_CRITERIA.md). No speed of a pair is read here; the one sign that uses
motions is the CHANGE from DR3 to DR4.   python3 -B wbm6_signs.py PAIRS.npz OUT      -> OUT/signs.npz, wbm6_signs.json
Information only; adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import glob, json, os
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_23", "WBJ4_hidden_share_from_motion_changes"))
import wbj4 as C4  # noqa: E402
W = C4.W; NBIN = 10


def field_rate(S, g, ra, dec, seed=1):
    """share of field stars nearby (300 nearest of the same brightness) with RUWE 1.1 to 1.4, among those below 1.4."""
    r = S["ruwe"]; G = S["phot_g_mean_mag"]; ok = np.flatnonzero((r < 1.4) & (G < 17.2)); u = lambda a, d: np.stack([np.cos(np.radians(d)) * np.cos(np.radians(a)), np.cos(np.radians(d)) * np.sin(np.radians(a)), np.sin(np.radians(d))], 1)
    X = np.c_[u(S["ra"][ok], S["dec"][ok]), .05 * G[ok]]; bad = r[ok] > 1.1; d, j = cKDTree(X).query(np.c_[u(ra, dec), .05 * g], k=301, workers=3); return bad[j[:, 1:]].mean(1)


def widths(x, G, side="low"):
    """x in widths above the median of its brightness bin; the width is that of the undisturbed side (16th percentile to median)."""
    ok = np.isfinite(x); e = np.quantile(G[ok], np.linspace(0, 1, NBIN + 1)[1:-1]); b = np.digitize(G, e); u = np.full(len(x), np.nan)
    for i in range(NBIN):
        m = ok & (b == i); q = np.percentile(x[m], [16, 50, 84]); u[m] = (x[m] - q[1]) / (q[1] - q[0] if side == "low" else (q[2] - q[0]) / 2)
    return u


def main(pairs, out):
    Z = np.load(pairs); R, J = {}, {}
    A = fits.getdata(os.path.join(ROOT, "_external_data/dr4zx1_inputs/asx1_t2b_asa.fits")); B = fits.getdata(os.path.join(ROOT, "_external_data/dr4zx1_inputs/asx1_t2b_ss.fits")); lists = []
    for f in sorted(glob.glob(os.path.join(W.EXT["U"], "nss_ids", "*.fits"))):
        d = fits.getdata(f); lists += [np.asarray(d[c], np.int64) for c in d.columns.names if "source_id" in c.lower()] if len(d) else []
    lists = np.unique(np.concatenate(lists))
    for s in "UR":
        c = {k: Z["%s_main|%s" % (s, k)] for k in W.COLS if k != "v_perp_kms"}; S = np.load(os.path.join(W.EXT[s], "stage_A.npz")); sid = S["source_id"]; o = np.argsort(sid); T = {k: S[k] for k in ("ruwe", "phot_g_mean_mag", "ra", "dec", "bp_rp", "ipd_frac_multi_peak", "radial_velocity", "radial_velocity_error", "parallax", "parallax_error")}; n = len(c["d_pc"]); q = {}
        for t in "12":
            i = c["source_id" + t]; k = o[np.searchsorted(sid[o], i)]; assert np.all(sid[k] == i); q[t] = {f: T[f][k].astype(float) for f in T}
            for D, names in ((A, ("astrometric_excess_noise", "ipd_gof_harmonic_amplitude", "scan_direction_strength_k2", "scan_direction_strength_k4")), (B, ("astro_scanangle_sig35", "phot_g_scanangle_sig24"))):
                x = np.asarray(D["source_id"], np.int64); p = np.argsort(x); j = p[np.searchsorted(x[p], i)]; assert np.all(x[j] == i)
                for f in names:
                    q[t][f] = np.asarray(D[f][j], float)
            q[t]["listed"] = np.isin(i, lists).astype(float); q[t]["field"] = field_rate(T, q[t]["phot_g_mean_mag"], q[t]["ra"], q[t]["dec"]); q[t]["MG"] = q[t]["phot_g_mean_mag"] - 5 * np.log10(c["d_pc"] / 10)
        two = lambda f: np.stack([q["1"][f], q["2"][f]], 1); G = two("phot_g_mean_mag"); fl = lambda x: x.T.ravel(); un = lambda x: x.reshape(2, n).T
        col, MG = fl(two("bp_rp")), fl(two("MG")); e = np.arange(-.5, 5.01, .1); cen, med = [], []
        for lo, hi in zip(e[:-1], e[1:]):
            m = (col >= lo) & (col < hi)
            if m.sum() >= 20:
                cen.append((lo + hi) / 2); med.append(np.median(MG[m]))
        off = MG - np.interp(col, cen, med, left=np.nan, right=np.nan); off = un(off); R[s + "_offset"] = off; R[s + "_ms"] = np.abs(off) < 1.5
        R[s + "_u_ruwe"] = un(widths(fl(two("ruwe")), fl(G))); rv = two("radial_velocity_error"); R[s + "_u_rv"] = un(widths(np.log(fl(np.where(rv > 0, rv, np.nan))), fl(G)))
        diff = off[:, 0] - off[:, 1]; R[s + "_u_bright"] = widths(diff, G.max(1), "both"); R[s + "_offdiff"] = diff
        p = C4.pairs(s, {"%s_raw|%s" % (s, k): Z["%s_main|%s" % (s, k)] for k in W.COLS}); x = C4.chi(p["D"], p["C"]); b = C4.bins(p); k = C4.scale(x, b); v = np.full(n, np.nan); v[p["ok"]] = x / k; R[s + "_chi"] = v
        cv = np.full((n, 2, 2), np.nan); cv[p["ok"]] = p["C"] * k[:, None, None]; R[s + "_covchange"] = cv; J[s + " noise factor of the changes (error units)"] = [round(float(np.sqrt(k[b == i][0])), 2) for i in range(5)]
        for f in list(q["1"]):
            R[s + "_" + f] = two(f)
        for w in (1.5, 2., 3.):
            line = {1.5: 2 * 2.0168, 2.: 6.18, 3.: 11.829}[w]; F = dict(ruwe=np.nanmax(R[s + "_u_ruwe"], 1) > w, rv=np.nan_to_num(R[s + "_u_rv"], nan=-9).max(1) > w, bright=np.abs(np.nan_to_num(R[s + "_u_bright"])) > w, change=np.nan_to_num(v) > line, peaks=two("ipd_frac_multi_peak").max(1) > 0, listed=two("listed").max(1) > 0)
            d = np.any(list(F.values()), 0); R["%s_dirty_%g" % (s, w)] = d; J["%s cut at %g" % (s, w)] = dict(pairs=n, clean=int((~d).sum()), dirty=int(d.sum()), **{a: int(z.sum()) for a, z in F.items()})
            if w == 2:
                for a, z in F.items():
                    R["%s_sign_%s" % (s, a)] = z
        R[s + "_dirty_ruwe"] = two("ruwe").max(1) > 1.1; J[s + " RUWE above 1.1 alone"] = int(R[s + "_dirty_ruwe"].sum())
        J[s + " missing"] = dict(rv=float(np.isnan(rv).mean()), colour=float(np.isnan(off).mean()), dr3=float(np.isnan(v).mean()))
    np.savez(os.path.join(out, "signs.npz"), **R); json.dump(J, open(os.path.join(HERE, "wbm6_signs.json"), "w"), indent=1); print(json.dumps(J, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:])
