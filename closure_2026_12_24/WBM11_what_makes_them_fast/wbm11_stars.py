#!/usr/bin/env python3
"""WBM11: Gaia's own columns for both stars of every pair of the six lists, once, into _external_data/wbm11/stars.npz. Nothing is computed from them here.   python3 -B wbm11_stars.py"""
import os, zipfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); EXT = os.path.join(ROOT, "_external_data"); B = os.path.join(ROOT, "real_research/data/widebinaries")
TAB = {"U": os.path.join(B, "dr4_extract"), "R": os.path.join(B, "dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract")}
OLD = np.load(os.path.join(EXT, "wbm_shared/pairs.npz")); NEW = np.load(os.path.join(EXT, "wbm7/pairs7.npz")); LISTS = {"U": ("U", OLD), "cU": ("U", OLD), "R": ("R", OLD), "cR": ("R", OLD), "N": ("R", NEW), "cN": ("R", NEW)}
F = ("ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "bp_rp", "ruwe", "ipd_frac_multi_peak", "radial_velocity", "radial_velocity_error"); out = {}
for t in "UR":
    S = np.load(os.path.join(TAB[t], "stage_A.npz")); sid = S["source_id"]; o = np.argsort(sid); so = sid[o]; K = {}
    for l, (u, Z) in LISTS.items():
        if u == t:
            for n in "12": i = Z["%s_main|source_id%s" % (l, n)]; k = o[np.searchsorted(so, i)]; assert np.all(sid[k] == i); K[l, n] = k
    for f in F:
        a = S[f]
        for (l, n), k in K.items(): out["%s|%s%s" % (l, f, n)] = a[k].astype(np.float64)
        del a
np.savez(os.path.join(EXT, "wbm11/stars.npz"), **out); print({l: len(out[l + "|ra1"]) for l in LISTS})
