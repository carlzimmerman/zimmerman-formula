#!/usr/bin/env python3
"""Do the real 7,416 pairs all pass the cut, as they must? python3 -B wcn1_real.py"""
import sys; sys.dont_write_bytecode = True
import os
import numpy as np
import wcn1_cut as W
sys.path.insert(0, W.TIA1)
import tia1_lib as L
S = L.load_sample(); n = S["n"]; A = np.load(os.path.join(L.EXT, "stage_A.npz")); o = np.argsort(A["source_id"]); k = o[np.searchsorted(A["source_id"][o], S["st"]["source_id"])]
T = {f: np.asarray(A[f][k], float) for f in ("ra", "dec", "parallax", "pmra", "pmdec", "pmra_error", "pmdec_error", "phot_g_mean_mag")}
m = W.allowed(L.B, T, np.arange(n), n + np.arange(n)); print(f"real pairs: {n}; inside the cut: {int(m.sum())}")
