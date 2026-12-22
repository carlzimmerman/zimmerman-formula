#!/usr/bin/env python3
"""LSC1: calibrated copies of the record's KiDS cluster sets (D and the PSF-leak terms times f(z_l) of lsc1_calib.json; errors scale with the amplitude
inside the grader).   python3 -I lsc1_sets.py  -> tmp/set_*/   The record's sets are read only."""
import json, os, shutil
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); RB = os.path.join(REPO, "rebuild_2026_10_22"); LEG = os.path.join(REPO, "closure_2026_12_09", "KLC1_kids_legacy_cluster_outer_shear_g13a", "set_LEGACY"); K = json.load(open(os.path.join(HERE, "lsc1_calib.json")))
SRC = {"LEGACY": [os.path.join(LEG, x) for x in ("x7_measure_percluster.npz", "x2_replay_percluster.npz", "x7_analysis_results.json")], "K1000": [os.path.join(RB, "X7_cluster_core_significance", "x7_measure_percluster.npz"), os.path.join(RB, "X2_cluster_outskirts", "x2_replay_percluster.npz"), os.path.join(RB, "X7_cluster_core_significance", "x7_analysis_results.json")]}
for name, cat, mode in (("ONE", "LEGACY", None), ("LEG_bin", "LEGACY", "bin"), ("LEG_carried", "LEGACY", "carried"), ("LEG_shift", "LEGACY", "shift"), ("K1000_bin", "K1000", "bin"), ("LEG_binT", "LEGACY", "bin"), ("ONET", "LEGACY", None), ("LEG_binR", "LEGACY", "bin")):
    d = os.path.join(HERE, "tmp", f"set_{name}"); os.makedirs(d, exist_ok=True); a, b, j = SRC[cat]
    for p, keys, out in ((a, ("D", "leakP", "leakT"), "x7_measure_percluster.npz"), (b, ("D",), "x2_replay_percluster.npz")):
        X = dict(np.load(p, allow_pickle=True)); f = np.ones(len(X["z"])) if mode is None else np.interp(np.asarray(X["z"], float), K["zl"], K[cat][mode])
        for k in keys: X[k] = X[k] * f.reshape((-1,) + (1,) * (X[k].ndim - 1))
        if name.endswith("T") and "leakT" in X: X["leakP"] = X["leakT"].copy()                       # per-tile PSF leakage in place of per-patch (M3A1's C4e)
        if name.endswith("R") and "leakT" in X:                                                    # only what the injection test leaves unexplained (lsc1_inject.py go, needed first)
            LS = np.load(os.path.join(HERE, "tmp", "inject_templates.npz"))["LS"] * f[:, None, None]; X["leakP"] = X["leakT"] - np.stack([LS * 0.672 / 0.686, LS], 1)
        np.savez(os.path.join(d, out), **X)
    shutil.copy(j, os.path.join(d, "x7_analysis_results.json")); print(name, "f median", round(float(np.median(f)), 4))
