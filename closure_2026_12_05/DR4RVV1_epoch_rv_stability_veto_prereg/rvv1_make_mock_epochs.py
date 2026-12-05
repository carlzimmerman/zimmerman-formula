#!/usr/bin/env python3
"""DR4RVV1: mock epoch files and a mock catalogue for testing rvv1_score.py before any real value exists (work/ only).
One P-DR4 sky (seed 20261205990) through the registered pipeline's copy; every eligible star gets central-case transits with
its companion's RV curve plus noise whose QUOTED errors are 1.3 x too small (so C1 has something to calibrate), 1 % of
transits replaced by a spurious +-60 km/s value (the D2 outlier rule), a source_validity.csv marking 2 % of stars invalid
(half scatter-like), and an empty double_lined.txt.
  caffeinate -i nice -n 17 python3 -I -B rvv1_make_mock_epochs.py work/mock_epochs
Information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane reads.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv, json
import numpy as np
import rvv1_lib as R
import rvv1_forecast as FC

L = R.L


def main():
    d = os.path.abspath(sys.argv[1]); assert d.startswith(R.WORK)
    os.makedirs(d, exist_ok=True)
    sf = json.load(open(os.path.join(L.HERE, "tia1_calib.json")))["sf_dr4"]
    S = R.load_sample_rv(); pool = L.load_pool()
    pop, _ = FC.hyp_def("PDR4", sf)
    txt, ki, _, _ = L.run_sky(S, pool, pop, 20261205990, None)
    open(os.path.join(d, "mock_catalog.csv"), "w").write(txt)
    sky = FC.LAST[0]
    st, n = S["st"], S["n"]
    cs = L.cat_star(*sky.cs)
    grvs_m = R.grvs_est(st["phot_g_mean_mag"] + cs["dG"], st["bp_rp"])
    elig = st["elig"] & (grvs_m < 14)
    rng = np.random.default_rng(20261205991)
    ep = R.mock_epochs(sky, rng, "central", grvs_m, elig)
    with open(os.path.join(d, "epoch_rv.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["source_id", "t_yr", "rv", "rv_err", "valid", "invalid_scatter"])
        for j in range(2 * n):
            if ep[j] is None:
                continue
            t, v, e = ep[j]
            v = v * 1.3                                   # true noise 1.3 x the quoted error (companion curve scaled too; harmless)
            spur = rng.random(len(t)) < 0.01
            v = np.where(spur, rng.choice([-60.0, 60.0], len(t)), v)
            for a, b, c in zip(t, v, e):
                w.writerow([int(st["source_id"][j]), f"{a:.5f}", f"{b:.4f}", f"{c:.4f}", 1, 0])
    ev = np.flatnonzero(elig)
    bad = rng.choice(ev, int(0.02 * len(ev)), replace=False)
    with open(os.path.join(d, "source_validity.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["source_id", "valid", "scatter_like"])
        for i, j in enumerate(bad):
            w.writerow([int(st["source_id"][j]), 0, int(i % 2)])
    open(os.path.join(d, "double_lined.txt"), "w").write("")
    print(f"mock epochs: {int(elig.sum())} eligible stars, {len(ki)} catalogue pairs -> {os.path.relpath(d, R.ROOT)}")


if __name__ == "__main__":
    main()
