#!/usr/bin/env python3
"""DR4PG4 one-off configuration extraction: runs the record's loader ONCE (DR4PG2's setup: pairs, configuration, sky inputs;
the data's vtilde is dropped by that setup) and writes the light pair configuration and the per-sample sky inputs to
work/prep/, so that no fit or sky worker has to run the loader (which alone takes a process to about 2.5 GB resident).
--what cfg writes only the light configuration (no velocity of any kind); --what gls writes the sky inputs reduced to the columns
the forward model reads (DEPARTURES.md C2: star 1's pmra / pmdec and vr_meas as systemic motion; never star 2's motion),
with an asserted column list and a planted-column twin that must fail.  caffeinate -i nice -n 17 python3 -I -B pg4_prep.py --what cfg
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import os, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg4_lib as L  # noqa: E402
sys.path.pop(0)


STAR_KEEP = ("phot_g_mean_mag1", "phot_g_mean_mag2", "parallax_error1", "parallax_error2", "pmra_error1", "pmra_error2",
             "pmdec_error1", "pmdec_error2", "pmra1", "pmdec1")
GLS_KEEP = ("c", "star", "has_rv", "vr_meas", "L1", "L2", "n", "pool_thermal", "pool_flat")
C_KEEP = ("sep_kAU", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "R_chance")
VEL_WORDS = ("pm", "radial", "vel", "vr", "v_", "dE", "dN", "vt", "vperp")


def check_gls(g):
    """assert the exact columns; fail on any velocity column beyond star 1's pmra / pmdec and vr_meas."""
    assert tuple(sorted(g)) == tuple(sorted(GLS_KEEP)), sorted(g)
    assert tuple(sorted(g["star"])) == tuple(sorted(STAR_KEEP)), sorted(g["star"])
    assert tuple(sorted(g["c"])) == tuple(sorted(C_KEEP)), sorted(g["c"])
    allowed = {"pmra1", "pmdec1", "pmra_error1", "pmra_error2", "pmdec_error1", "pmdec_error2"}
    for k in g["star"]:
        if any(w in k for w in VEL_WORDS):
            assert k in allowed, k
    for k in g["c"]:
        assert not any(w in k for w in VEL_WORDS), k


def strip_gls(G):
    g = {k: G[k] for k in GLS_KEEP}
    g["star"] = {k: G["star"][k] for k in STAR_KEEP}
    g["c"] = {k: G["c"][k] for k in C_KEEP}
    return g


def main():
    import argparse
    ap = argparse.ArgumentParser(); ap.add_argument("--what", default="cfg")
    a = ap.parse_args()
    smp, cfg, edges = L.setup()
    d = os.path.join(L.WORK, "prep"); os.makedirs(d, exist_ok=True)
    light = {}
    for t in L.TAGS:
        c = cfg[t]
        light[t] = dict(idx=c["idx"], cell=c["cell"], slice=c["slice"], n=c["n"],
                        conf={k: c["conf"][k] for k in ("lg", "s", "d", "ruwe")})
        if a.what == "gls":
            g = strip_gls(c["GLs"])
            check_gls(g)
            twin = dict(g); twin["star"] = dict(g["star"]); twin["star"]["pmra2"] = g["star"]["pmra1"] * 0
            try:
                check_gls(twin)
                raise SystemExit("planted-column twin did NOT fail: nothing written")
            except AssertionError:
                print(t, "planted-column twin (pmra2 added) fails the check, as it must")
            print(t, "sky-input columns:", sorted(g), "star:", sorted(g["star"]), "c:", sorted(g["c"]))
            with open(os.path.join(d, f"GLs_{t}.pkl.tmp"), "wb") as fh:
                pickle.dump(g, fh, protocol=5)
            os.replace(os.path.join(d, f"GLs_{t}.pkl.tmp"), os.path.join(d, f"GLs_{t}.pkl"))
    for t in L.TAGS:
        print(t, "light configuration columns:", sorted(light[t]["conf"]), "+ idx, cell, slice, n")
    with open(os.path.join(d, "cfg.pkl.tmp"), "wb") as fh:
        pickle.dump(light, fh, protocol=5)
    os.replace(os.path.join(d, "cfg.pkl.tmp"), os.path.join(d, "cfg.pkl"))
    print(f"prep written; peak resident {L.rss_gb():.2f} GB. " + L.HDR)


if __name__ == "__main__":
    main()
