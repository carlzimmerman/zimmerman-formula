#!/usr/bin/env python3
"""DR4PG4 one-off configuration extraction: runs the record's loader ONCE (DR4PG2's setup: pairs, configuration, sky inputs;
the data's vtilde is dropped by that setup) and writes the light pair configuration and the per-sample sky inputs to
work/prep/, so that no fit or sky worker has to run the loader (which alone takes a process to about 2.5 GB resident).
--what cfg writes only the light configuration (no velocity of any kind); --what gls (the sky inputs) is not run without the
coordinating session's word, because the forward model's perspective term carries star 1's measured proper motion and
radial velocity.  caffeinate -i nice -n 17 python3 -I -B pg4_prep.py --what cfg
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import os, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg4_lib as L  # noqa: E402
sys.path.pop(0)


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
            with open(os.path.join(d, f"GLs_{t}.pkl.tmp"), "wb") as fh:
                pickle.dump(c["GLs"], fh, protocol=5)
            os.replace(os.path.join(d, f"GLs_{t}.pkl.tmp"), os.path.join(d, f"GLs_{t}.pkl"))
    for t in L.TAGS:
        print(t, "light configuration columns:", sorted(light[t]["conf"]), "+ idx, cell, slice, n")
    with open(os.path.join(d, "cfg.pkl.tmp"), "wb") as fh:
        pickle.dump(light, fh, protocol=5)
    os.replace(os.path.join(d, "cfg.pkl.tmp"), os.path.join(d, "cfg.pkl"))
    print(f"prep written; peak resident {L.rss_gb():.2f} GB. " + L.HDR)


if __name__ == "__main__":
    main()
