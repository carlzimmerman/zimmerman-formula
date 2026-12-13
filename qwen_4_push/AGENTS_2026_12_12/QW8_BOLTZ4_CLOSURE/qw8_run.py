#!/usr/bin/env python3
"""QW8_BOLTZ4_CLOSURE run driver: one frozen setting set per tag -> qw8_<tag>.json.

  python3 -B qw8_run.py prod|high|L3|K1_repeat|twinbase|footalt

Every setting is frozen in FROZEN_CRITERIA.md section 4.  `footalt` is the alt-footing control:
the same production run with a0 = 1.1312e-10 m/s^2 in the parameter record -- it must be
bit-identical (no a0 enters the Boltzmann step), and is a control, not a second model.

kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import qw5_tc_recomb as R
import qw8_engine as W

SET = {
    "prod":     dict(nmax=120, lmax=500, tcl=2.0, dtmax=0.2, n_ref=16, n_blocks=4),
    "high":     dict(nmax=240, lmax=700, tcl=6.0, dtmax=0.1, n_ref=16, n_blocks=4),
    "L3":       dict(nmax=120, lmax=2100, tcl=2.0, dtmax=0.2, n_ref=16, n_blocks=4),
    "K1_repeat": dict(nmax=60, lmax=350, tcl=2.0, dtmax=0.5, n_ref=8, n_blocks=4),
    "twinbase": dict(nmax=60, lmax=350, tcl=2.0, dtmax=0.5, n_ref=8, n_blocks=4),
    "footalt":  dict(nmax=60, lmax=350, tcl=2.0, dtmax=0.5, n_ref=8, n_blocks=4),
}
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}


def main():
    tag = sys.argv[1] if len(sys.argv) > 1 else "twinbase"
    if tag in ("twinbase", "footalt"):
        st = SET[tag]
    else:
        st = SET[tag]
    bg = R.Background(R.load_params())
    rec = R.solve_recombination(bg)
    d, out, sol, res, bg, rec = W.run(repair="all", doppler="rec", dsign=+1.0, bg=bg, rec=rec,
                                      label=tag, **st)
    d["a0_footing"] = A0["alt"] if tag == "footalt" else A0["canonical"]
    d["footing"] = "alt" if tag == "footalt" else "canonical"
    d["CAMB_version"] = "1.6.6"
    d["K_SPLIT"] = 0.02
    d["eta_late_pad"] = 100.0
    with open(os.path.join(HERE, f"qw8_{tag}.json"), "w") as f:
        json.dump(d, f)
    if tag == "prod":
        np.savez(os.path.join(HERE, "qw8_prod_los.npz"), k=np.asarray(d["k"]),
                 **{q: np.asarray(res["los"][q]) for q in ("eta", "S0", "S1", "S2", "SE", "W")})
    print(f"[{tag}] wall={d['wall']:.1f}s nstep={d['nstep']} z_rec={d['z_rec']:.5f} "
          f"rs={d['rs']:.5f} lA={d['lA']:.4f} lmax={d['lmax']}")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
