#!/usr/bin/env python3
"""DR4RV1 second path for k_RV (criteria section 5): unbinned per-pair likelihood with an outlier mixture, each component truncated
to the frozen builder's RV screen |Delta rv| <= max(3 erv, 3 vc).  Orbit densities by Monte Carlo over 200 library draws per pair
(own seed, independent of the median fit's mocks).  Profile likelihood over the outlier fraction; error from Delta lnL = 0.5.
kappa = 1/2 FITTED; footings never pooled (Newton only, no a0); adopts nothing.  No line here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import json, os
import numpy as np
from scipy.special import ndtr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rv1_run as RUN  # noqa: E402  (also installs the no-network guard)

KGRID = np.round(np.arange(0.30, 2.0001, 0.005), 4)   # DEPARTURES D3: widened from 0.70-1.50 before this path was run
FGRID = np.round(np.arange(0.0, 0.3001, 0.01), 3)
R2 = 200


def profile(D, M, rows, ferr=1.0, csys=1.0):
    x = D["drv"][rows][:, None]
    A = M["Arv"][rows]
    sig = ferr * D["erv"][rows][:, None]
    Lc = D["L"][rows][:, None]
    sysv = csys * D["sys"][rows][:, None]
    so = np.sqrt(D["erv"][rows] ** 2 + 25.0)
    Lr = D["L"][rows]
    p_out = np.exp(-0.5 * (D["drv"][rows] / so) ** 2) / (np.sqrt(2 * np.pi) * so) / (ndtr(Lr / so) - ndtr(-Lr / so))
    out = np.empty((len(KGRID), len(FGRID)))
    for i, k in enumerate(KGRID):
        mu = k * A + sysv
        norm = ndtr((Lc - mu) / sig) - ndtr((-Lc - mu) / sig)
        dens = np.exp(-0.5 * ((x - mu) / sig) ** 2) / (np.sqrt(2 * np.pi) * sig) / np.maximum(norm, 1e-300)
        p_orb = dens.mean(1)
        for j, f in enumerate(FGRID):
            out[i, j] = np.sum(np.log((1 - f) * p_orb + f * p_out + 1e-300))
    prof = out.max(1)
    ib = int(np.argmax(prof))
    kbest = KGRID[ib]
    inside = KGRID[prof >= prof[ib] - 0.5]
    return dict(k=float(kbest), lo=float(inside.min()), hi=float(inside.max()), sig=float(0.5 * (inside.max() - inside.min())),
                f_best=float(FGRID[int(np.argmax(out[ib]))]), at_edge=bool(ib in (0, len(KGRID) - 1)))


def main():
    D = RUN.build_data()
    lib = RUN.orbit_library(1.39)
    M = RUN.make_mocks(D, lib, [RUN.SEED, 31], R=R2)
    del lib
    s, P = D["s"], D["erv"] < D["vc"]
    L = ["DR4RV1 second path: outlier-mixture likelihood for k_RV (" + RUN.HDR + ")",
         "  row                      |    n | k_RV (Delta lnL 0.5 interval)        | outlier fraction"]
    res = []
    for name, m, fe, cs in (("close|P", P & (s < 2), 1.0, 1.0), ("mid|P", P & (s >= 2), 1.0, 1.0), ("all|P", P, 1.0, 1.0),
                            ("all|P|ferr0.8", P, 0.8, 1.0), ("all|P|ferr1.2", P, 1.2, 1.0),
                            ("all|P|csys0", P, 1.0, 0.0), ("all|P|csys2", P, 1.0, 2.0)):
        r = profile(D, M, np.where(m)[0], fe, cs)
        r.update(name=name, n=int(m.sum()))
        res.append(r)
        L.append(f"  {name:24s} | {r['n']:4d} | {r['k']:.3f} [{r['lo']:.3f}, {r['hi']:.3f}] (+- {r['sig']:.3f}){' AT GRID EDGE' if r['at_edge'] else ''} | {r['f_best']:.2f}")
    L.append(RUN.HDR)
    json.dump(res, open(os.path.join(HERE, "rv1_second_path.json"), "w"), indent=1)
    open(os.path.join(HERE, "rv1_second_path.out"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
