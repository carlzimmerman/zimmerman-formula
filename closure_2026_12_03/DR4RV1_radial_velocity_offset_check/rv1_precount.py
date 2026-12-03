#!/usr/bin/env python3
"""DR4RV1 pre-count (run BEFORE FROZEN_CRITERIA.md was written).  No radial-velocity difference is formed here: only the
per-star radial_velocity_error values, a finite-RV flag, masses, separations and the Newtonian circular speed vc are read.

Input: DR4SX1's sample U (git-ignored scratch CSV built by closure_2026_12_03/DR4SX1_rb_outside_2_30_kau/sx1_build.py,
d < 250 pc asserted there and again here) and the read-only 250 pc extract's stage_A table (per-star columns).
kappa = 1/2 FITTED; footings never pooled; adopts nothing.  No line here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import json, os, socket
import numpy as np


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (DR4RV1)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
EXT = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract")
UCSV = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv")
GM_SUN, AU = 1.32712440018e20, 1.495978707e11


def load_pairs():
    u = np.genfromtxt(UCSV, delimiter=",", names=True)
    sid = np.genfromtxt(UCSV, delimiter=",", skip_header=1, usecols=(8, 9), dtype=np.int64)
    A = np.load(os.path.join(EXT, "stage_A.npz"))
    src = A["source_id"]
    o = np.argsort(src)
    ia = o[np.searchsorted(src, sid[:, 0], sorter=o)]
    ib = o[np.searchsorted(src, sid[:, 1], sorter=o)]
    assert np.all(src[ia] == sid[:, 0]) and np.all(src[ib] == sid[:, 1])
    return u, A, ia, ib


def main():
    u, A, ia, ib = load_pairs()
    assert np.max(u["d_pc"]) < 250.0
    s = u["sep_kAU"]; Mt = u["M1_msun"] + u["M2_msun"]
    vc = np.sqrt(GM_SUN * Mt / (s * 1e3 * AU)) / 1e3
    e1 = A["radial_velocity_error"][ia].astype(float); e2 = A["radial_velocity_error"][ib].astype(float)
    both = np.isfinite(A["radial_velocity"][ia]) & np.isfinite(A["radial_velocity"][ib])
    assert np.all(both == (u["n_rv"] == 2))
    erv = np.hypot(e1, e2)
    win = (s > 0.3) & (s < 30.0)
    close, mid = win & (s < 2.0), win & (s >= 2.0)
    L = ["DR4RV1 pre-count (no radial-velocity difference formed). kappa = 1/2 FITTED; footings never pooled; adopts nothing.",
         f"  sample U pairs {len(s):,d}; 0.3-30 kAU {int(win.sum()):,d}; both RVs in 0.3-30 kAU {int((win & both).sum()):,d}"]
    res = {"n_U": int(len(s)), "n_win": int(win.sum()), "n_both": int((win & both).sum()), "rows": []}
    L.append("  pool   | both RV | erv<1 | erv<2 | erv<3 km/s | erv/vc<0.5 | <1 | <2 | median erv | median vc")
    for name, m in (("close", close), ("mid", mid), ("all", win)):
        mb = m & both
        row = dict(pool=name, both=int(mb.sum()), abs1=int((mb & (erv < 1)).sum()), abs2=int((mb & (erv < 2)).sum()),
                   abs3=int((mb & (erv < 3)).sum()), r05=int((mb & (erv < 0.5 * vc)).sum()), r1=int((mb & (erv < vc)).sum()),
                   r2=int((mb & (erv < 2 * vc)).sum()), med_erv=float(np.median(erv[mb])), med_vc=float(np.median(vc[mb])))
        res["rows"].append(row)
        L.append(f"  {name:6s} | {row['both']:6d} | {row['abs1']:5d} | {row['abs2']:5d} | {row['abs3']:5d} | {row['r05']:6d} | "
                 f"{row['r1']:5d} | {row['r2']:5d} | {row['med_erv']:.3f} | {row['med_vc']:.3f}")
    # per-star error percentiles (quality cut line) among both-RV pairs in the window
    emax = np.maximum(e1, e2)[win & both]
    q = np.percentile(emax, [33.33, 50, 66.67, 90])
    res["emax_pct_33_50_67_90"] = q.tolist()
    L.append(f"  larger per-star RV error per pair, percentiles 33/50/67/90: {q[0]:.3f} / {q[1]:.3f} / {q[2]:.3f} / {q[3]:.3f} km/s")
    th = u["theta_arcsec"][win & both]
    L.append(f"  both-RV window pairs with theta < 4 arcsec: {int((th < 4).sum()):,d}")
    res["n_theta_lt4"] = int((th < 4).sum())
    json.dump(res, open(os.path.join(HERE, "rv1_precount.json"), "w"), indent=1)
    open(os.path.join(HERE, "rv1_precount.out"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
