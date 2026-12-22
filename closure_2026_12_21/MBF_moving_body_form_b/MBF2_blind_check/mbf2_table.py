#!/usr/bin/env python3
"""Collect MBF2 run outputs into tables.
  runs_A -> F_TABLE_BLIND.tsv (+ RUN_STATUS_A.tsv)
  runs_B -> F_TABLE_HELD_SPHERE.tsv (+ RUN_STATUS_B.tsv)
t_Gyr: 'steady' if every graded f moved by < 0.02 between 5 and 10 Gyr AND the upstream fast front moved by < 10 per
cent (or is absent); otherwise the time of the last good output (10 if the run reached 10 Gyr; earlier if the hold
constraint lost its solution, see RUN_STATUS)."""
import json, glob, os, sys
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
DIRS = ("up", "down", "across", "avg")


def label(d):
    hist = d["hist"]
    last = hist[-1]
    # the last output with a converged solve: if the run failed, the failing snapshot is the last entry
    good = hist[:-1] if d["fail"] else hist
    if not good:
        good = hist[:1]
    fin = good[-1]
    h5 = [h for h in good if abs(h["t_gyr"] - 5.0) < 1e-3]
    steady = False
    if not d["fail"] and abs(fin["t_gyr"] - 10.0) < 1e-3 and h5:
        h5 = h5[0]
        dmax = 0.0
        for rk, v in fin["f"].items():
            if v is None or v["extra_over_newton"] < 0.1:
                continue
            for q in DIRS:
                dmax = max(dmax, abs(v[q] - h5["f"][rk][q]))
        fa, fb = h5.get("upstream_fast_front_kpc"), fin.get("upstream_fast_front_kpc")
        front_ok = (fa is None and fb is None) or (fa and fb and abs(fb - fa) / fa < 0.1)
        steady = dmax < 0.02 and front_ok
    if d.get("stop") and d["start"] != "unheld":
        steady = True          # stripped and steady (early stop rule, DEPARTURES D4)
    t = "steady" if steady else f"{fin['t_gyr']:.2f}".rstrip("0").rstrip(".")
    return fin, t


def build(rundir, out_tsv, status_tsv, start_name=None):
    rows = ["M_msun\tr_kpc\tw_kms\tdir\tfooting\tmuK_perMpc\tstart\tt_Gyr\tf"]
    st = ["M_msun\tfooting\tmuK_perMpc\tw_kms\tstart\tr_in_kpc\tR_out_kpc\tt_last_good_Gyr\tfail\tnretry\t"
          "front_kpc_at_last\tmax_held_flux_over_a0_at_last\twall_s"]
    for fn in sorted(glob.glob(os.path.join(here, rundir, "*.json"))):
        d = json.load(open(fn))
        fin, t = label(d)
        sname = start_name or d["start"]
        for rk in ("1.0", "3.0", "10.0", "30.0", "100.0"):
            v = fin["f"].get(rk)
            for q in DIRS:
                f = "nan" if v is None else f"{v[q]:.4f}"
                rows.append(f"{d['M_msun']:.0e}\t{float(rk):g}\t{d['w_kms']:g}\t{q}\t{d['footing']}\t{d['muK_perMpc']:g}\t"
                            f"{sname}\t{t}\t{f}")
        st.append(f"{d['M_msun']:.0e}\t{d['footing']}\t{d['muK_perMpc']:g}\t{d['w_kms']:g}\t{sname}\t{d['r_in_kpc']:.2f}\t"
                  f"{d['r_out_kpc']:g}\t{fin['t_gyr']:.3f}\t{(d['fail'] or 'none')}\t{d.get('nretry', 0)}\t"
                  f"{fin.get('upstream_fast_front_kpc')}\t{fin.get('max_held_flux_over_a0', float('nan')):.3f}\t{d['wall']:.0f}")
    open(os.path.join(here, out_tsv), "w").write("\n".join(rows) + "\n")
    open(os.path.join(here, status_tsv), "w").write("\n".join(st) + "\n")
    print(out_tsv, len(rows) - 1, "rows")


if __name__ == "__main__":
    build("runs_A", "F_TABLE_BLIND.tsv", "RUN_STATUS_A.tsv")
    if glob.glob(os.path.join(here, "runs_B", "*.json")):
        build("runs_B", "F_TABLE_HELD_SPHERE.tsv", "RUN_STATUS_B.tsv", start_name="held_sphere_300kpc")
    if glob.glob(os.path.join(here, "runs_mutate", "*.json")):
        build("runs_mutate", "F_TABLE_MUTATE.tsv", "RUN_STATUS_MUTATE.tsv")
