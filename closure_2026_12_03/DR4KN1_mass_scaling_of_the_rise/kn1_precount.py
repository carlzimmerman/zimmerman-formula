#!/usr/bin/env python3
"""DR4KN1 pre-count (before the criteria freeze): reads ONLY the separation and mass columns (and d_pc for the distance
assertion) of the two samples, to fix the total-mass class edges and to count pairs per (mass class, separation bin) cell.
No velocity column is read. POST HOC, information only.
  caffeinate -i nice -n 17 python3 -I -B kn1_precount.py <catalogue U> <catalogue V>
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."""
import sys, csv, json, os
import numpy as np

BINS = [0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0]


def cols(path):
    r = csv.DictReader(open(path))
    s, m, d = [], [], []
    for row in r:
        s.append(float(row["sep_kAU"])); m.append(float(row["M1_msun"]) + float(row["M2_msun"])); d.append(float(row["d_pc"]))
    return np.array(s), np.array(m), np.array(d)


def main():
    out = {}
    S = {}
    for tag, p in zip("UV", sys.argv[1:3]):
        s, m, d = cols(p)
        k = (s >= 0.3) & (s < 30.0)
        S[tag] = (s[k], m[k])
        out[tag] = dict(n_all=int(len(s)), n_0p3_30=int(k.sum()), d_min=float(d.min()), d_max=float(d.max()))
    mall = np.r_[S["U"][1], S["V"][1]]
    q = np.quantile(mall, [0.2, 0.4, 0.6, 0.8])
    out["pooled_mass_quintiles"] = [float(x) for x in q]
    edges = [0.0] + [round(float(x), 2) for x in q] + [99.0]
    out["edges_rounded"] = edges
    for tag in "UV":
        s, m = S[tag]
        cnt = np.zeros((5, 12), int)
        lm = np.zeros(5)
        for i in range(5):
            mi = (m >= edges[i]) & (m < edges[i + 1])
            lm[i] = np.median(np.log10(m[mi]))
            for j in range(12):
                cnt[i, j] = int(np.sum(mi & (s >= BINS[j]) & (s < BINS[j + 1])))
        out[tag]["cell_counts"] = cnt.tolist()
        out[tag]["class_median_log10M"] = lm.tolist()
        out[tag]["mass_quantiles_5_50_95"] = [float(x) for x in np.quantile(m, [0.05, 0.5, 0.95])]
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
