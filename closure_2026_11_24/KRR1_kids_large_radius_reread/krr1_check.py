#!/usr/bin/env python3
"""KRR1 independent check (separate code, not importing krr1.py). For R > R_s the T0 halo is entirely inside R, so its ESD is exactly
M_tot / (pi R^2) with M_tot = M_b (1 + S). Recompute form B's UNCORRECTED G1M and G3M amplitudes (canonical / alt, k 2, S1, z 0.3)
from the B21 files, lr_lenses masses and RRG1 rows, with the full covariance, and compare with krr1.json. Also a diagonal-error
reading. Reads krr1.json read-only.   nice -n 19 python3 -I -B krr1_check.py -> krr1_check.out / .json
kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import os, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
B = os.path.join(REPO, "real_research", "data", "lensing_rar", "brouwer2021_rar")
G, MSUN, PC = 6.6743e-11, 1.98847e30, 3.0857e16
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
rows = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
LMS = [8.0, 9.0, 9.4, 10.0, 10.45, 10.7, 10.9, 11.2, 11.5]
D94 = {"canonical": 0.856, "alt": 0.777}; D1045 = {"canonical": 0.982, "alt": 0.890}     # CLA2 S1, z 0.3, k 2 (NDT1's table)
def S(f, lM):
    t = min(max((lM - 9.4) / 1.05, 0), 1); D = 10 ** ((1 - t) * math.log10(D94[f]) + t * math.log10(D1045[f]))
    xk = 10 ** np.interp(min(max(lM, 8.0), 11.5), LMS, [math.log10(rows[f"{f}|z0.3|k2|{m}"]["x_k"]) for m in LMS])
    return D * (math.sqrt(1 + 4 * xk * xk) - 1) / 2
d = np.concatenate([(lambda a: a[:, 1] / a[:, 4])(np.loadtxt(os.path.join(B, f"Fig-3_Lensing-rotation-curves_Massbin-{i}.txt"))) for i in (1, 2, 3, 4)])
R = np.loadtxt(os.path.join(B, "Fig-3_Lensing-rotation-curves_Massbin-1.txt"))[:, 0]
cv = np.loadtxt(os.path.join(B, "Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt"))
C = np.zeros((60, 60)); edges = sorted(set(cv[:, 0])); rr = sorted(set(cv[:, 2]))
for row in cv:
    a = edges.index(row[0]) * 15 + rr.index(row[2]); b = edges.index(row[1]) * 15 + rr.index(row[3]); C[a, b] = row[4] / row[6]
L = np.load(os.path.join(REPO, "real_research", "data", "lensing_rar", "lr_lenses.npz")); lmS = L["logM"]; Mg = L["Mgal"]
E = [8.5, 10.3, 10.6, 10.8, 11.0]; out = {}; J = json.load(open(os.path.join(HERE, "krr1.json")))
for f in ("canonical", "alt"):
    m = np.zeros(60)
    for i in range(4):
        sel = (lmS >= E[i]) & (lmS < E[i + 1]); lg = np.log10(Mg[sel]); bins = np.round(lg / 0.05) * 0.05   # own binning (0.05 dex, centred)
        u, c = np.unique(bins, return_counts=True); Mt = sum(cc * 10 ** uu * (1 + S(f, uu)) for uu, cc in zip(u, c)) / sel.sum()
        m[i * 15:(i + 1) * 15] = Mt / (math.pi * (R * 1e6) ** 2)
    for g, (lo, hi) in (("G1M", (0.5, 1.1)), ("G3M", (1.3, 2.7))):
        ix = np.array([b * 15 + j for b in range(4) for j in range(15) if lo <= R[j] <= hi])
        Ci = np.linalg.inv(C[np.ix_(ix, ix)]); A = (m[ix] @ Ci @ d[ix]) / (m[ix] @ Ci @ m[ix])
        Ad = np.sum(m[ix] * d[ix] / np.diag(C)[ix]) / np.sum(m[ix] ** 2 / np.diag(C)[ix])
        main = J["runs"][f"B|{f}|k2|S1|x1.0"]["UNCORRECTED"]["grade"][g]["logA"]
        out[f"{f}|{g}"] = dict(check_logA=float(math.log10(A)), diag_logA=float(math.log10(Ad)), main_logA=main, diff=float(math.log10(A) - main))
        print(f"{f} {g}: check log A {math.log10(A):+.3f} (diagonal {math.log10(Ad):+.3f}) vs krr1 {main:+.3f} -> diff {math.log10(A) - main:+.4f}")
ok = all(abs(v["diff"]) <= 0.02 for v in out.values()); out["agree_within_0.02_dex"] = ok; print("agree within 0.02 dex:", ok)
json.dump(out, open(os.path.join(HERE, "krr1_check.json"), "w"), indent=1)
