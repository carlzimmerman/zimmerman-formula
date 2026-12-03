#!/usr/bin/env python3
"""DR4CP1 second path for R0 (criteria section 7).  Separate statistic and fit: two coarse bins per cell (0.3-2 and 2-30 kAU,
one median of vtilde below the cap each, against the extended thermal model's median over the same range); vtilde formed here
in SI from the catalogue's v_perp, masses and separation; reference = the 64 main H0 skies' per-pair (s, vtilde) saved by
cp1_skies.py; own bootstrap (seed 4242, 300: pairs resampled in each cell, skies resampled for the reference); own fit
(scipy.optimize.minimize, Powell, on the effective-variance chi2), errors = SD of R0 over the 300 bootstrap refits.
Pass: joint R0 within 1 sigma(R0) of the main path's and its error within a factor 1.5.
  CP1_SCR=<scratch> caffeinate -i nice -n 17 python3 -I -B cp1_check.py
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import csv, json, math, os
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cp1_common as K  # noqa: E402  (cell and sample definitions only)
sys.path.pop(0)

SCR = os.environ["CP1_SCR"]
G_SI, MSUN_SI, AU_SI = 6.67430e-11, 1.98847e30, 1.495978707e11
CAP = K.wbp.VTCAP
NB, SEED = 300, 4242
RANGES = ((0.3, 2.0), (2.0, 30.0))
skX, vtX, _ = K.SR.SM.extended_model("thermal")
MOD = [np.median(vtX[(skX >= a) & (skX < b) & (vtX < CAP)]) for a, b in RANGES]


def ratio(s, v):
    out = []
    for (a, b), mm in zip(RANGES, MOD):
        m = (s >= a) & (s < b) & (v < CAP)
        out.append(np.median(v[m]) / mm - 1 if m.sum() >= 2 else np.nan)
    return out


rng = np.random.default_rng(SEED)
L, R, LB, RB = [], [], [], []
for smp in ("U", "V"):
    rows = list(csv.DictReader(open(K.CAT[smp])))
    s = np.array([float(r["sep_kAU"]) for r in rows]); vp = np.array([float(r["v_perp_kms"]) for r in rows])
    Mt = np.array([float(r["M1_msun"]) + float(r["M2_msun"]) for r in rows])
    vt = vp * 1e3 / np.sqrt(G_SI * Mt * MSUN_SI / (s * 1e3 * AU_SI))
    _, _, ex = K.load_nonvel(smp)
    lab, names, _, _ = K.cells_of(ex, s)
    sky = np.load(os.path.join(SCR, f"cp1_main_{smp}.npz"))["vt_H0"]       # (64, 2, n): mock s, mock vtilde
    for i in range(len(names)):
        idx = np.flatnonzero(lab == i)
        d = np.array(ratio(s[idx], vt[idx]))
        ms = np.array([ratio(sky[k, 0, idx], sky[k, 1, idx]) for k in range(sky.shape[0])])   # (64, 2)
        D = d - ms.mean(0)
        L.append(D[0]); R.append(D[1] - D[0])
        lb, rb = [], []
        for b in range(NB):
            j = idx[rng.integers(0, len(idx), len(idx))]
            db = np.array(ratio(s[j], vt[j])); kb = rng.integers(0, ms.shape[0], ms.shape[0])
            Db = db - ms[kb].mean(0)
            lb.append(Db[0]); rb.append(Db[1] - Db[0])
        LB.append(lb); RB.append(rb)
L, R, LB, RB = np.array(L), np.array(R), np.array(LB).T, np.array(RB).T     # LB, RB: (NB, 18)
V = np.array([np.cov(np.vstack([LB[:, i], RB[:, i]])) for i in range(L.size)])


def chi2(p, Lx, Rx):
    ve = V[:, 1, 1] - 2 * p[1] * V[:, 0, 1] + p[1] ** 2 * V[:, 0, 0]
    return float(np.sum((Rx - p[0] - p[1] * Lx) ** 2 / ve))


def fit(Lx, Rx):
    return minimize(chi2, [0.0, 0.5], args=(Lx, Rx), method="Powell", options=dict(xtol=1e-8, ftol=1e-12)).x


p0 = fit(L, R)
pb = np.array([fit(LB[b], RB[b]) for b in range(NB)])
sR0 = float(np.std(pb[:, 0], ddof=1)); ss = float(np.std(pb[:, 1], ddof=1))
main = json.load(open(os.path.join(K.HERE, "cp1_results.json")))["fit_joint"]
mR0, msR0 = main["par"][0], main["err"][0]
ok = abs(p0[0] - mR0) < msR0 and (1 / 1.5) <= sR0 / msR0 <= 1.5
lines = ["DR4CP1 second path (coarse two-bin statistic, own vtilde in SI, own bootstrap and fit). kappa = 1/2 and 5.41 FITTED; adopts nothing.",
         "  per cell L / R: " + "; ".join(f"{x:+.3f}/{y:+.3f}" for x, y in zip(L, R)),
         f"  joint R0 {p0[0]:+.4f} +- {sR0:.4f} (bootstrap refits), s {p0[1]:+.3f} +- {ss:.3f}; chi2 {chi2(p0, L, R):.2f} / {L.size - 2}",
         f"  main path R0 {mR0:+.4f} +- {msR0:.4f}: difference {p0[0] - mR0:+.4f} ({(p0[0] - mR0) / msR0:+.2f} main sigma); error ratio {sR0 / msR0:.2f} -> {'PASS' if ok else 'FAIL'}"]
print("\n".join(lines))
open(os.path.join(K.HERE, "cp1_check.out"), "w").write("\n".join(lines) + "\n")
json.dump(dict(R0=float(p0[0]), sR0=sR0, s=float(p0[1]), ss=ss, L=L.tolist(), R=R.tolist(), main_R0=mR0, main_sR0=msR0, pass_=bool(ok)),
          open(os.path.join(K.HERE, "cp1_check.json"), "w"), indent=1)
