#!/usr/bin/env python3
"""w1/d10 exploratory (3 dwarfs ONLY): trait menu, 2-number power-law fits.

No out-of-sample row is touched here.  This scan is what fixes the menu that
FROZEN_CRITERIA.md will freeze; the grade is a separate, later program.
"""
import os, sys, math, json
import numpy as np

EVP1 = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..",
                                    "closure_2026_12_28", "EVP1_every_part_at_once"))
sys.path.insert(0, EVP1)
import evp1_lib as E

GK = E.GK
TARGETS = dict(NGC3741=(15.7, 10.0, 24.0), DDO154=(6.3, 4.3, 9.2), AGC114905=(0.4, 0.0, 1.6))


def dwarfs(foot):
    """(Mb, s, R) at the row-1b last measured point, from EVP1's own catalogue."""
    out = {}
    for name in ("NGC3741", "DDO154"):
        j = list(E.NB).index(name)
        i = E.LB[j]
        out[name] = dict(Mb=float(E.S_["Mb"][i, E.K5]), s=float(E.SSH[i, E.K5]),
                         R=float(E.S_["R"][i]), V=float(E.L.GALS[j]["Vobs"][-1]))
    A = E.AGC
    out["AGC114905"] = dict(Mb=float(A["M"]), s=float(A["s"]), R=float(A["r"]), V=None)
    return out


def traits(d, a0):
    Mb, s, R = d["Mb"], d["s"], d["R"]
    gb = GK * Mb / R ** 2
    return dict(
        C=gb / a0,
        Sigma=Mb / (math.pi * R ** 2),
        t_dyn=R ** 1.5 / math.sqrt(GK * Mb),
        Mb=Mb,
        s=s,
        one_minus_s=1 - s,
        Mb_over_R=Mb / R,
        Sigma_g=(1 - s) * Mb / (math.pi * R ** 2),
        Sigma_s=s * Mb / (math.pi * R ** 2),
        Mg=(1 - s) * Mb,
        Ms=s * Mb,
        inv_sqrt_C=math.sqrt(a0 / gb),
        sqrt_C=math.sqrt(gb / a0),
        C_over_s=(gb / a0) / s,
        C_times_fg=(gb / a0) * (1 - s),
        Mg_over_R2=(1 - s) * Mb / R ** 2,
        Ms_over_R2=s * Mb / R ** 2,
    )


def fit3(x, y):
    """two numbers: X0 = X at the NGC 3741 trait value, and exponent p."""
    lx = np.log(x / x[0]); ly = np.log(y)
    A = np.vstack([np.ones(3), lx]).T
    c = np.linalg.lstsq(A, ly, rcond=None)[0]
    X0, p = math.exp(c[0]), float(c[1])
    pred = X0 * np.exp(p * lx)
    return X0, p, pred


for foot in ("canonical", "alt"):
    a0 = E.AK[foot]
    dd = dwarfs(foot)
    names = list(TARGETS)
    print("=" * 90)
    print(foot, "  a0 =", round(a0, 3))
    for n in names:
        d = dd[n]
        print(f"  {n:10s} Mb={d['Mb']:.4e} s={d['s']:.5f} R={d['R']:.3f} "
              f"V={d['V'] if d['V'] else float('nan'):.2f}")
    tt = {n: traits(dd[n], a0) for n in names}
    y = np.array([TARGETS[n][0] for n in names])
    rows = []
    for key in tt[names[0]]:
        x = np.array([tt[n][key] for n in names], float)
        if not np.all(np.isfinite(x)) or np.any(x <= 0) or np.allclose(x, x[0]):
            continue
        X0, p, pred = fit3(x, y)
        inside = all(TARGETS[n][1] <= pred[i] <= TARGETS[n][2] for i, n in enumerate(names))
        rel = [pred[i] / y[i] - 1 for i in range(3)]
        worst = max(abs(r) for r in rel)
        rows.append((worst, key, X0, p, pred, inside))
        print(f"  {key:12s} X0={X0:10.3f} p={p:+7.3f} pred={np.round(pred,3)} "
              f"rel={np.round(rel,3)} inside={inside}")
    rows.sort()
    print("  --- ranked by worst |rel resid| ---")
    for w, k, X0, p, pred, ins in rows:
        print(f"    {k:12s} worst={w:.4f} inside_all3={ins} X0={X0:.4f} p={p:+.4f}")
