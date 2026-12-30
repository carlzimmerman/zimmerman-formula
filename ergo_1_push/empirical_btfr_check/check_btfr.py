#!/usr/bin/env python3
"""Post-result independent reproduction of the ERGO1 SPARC kernel comparison.

This is not a blind lane: the first lane's results were read before this check was
written. It independently parses the source tables, recomputes chi-square at the
reported parameters, and refits with differential evolution instead of L-BFGS-B.
"""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import differential_evolution, minimize

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
SPARC = REPO / "closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc"
PRIOR = json.loads((HERE.parent / "empirical_btfr/results.json").read_text())
KPC = 3.0856775814913673e19


def load_sample():
    meta = {}
    for line in (SPARC / "SPARC_Lelli2016c.mrt").read_text(errors="replace").splitlines():
        t = line.split()
        if len(t) < 19 or t[17] not in {"1", "2", "3"}:
            continue
        try:
            meta[t[0]] = (float(t[5]), int(t[17]))
        except ValueError:
            pass
    rows = []
    names = []
    for name, (inc, q) in sorted(meta.items()):
        f = SPARC / "rotmod" / f"{name}_rotmod.dat"
        if q != 1 or inc < 30 or not f.exists():
            continue
        d = np.loadtxt(f, comments="#", ndmin=2)[:, :6]
        good = np.all(np.isfinite(d), axis=1) & (d[:, 0] > 0) & (d[:, 2] > 0)
        d = d[good]
        if len(d) < 5:
            continue
        names.append(name)
        rows.append(d)
    d = np.vstack(rows)
    return names, d


def predict(d, a0, kernel, ud, ub):
    r = d[:, 0]
    v2 = d[:, 3] * np.abs(d[:, 3]) + ud * d[:, 4] * np.abs(d[:, 4]) + ub * d[:, 5] * np.abs(d[:, 5])
    v2 = np.maximum(v2, 0.0)
    gN = v2 * 1e6 / (r * KPC)
    if kernel == "formB":
        g = 0.5 * (gN + np.sqrt(gN * gN + 4 * a0 * gN))
    else:
        g = np.sqrt(gN * (a0 + gN))
    return np.sqrt(r * KPC * g) / 1000.0


def chi2(d, a0, kernel, x):
    res = d[:, 1] - predict(d, a0, kernel, x[0], x[1])
    sig2 = d[:, 2] ** 2 + 2.0 ** 2
    return float(np.sum(res * res / sig2))


def main():
    names, d = load_sample()
    assert len(names) == 93 and len(d) == 2062, (len(names), len(d))
    out = {"n_galaxies": len(names), "n_rows": len(d), "footings": {}}
    for footing in ("canonical", "alternative"):
        a0 = PRIOR["footings"][footing]["a0"]
        out["footings"][footing] = {}
        for kernel in ("formB", "a0line"):
            reported = PRIOR["footings"][footing]["primary"][kernel]
            x = np.array([reported["upsilon_d"], reported["upsilon_b"]])
            direct = chi2(d, a0, kernel, x)
            de = differential_evolution(
                lambda z: chi2(d, a0, kernel, z), [(0.01, 5.0), (0.01, 5.0)],
                seed=20261230, tol=1e-10, atol=1e-8, polish=True, maxiter=500)
            local = minimize(lambda z: chi2(d, a0, kernel, z), de.x,
                             method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-9,
                                                            "maxiter": 5000})
            out["footings"][footing][kernel] = {
                "reported_chi2": reported["chi2"],
                "reported_parameters": x.tolist(),
                "direct_chi2_at_reported_parameters": direct,
                "direct_minus_reported": direct - reported["chi2"],
                "de_chi2": float(de.fun), "de_parameters": de.x.tolist(),
                "nelder_mead_chi2": float(local.fun),
                "nelder_mead_parameters": local.x.tolist(),
                "de_success": bool(de.success),
            }
            print(footing, kernel,
                  "reported", reported["chi2"],
                  "direct", direct,
                  "DE", de.fun, de.x.tolist())
        f = out["footings"][footing]
        out["footings"][footing]["direct_delta"] = (
            f["a0line"]["direct_chi2_at_reported_parameters"]
            - f["formB"]["direct_chi2_at_reported_parameters"])
        out["footings"][footing]["de_delta"] = f["a0line"]["de_chi2"] - f["formB"]["de_chi2"]
        print(footing, "direct delta", out["footings"][footing]["direct_delta"],
              "DE delta", out["footings"][footing]["de_delta"])
    (HERE / "results.json").write_text(json.dumps(out, indent=2) + "\n")
    ok = all(abs(out["footings"][f][k]["direct_minus_reported"]) < 1e-6
             for f in out["footings"] for k in ("formB", "a0line"))
    ok = ok and all(out["footings"][f][k]["de_success"]
                    for f in out["footings"] for k in ("formB", "a0line"))
    ok = ok and all(out["footings"][f]["de_delta"] > 9 for f in out["footings"])
    print("INDEPENDENT BTFR REPRODUCTION:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())