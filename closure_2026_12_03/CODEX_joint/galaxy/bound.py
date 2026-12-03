"""From repository root run python3 -B closure_2026_12_03/CODEX_joint/galaxy/bound.py.

Emit the KiDS mass bound and the best mass-independent projected gain at
each radius. Optional first argument gives a fresh output filename.
"""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import nnls
from scipy.stats import chi2


ISO = Path("closure_2026_12_03/ISO1_g11a_isolation_selection")
source = ISO / "iso1_g11a.py"
iso = {"__file__": str(source)}
# ISO1 exposes its library before the first run. Exclude SRH1 (the retired
# T1 correction is identically zero for R6cX) and KRR1's legacy run block.
prefix = source.read_text().split("def show(tag, g, GROUPS):")[0]
exec(compile(prefix, str(source), "exec"), iso)
code = iso["SRC_P"]
iso["SRC_P"] = (code[:code.index("# SRH1 prefix")]
                + code[code.index("def T1_extra"):code.index("# ---------------- known answers")])
ns = iso["build"](str(ISO / "iso1_nb_iso.npz"), None)
reference = json.loads((ISO / "iso1_g11a.json").read_text())["regrade"]
idx = ns["ALLIDX"]
rad = ns["RR"][ns["GR_IDX"]]
cov = ns["COV"][np.ix_(idx, idx)]
assert np.allclose(cov, cov.T, atol=1e-10)
data = ns["dvec"][idx]
factor = np.linalg.cholesky(cov)
cut = chi2.ppf(.99, len(idx))
result = dict(threshold=cut, radius_mpc=rad.tolist(), data=data.tolist(), cases={})


def projected_gain(base, extra):
    # Unrestricted least squares offers a lower bound even for positive gains.
    design = np.tile(np.eye(len(rad)), (4, 1)) * base[:, None]
    x = np.linalg.solve(factor, design)
    y = np.linalg.solve(factor, data - extra)
    gain = np.linalg.lstsq(x, y, rcond=None)[0]
    residual = y - x @ gain
    assert np.linalg.norm(x.T @ residual) < 1e-7
    return dict(chi2=residual @ residual, gain=gain.tolist())


for f in ns["FOOTS"]:
    ref = reference["R6cX|" + f]
    assert ref["fav_choice"] == dict(c="top", a="a2", cF=.005, nb_scale=1)
    for corner, mode, env, frac in [("CENTRAL", "central", "a1", .013),
                                    ("FAVOURABLE", "top", "a2", .005)]:
        comps = ns["components"]("B", f, 3, mode, "R6cX")
        model = ns["assemble"](comps, a=env, cF=frac)
        base = np.concatenate([x["base"] for x in comps])[idx]
        extra = model[idx] - base
        grade = ns["grade"](model)
        assert abs(grade["chi2"] - ref[corner]["chi2"]) < 1e-6
        masses, radii = [], []
        for b in ns["BINS"]:
            def total(lg):
                p = iso["node"](f, "c", lg)
                assert int(p["mode"]) in (0, 1)
                assert np.isclose(iso["E"].M3(p, p["xta"] * 2), p["X"], rtol=1e-10)
                radii[-1] = max(radii[-1], ns["r_ta"](f, lg))
                return 10**lg * (1 + p["X"])

            radii.append(0.)
            masses.append(ns["lens_stack"](total, b, .095, ns["FIMF"][mode])[0])
        ceiling = (np.array(masses)[:, None] / (1e12 * np.pi * rad**2)).ravel()
        exterior = (np.array(radii)[:, None] < rad).ravel()
        check = np.max(abs(base[exterior] / ceiling[exterior] - 1))
        assert check < .005
        short = data - extra - ceiling
        # Construct a nonnegative witness. Validity requires only its sign.
        w = nnls(factor.T, np.linalg.solve(factor, short))[0]
        w /= np.linalg.norm(factor.T @ w)
        assert (w >= 0).all() and abs(w @ cov @ w - 1) < 1e-10
        margin = w @ short
        # Independent primal minimisation over all vectors <= ceiling.
        slack = nnls(np.linalg.inv(factor), -np.linalg.solve(factor, short))[0]
        primal = (short + slack) @ np.linalg.solve(cov, short + slack)
        assert margin > 0 and np.isclose(primal, margin**2, rtol=1e-8)
        row = dict(baseline_chi2=grade["chi2"], bound=margin**2, primal=primal,
                   baseline_exterior_max_rel_error=check, mass_msun=masses,
                   max_turnaround_mpc=radii, additional_whitened_norm_min=margin-np.sqrt(cut),
                   min_host_mass_multiplier=1+(margin-np.sqrt(cut))/(w @ ceiling),
                   bound_1pct_larger_host=max(0, margin-.01*(w @ ceiling))**2,
                   host_gain=projected_gain(base, extra),
                   full_gain=projected_gain(base+extra, 0),
                   environment=extra.tolist(), baseline_host=base.tolist(), witness=w.tolist())
        result["cases"][f + "/" + corner] = row
        print(f, corner, row["bound"], row["host_gain"]["chi2"], row["full_gain"]["chi2"], flush=True)

output = json.dumps(result, indent=2, allow_nan=False)
if len(sys.argv) == 1:
    print(output)
else:
    with open(sys.argv[1], "x") as stream:
        print(output, file=stream)
