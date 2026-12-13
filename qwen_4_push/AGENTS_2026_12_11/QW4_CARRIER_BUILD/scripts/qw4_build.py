#!/usr/bin/env python3
"""QW4_CARRIER_BUILD main numerical lane (wave 2026-12-11).

CLOSURE.md section 1 steps 1-2 + the held-equation clause of step 2, per
FROZEN_CRITERIA.md (committed alone first, fc09dd2e05). Twin ansatz amended
before any number was produced (DEPARTURES.md D1): the exact regular family
of the coupled held system is rho = amp * sin(k u)/(k u), k^2 = 4 pi lambda;
the first-draft constant offset violates rho'' + (2/u) rho' + 4 pi lambda rho = 0.

Read-only inputs only: astra_63_push/compensated_results.json, compensated.json,
and the RGK1 node machinery (rgk1_layout_eval.py + rgk1_layout.npz), reused
exactly as astra_63_push/certify.py `static` does.

Units: masses in M_b (baryon) units, radii in r_M = sqrt(G M_b / a0);
u = r/r_M; x = r_ta/r_M. Point-baryon split: apparent T, enclosed source
Y = T^2/(T+u^2), implied carrier C = Y - 1, forward law
T(Y,u) = (Y + sqrt(Y^2 + 4 Y u^2))/2.

Footings are never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10.
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41
and L* FITTED.
"""
import json
import math
import runpy
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent            # .../QW4_CARRIER_BUILD/scripts
LANE = HERE.parent
REPO = HERE.parents[3]                            # scripts -> LANE -> AGENTS -> qwen_4_push -> repo
assert (REPO / "astra_63_push" / "CLOSURE.md").is_file(), "run from inside the repository checkout"

RGK1 = REPO / "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule"
sys.path.insert(0, str(RGK1))                     # read-only import, as certify.py does
rgk = runpy.run_path(str(RGK1 / "rgk1_layout_eval.py"))

RESULTS = REPO / "astra_63_push/compensated_results.json"
COMP = REPO / "astra_63_push/compensated.json"

# ----------------------------------------------------------------------------- frozen thresholds
T_K1 = 1e-3          # deficit reproduction vs CLOSURE stored values (3-decimal quotes)
T_K2 = 1e-12         # split identity
T_K5_C0 = 1e-12      # first-node enclosed carrier (regular core)
T_K5_RHO = -1e-15    # negative-shell floor (float noise only)
T_K5_REINT = 1e-12   # nodal C vs reintegration from cell densities
T_K6 = -1e-9         # endpoint-inequality margin floor
T_K7 = 1e-6          # held-relation normalized residual; grid-convergence guard
T_TWIN = 1e-9        # positive-control twin residual (amended ansatz, midnode sampling)
K9_BISECT_TOL = 1e-9

STORED_DEFICITS = {  # CLOSURE.md section 1, quoted to 3 decimals
    "c|canonical": 22.891, "m|canonical": 22.959, "p|canonical": 22.819,
    "c|alt": 23.042, "m|alt": 23.091, "p|alt": 22.993,
}
VARIANTS = ["c", "m", "p"]
FOOTINGS = ["canonical", "alt"]
SHELL_EDGES_FRAC = [0.12, 0.20, 0.30, 0.42, 0.60, 0.80]

# ----------------------------------------------------------------------------- model primitives
def forward(Y, u):
    """Apparent total mass from enclosed source mass (held point-baryon split)."""
    Y = np.asarray(Y, float)
    u = np.asarray(u, float)
    return 0.5 * (Y + np.sqrt(Y * Y + 4.0 * Y * u * u))


def inverse(T, u):
    """Enclosed source mass from apparent total mass."""
    T = np.asarray(T, float)
    u = np.asarray(u, float)
    return T * T / (T + u * u)


def y_inner(A, x):
    return max(1.0, A * A / (A + 0.64 * x * x))


def rhs_required(y, x):
    return 0.5 * (y + math.sqrt(y * y + 4.0 * y * x * x))


def deficit(A, B, x):
    return rhs_required(y_inner(A, x), x) - B


def carrier_from(T, u):
    return inverse(T, u) - 1.0


# ----------------------------------------------------------------------------- node / fit machinery
def load_inputs():
    return json.loads(RESULTS.read_text()), json.loads(COMP.read_text())


def snap(LMG, ZG, lg, z=0.3):
    return int(np.argmin(np.abs(LMG - lg))), int(np.argmin(np.abs(ZG - z)))


def node_at(d, footing, variant, lg):
    i, j = snap(d["LMG"], d["ZG"], lg)
    p = rgk["node_params"](d, FOOTINGS.index(footing), VARIANTS.index(variant), i, j)
    return p, float(d["LMG"][i])


def compensation_profile(p, w_row, x, u):
    """Added enclosed mass from the compensated table, uniform in volume per band,
    debit EXCLUDED (hypothesis set of certify.py `static`: 'The debit starts at 1')."""
    X = float(p["X"])
    inc = np.asarray(w_row, float) / 10.0 * X          # tenths of X M_b -> X M_b
    edges = np.array(SHELL_EDGES_FRAC) * x
    u = np.asarray(u, float)
    acc = np.zeros_like(u)
    for k in range(len(inc)):
        a3, b3 = edges[k] ** 3, edges[k + 1] ** 3
        frac = np.clip((u ** 3 - a3) / (b3 - a3), 0.0, 1.0)
        acc += inc[k] * frac
    return acc


def dense_grid(x, n=4001):
    feats = np.array(SHELL_EDGES_FRAC + [1.0]) * x
    lin = np.linspace(1e-6 * x, 4.0 * x, n)
    return np.union1d(lin, feats)


def fit_and_repair(p, w_row, x, ug):
    """Fitted apparent profile, implied fitted carrier, and the minimal admissible
    repair C_rep = running maximum of max(C_fit, 0): the least nondecreasing
    majorant keeping C >= 0 that preserves C_fit wherever it attains its running max."""
    T_fit = 1.0 + rgk["M3"](p, ug) + compensation_profile(p, w_row, x, ug)
    C_fit = carrier_from(T_fit, ug)
    C_rep = np.maximum.accumulate(np.maximum(C_fit, 0.0))
    return T_fit, C_fit, C_rep


def cell_densities(C_nodes, ug):
    """Uniform carrier density per cell between knots: rho_i = 3 dC / (4 pi du^3)."""
    return np.diff(C_nodes), 3.0 * np.diff(C_nodes) / (4.0 * math.pi * np.diff(ug ** 3))


def weight_row_index(cuts, lg):
    return min(max(int(np.searchsorted(cuts, lg, side="right") - 1), 0), 3)


# ----------------------------------------------------------------------------- held-equation test
def held_test(rho, ug, C_nodes, baryon=True):
    """phi(u) = -int_u^U Y/v^2 dv solved exactly per cell (Y = (1) + C, gauge
    phi(U)=0), then the affine lock rho = rho0 - lambda (phi - phi0) fitted by
    least squares over ALL cells (zeros included), phi0 = 0, rho0 = rho(U).
    rho is the cell-constant density on [ug_i, ug_{i+1}]; C_nodes are its left
    edge values (reproduced exactly by the cell integration)."""
    U = ug[-1]
    a, b = ug[:-1], ug[1:]
    Ca = C_nodes[:-1]
    contrib = np.empty_like(rho)
    Fmids = np.empty_like(rho)
    for i in range(len(rho)):
        ci, ri = Ca[i], rho[i]
        ai = a[i]
        base = -(1.0 + ci) if baryon else -ci           # F(v) = base/v + ... (exact integral of Y/v^2)
        c2 = (2.0 * math.pi * ri / 3.0)
        c3 = (4.0 * math.pi * ri * ai ** 3 / 3.0)       # slope * a_i^3: LEFT-EDGE RADIUS cubed
        def F(v, base=base, c2=c2, c3=c3):
            return base / v + c2 * v * v + c3 / v
        contrib[i] = F(b[i]) - F(a[i])
        Fmids[i] = F(0.5 * (a[i] + b[i])) - F(a[i])   # int_{a_i}^{mid}, not F(mid)
    G = np.concatenate([[0.0], np.cumsum(contrib)])     # G(node_i) = int_{u0}^{u_i} Y/v^2
    GU = G[-1]
    phi_mid = (G[:-1] + Fmids) - GU                     # phi at cell midpoints; phi(U) = 0
    Amat = np.vstack([np.ones_like(phi_mid), phi_mid]).T
    coef, *_ = np.linalg.lstsq(Amat, rho, rcond=None)
    c0, c1 = float(coef[0]), float(coef[1])
    resid = rho - (c0 + c1 * phi_mid)
    span = float(rho.max() - rho.min())
    norm = float(np.sqrt(np.mean(resid ** 2)) / (span + 1e-12))
    lam = -c1
    # structural kill: widest stretch of (near-)zero density under strictly increasing phi
    zero_mask = rho < 1e-12
    best_w, bi, bj = 0.0, -1, -1
    i = 0
    while i < len(zero_mask):
        if zero_mask[i]:
            j = i
            while j + 1 < len(zero_mask) and zero_mask[j + 1]:
                j += 1
            if float(ug[j + 1] - ug[i]) > best_w:
                best_w, bi, bj = float(ug[j + 1] - ug[i]), i, j
            i = j + 1
        else:
            i += 1
    kill = None
    if bi >= 0:
        seg = slice(bi, bj + 1)
        kill = {"width_u": best_w, "cells": [bi, bj],
                "u_span": [float(ug[bi]), float(ug[bj + 1])],
                "phi_rise": float(phi_mid[seg].max() - phi_mid[seg].min()),
                "rho_max_on_span": float(rho[seg].max()),
                "resid_rms_on_span": float(np.sqrt(np.mean(resid[seg] ** 2)))}
    degenerate = span < 1e-12
    compatible = (not degenerate) and norm <= T_K7 and lam > 0.0
    return {"norm_residual": norm, "lambda_star": lam, "c0": c0, "degenerate": degenerate,
            "phi_strictly_increasing": bool(np.all(np.diff(phi_mid) > 0.0)),
            "compatible": compatible, "structural_kill": kill}


# ----------------------------------------------------------------------------- main
def main():
    out = {"meta": {"script": "scripts/qw4_build.py",
                    "frozen_criteria_commit": "fc09dd2e05",
                    "twin_amendment": "DEPARTURES.md D1: exact regular family rho = amp*sin(k u)/(k u), k^2 = 4 pi lambda; midnode sampling; amended before any number was produced",
                    "compensation_layout": "DEPARTURES.md D2: per-shell increments of compensated.json tenths_of_XMb over shell_edges (the five added shells of certify.py static, 'All five added shells have ended by 0.8'); at 0.8x and x this reproduces the frozen node formula T_fit = 1 + M3 + w_bin_sum*X with sums 1, 1, 1, 0.8 in X units",
                    "machinery_fixes": "DEPARTURES.md D3/D4: held_test Poisson antiderivative repaired before any number was reported (F(v) = base/v + (2 pi rho/3)v^2 + (4 pi rho/3) a_i^3/v with a_i the LEFT-EDGE RADIUS, and the midpoint increment F(mid)-F(a)); the twin's inner node carries its exact enclosed mass so the cumulative starts at the true C(u0)",
                    "units": "masses in M_b (baryon units); radii in r_M = sqrt(G M_b/a0); u = r/r_M; x = r_ta/r_M; deficits in M_b",
                    "footings": "canonical a0 = 9.3603e-11 m/s^2; alt a0 = 1.1312e-10 m/s^2; never pooled",
                    "wave_line": "qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."},
           "checks": {}, "twin": {}, "mutations": {}}
    res, comp = load_inputs()
    cuts = np.array(comp["log10_Mb_edges"])
    w_rows = [np.asarray(r, float) for r in comp["tenths_of_XMb"]]
    with np.load(RGK1 / "rgk1_layout.npz") as d:
        d = {k: d[k] for k in d.files}

        # ---------------------------------------------------------- cell inventory (30)
        cells = []
        for v in VARIANTS:                                   # frozen six @ log10 M_b = 10.75
            for f in FOOTINGS:
                p, lgs = node_at(d, f, v, 10.75)
                cells.append({"key": f"{v}|{f}", "kind": "frozen", "p": p, "x": float(p["xta"]),
                              "w_idx": weight_row_index(cuts, 10.75), "lg": 10.75, "lgs": lgs})
        mids = [0.5 * (cuts[k] + cuts[k + 1]) for k in range(4)]
        for k in range(4):                                   # extension: 4 bins x 3 variants x 2 footings
            for v in VARIANTS:
                for f in FOOTINGS:
                    p, lgs = node_at(d, f, v, mids[k])
                    cells.append({"key": f"{v}|{f}@bin{k}", "kind": "ext", "p": p, "x": float(p["xta"]),
                                  "w_idx": weight_row_index(cuts, mids[k]), "lg": mids[k], "lgs": lgs})
        assert len(cells) == 30

        # ---------------------------------------------------------- K1/K2/K3 frozen six
        frozen = [c for c in cells if c["kind"] == "frozen"]
        k1_rows, k2_err, k3_ok = [], 0.0, True
        for rec in frozen:
            p, x = rec["p"], rec["x"]
            st = res["rows"][rec["key"]]["static"]
            xs = np.array([0.8, 1.0]) * x
            original = 1.0 + rgk["M3"](p, xs)
            total = original + float(np.asarray(w_rows[rec["w_idx"]]).sum()) / 10.0 * float(p["X"])
            carrier = carrier_from(total, xs)
            err = max(abs(float(original[0]) - st["original"][0]), abs(float(original[1]) - st["original"][1]),
                      abs(float(total[0]) - st["T"][0]), abs(float(total[1]) - st["T"][1]),
                      abs(float(carrier[0]) - st["carrier"][0]), abs(float(carrier[1]) - st["carrier"][1]))
            dec = deficit(float(st["T"][0]), float(st["T"][1]), float(st["x_ta"]))
            ok1 = abs(dec - STORED_DEFICITS[rec["key"]]) <= T_K1
            k1_rows.append({"record": rec["key"], "computed_deficit": dec,
                            "stored_deficit": STORED_DEFICITS[rec["key"]],
                            "abs_diff": abs(dec - STORED_DEFICITS[rec["key"]]), "PASS": bool(ok1)})
            k2_err = max(k2_err, err)
            o = st["original"]
            k3_ok &= bool(o[0] >= 48.0 and 0.0 <= o[1] - o[0] <= 6.0 and st["x_ta"] >= 112.0
                          and 114.0 <= st["T"][0] <= 121.0 and 0.0 <= st["T"][1] <= 121.0)
        out["checks"]["K1"] = {"PASS": all(r["PASS"] for r in k1_rows), "threshold": T_K1,
                               "worst_abs_diff": max(r["abs_diff"] for r in k1_rows), "records": k1_rows}
        out["checks"]["K2"] = {"PASS": bool(k2_err <= T_K2), "threshold": T_K2, "worst_node_err": k2_err}
        out["checks"]["K3"] = {"PASS": bool(k3_ok),
                               "note": "original[0]>=48; 0<=orig gap<=6; x_ta>=112; 114<=A<=121; 0<=B<=121"}
        if not (out["checks"]["K1"]["PASS"] and out["checks"]["K2"]["PASS"]):
            print("CONTROL FAILURE: K1/K2 abort; downstream numbers are not reported.")
            (LANE / "QW4_CARRIER_BUILD_results.json").write_text(json.dumps(out, indent=1) + "\n")
            return 2

        # ---------------------------------------------------------- K4 descriptive extension table
        ext_rows = []
        for rec in cells:
            if rec["kind"] != "ext":
                continue
            p, x = rec["p"], rec["x"]
            xs = np.array([0.8, 1.0]) * x
            original = 1.0 + rgk["M3"](p, xs)
            total = original + float(np.asarray(w_rows[rec["w_idx"]]).sum()) / 10.0 * float(p["X"])
            A, B = float(total[0]), float(total[1])
            y = y_inner(A, x)
            ext_rows.append({"cell": rec["key"], "lg_requested": rec["lg"], "lg_snapped": rec["lgs"],
                             "x_ta": x, "X": float(p["X"]), "mode": float(p["mode"]), "A": A, "B": B,
                             "y": y, "R_required": rhs_required(y, x),
                             "deficit_unrepaired": deficit(A, B, x),
                             "box": {"orig0_ge_48": bool(original[0] >= 48.0),
                                     "gap_in_0_6": bool(0.0 <= original[1] - original[0] <= 6.0),
                                     "x_ge_112": bool(x >= 112.0)}})
        unevaluable = [r["cell"] for r in ext_rows if not math.isfinite(r["deficit_unrepaired"])]
        out["checks"]["K4"] = {"PASS": not unevaluable, "unevaluable": unevaluable, "cells": ext_rows,
                               "note": "descriptive; FAIL only if a cell cannot be evaluated"}

        # ---------------------------------------------------------- repairs for all 30 cells
        for rec in cells:
            ug = dense_grid(rec["x"], 4001)
            T_fit, C_fit, C_rep = fit_and_repair(rec["p"], w_rows[rec["w_idx"]], rec["x"], ug)
            dC, rho = cell_densities(C_rep, ug)
            rec.update({"ug": ug, "T_fit": T_fit, "C_fit": C_fit, "C_rep": C_rep, "dC": dC, "rho": rho})

        # ---------------------------------------------------------- profile tables (the delivered artifact)
        prof = {}
        for rec in cells:
            x, ug = rec["x"], rec["ug"]
            pts = np.union1d(np.array(SHELL_EDGES_FRAC + [0.8, 1.0]) * x, [ug[0], ug[-1]])
            idx = np.clip(np.searchsorted(ug, pts), 0, len(ug) - 1)
            rows = []
            for i in idx:
                i = min(int(i), len(rec["rho"]) - 1)
                rows.append({"u": float(ug[i]), "u_over_x": float(ug[i] / x),
                             "T_fit": float(rec["T_fit"][i]), "C_fit": float(rec["C_fit"][i]),
                             "C_rep": float(rec["C_rep"][i]),
                             "rho_cell_inside": float(rec["rho"][max(i - 1, 0)])})
            pos = np.where(rec["rho"] > 0.0)[0]
            prof[rec["key"]] = {"x_ta": x,
                                "C_rep_at_x": float(rec["C_rep"][int(np.argmin(np.abs(ug - x)))]),
                                "C_rep_max": float(rec["C_rep"].max()),
                                "rho_rep_max": float(rec["rho"].max()),
                                "zero_density_cells": int((rec["rho"] == 0.0).sum()),
                                "total_cells": int(len(rec["rho"])),
                                "carrier_support_u_over_x": (float(ug[pos[-1] + 1] / x) if len(pos) else 0.0),
                                "rows": rows}
        out["profiles"] = prof

        # ---------------------------------------------------------- K5 admissibility
        k5_fail = []
        for rec in cells:
            ug, C_rep, rho = rec["ug"], rec["C_rep"], rec["rho"]
            c0 = float(C_rep[0])
            rho_min = float(rho.min())
            reinteg = np.concatenate([[0.0], np.cumsum(rho * (4.0 * math.pi / 3.0) * np.diff(ug ** 3))])
            reinteg_err = float(np.max(np.abs(reinteg - (C_rep - c0))))
            first10_ok = bool(np.all(rho[:10] <= 10.0 * max(float(rho.max()), 1e-300)))
            ok = (c0 <= T_K5_C0) and (rho_min >= T_K5_RHO) and (reinteg_err <= T_K5_REINT)
            rec["k5"] = {"PASS": ok, "C_first_node": c0, "rho_min": rho_min,
                         "reintegration_err": reinteg_err, "first10_density_rule": first10_ok}
            if not ok:
                bad = int(np.argmin(rho)) if rho_min < T_K5_RHO else -1
                k5_fail.append({"cell": rec["key"], "C_first_node": c0, "rho_min": rho_min,
                                "worst_cell_index": bad, "reintegration_err": reinteg_err})
        out["checks"]["K5"] = {"PASS": not k5_fail, "failures": k5_fail,
                               "thresholds": {"C_first_node": T_K5_C0, "rho_floor": T_K5_RHO,
                                              "reintegration": T_K5_REINT},
                               "per_cell": {r["key"]: r["k5"] for r in cells}}

        # ---------------------------------------------------------- K6 endpoint inequality of repair
        k6_rows = []
        for rec in cells:
            ug, C_rep, T_fit, x = rec["ug"], rec["C_rep"], rec["T_fit"], rec["x"]
            i08 = int(np.argmin(np.abs(ug - 0.8 * x)))
            i1 = int(np.argmin(np.abs(ug - x)))
            A_unrep = float(T_fit[i08])                  # holding A fixed (CLOSURE prescription)
            y = y_inner(A_unrep, x)
            Rreq = rhs_required(y, x)
            Cx = float(C_rep[i1])
            Trepaired_x = float(forward(1.0 + Cx, x))
            margin = Trepaired_x - Rreq
            Cfit08 = float(carrier_from(T_fit[i08], ug[i08]))
            Cfitx = float(carrier_from(T_fit[i1], ug[i1]))
            k6_rows.append({"cell": rec["key"], "x": x, "A_unrepaired": A_unrep, "y": y,
                            "R_required": Rreq, "C_rep_at_x": Cx, "T_repaired_at_x": Trepaired_x,
                            "C_fit_at_0.8x": Cfit08, "C_fit_at_x": Cfitx,
                            "fit_carrier_drop": Cfitx - Cfit08,
                            "margin": margin, "saturated": bool(abs(margin) <= 1e-12),
                            "dT_at_0.8x": float(forward(1.0 + C_rep[i08], ug[i08]) - T_fit[i08]),
                            "dT_at_x": Trepaired_x - float(T_fit[i1]),
                            "max_dT": float(np.max(forward(1.0 + C_rep, ug) - T_fit)),
                            "PASS": bool(margin >= T_K6)})
        out["checks"]["K6"] = {"PASS": all(r["PASS"] for r in k6_rows), "threshold": T_K6,
                               "saturated_count": sum(1 for r in k6_rows if r["saturated"]),
                               "cells": k6_rows}

        # ---------------------------------------------------------- S1: literal read of the frozen formula
        # FROZEN_CRITERIA's "T_fit(u) = 1 + M3(node,u) + w_bin_sum * X" read with w_bin_sum as a
        # u-INDEPENDENT addend. Then C_fit(0+) = w_bin_sum * X exactly (T -> 1 + w X, u -> 0), so the
        # running-max repair carries a central point mass and K5's regular-core test fails in every cell.
        # Reported as a documented second reading (DEPARTURES D2); the primary run uses the record's
        # five-shell layout of compensated.json that reproduces the frozen nodes.
        s1_rows = []
        for rec in cells:
            wsum = float(np.asarray(w_rows[rec["w_idx"]]).sum()) / 10.0
            Xv = float(rec["p"]["X"])
            s1_rows.append({"cell": rec["key"], "w_bin_sum_X_units": wsum, "X": Xv,
                            "C_first_node_literal": wsum * Xv,
                            "K5_regular_core": bool(wsum * Xv <= T_K5_C0)})
        out["S1_literal_constant_compensation"] = {
            "reading": "T_fit(u) = 1 + M3(node,u) + w_bin_sum*X with w_bin_sum the row sum, u-independent",
            "consequence": "C_fit(0+) = w_bin_sum*X exactly; K5 regular-core test fails in every cell",
            "verdict_under_literal_reading": "REJECTED at K5 (central point mass, not a regular core)",
            "all_cells_pass": all(r["K5_regular_core"] for r in s1_rows),
            "cells": s1_rows}

        # ---------------------------------------------------------- K7 held test on every repair
        k7_rows = []
        for rec in cells:
            ht = held_test(rec["rho"], rec["ug"], rec["C_rep"], baryon=True)
            ug2 = dense_grid(rec["x"], 8001)
            _, _, Crep2 = fit_and_repair(rec["p"], w_rows[rec["w_idx"]], rec["x"], ug2)
            _, rho2 = cell_densities(Crep2, ug2)
            ht2 = held_test(rho2, ug2, Crep2, baryon=True)
            drift = abs(ht2["norm_residual"] - ht["norm_residual"])
            i_cut = int(np.searchsorted(rec["ug"], rec["x"], side="right"))
            ht_in = held_test(rec["rho"][:i_cut - 1], rec["ug"][:i_cut], rec["C_rep"][:i_cut], baryon=True)
            k7_rows.append({"cell": rec["key"], "normalized_residual": ht["norm_residual"],
                            "lambda_star": ht["lambda_star"], "compatible": ht["compatible"],
                            "degenerate": ht["degenerate"],
                            "phi_strictly_increasing": ht["phi_strictly_increasing"],
                            "structural_kill": ht["structural_kill"],
                            "norm_residual_inner_u_le_x": ht_in["norm_residual"],
                            "lambda_star_inner": ht_in["lambda_star"],
                            "compatible_inner": ht_in["compatible"],
                            "structural_kill_inner": ht_in["structural_kill"],
                            "grid_guard_drift": drift, "grid_guard_PASS": bool(drift <= T_K7),
                            "norm_residual_2x": ht2["norm_residual"]})
        rep_key = "c|canonical"
        rep_ht = next(r for r in k7_rows if r["cell"] == rep_key)
        out["checks"]["K7"] = {"PASS": all(r["compatible"] for r in k7_rows),
                               "representative_cell": rep_key,
                               "representative_compatible": rep_ht["compatible"],
                               "representative_normalized_residual": rep_ht["normalized_residual"],
                               "representative_lambda_star": rep_ht["lambda_star"],
                               "representative_structural_kill": rep_ht["structural_kill"],
                               "threshold": T_K7, "cells": k7_rows}

        # ---------------------------------------------------------- structural note (numeric demo)
        # Point-baryon held class, regular carrier: away from the origin rho = rho0 - lambda phi and
        # (u^2 phi')' = 1 + C give u^2(-rho'/lambda) = u + int_0^u C, hence C = -(2u rho' + u^2 rho'')/lambda - 1;
        # the held ODE 2u rho' + u^2 rho'' = -4 pi lambda u^2 rho then gives C(u) = 4 pi u^2 rho(u) - 1,
        # so C(0+) = -1 M_b: regular core, nonnegative carrier and the held equation are mutually exclusive
        # with a unit point baryon. Demo uses the exact family rho = alpha j0(k u) of the twin below.
        kt_s = math.sqrt(4.0 * math.pi)
        lam_s = kt_s * kt_s / (4.0 * math.pi)
        alpha_s = 0.3
        demo = {}
        for uu in (1e-2, 1e-3, 1e-4):
            demo[f"C_at_{uu:g}"] = 4.0 * math.pi * uu * uu * alpha_s * math.sin(kt_s * uu) / (kt_s * uu) - 1.0
        out["structural_note_point_baryon"] = {
            "identity": "C(u) = 4 pi u^2 rho(u) - 1 for any regular held solution with a unit point baryon",
            "consequence": "C(0+) = -1 M_b < 0: regular core + nonnegative carrier + held equation are mutually exclusive in this class",
            "demo_values": demo,
            "source": "lane derivation from (u^2 phi')' = 1 + C and phi = (rho0 - rho)/lambda; demo on the twin family, k = sqrt(4 pi)"}

        # ---------------------------------------------------------- twin (positive control, amended D1)
        # Frozen numbers: lambda = 1, A = -0.3, U = 0.8, k = sqrt(4 pi lambda) (k U < pi so rho >= 0).
        # Exact regular family rho = alpha j0(k u) with alpha = -A = 0.3; the affine offset rho0 is fixed
        # by the gauge phi(U) = 0 to rho0 = alpha j0(k U). D1: the frozen "rho0 = 1" is inconsistent with
        # that gauge and with the frozen rho = -lam A sin(ku)/(ku); the exact rho0 is reported, not imposed.
        Ut, Nt = 0.8, 40001
        kt = math.sqrt(4.0 * math.pi)                    # lambda = 1
        alpha_t = 0.3
        lam_e = kt * kt / (4.0 * math.pi)                # == 1
        rug = np.linspace(1e-3, Ut, Nt)
        mid = 0.5 * (rug[:-1] + rug[1:])
        j0 = lambda z: np.sin(z) / z
        j0p = lambda z: (np.cos(z) * z - np.sin(z)) / (z * z)
        rho_t = alpha_t * j0(kt * mid)                   # exact regular family, MIDNODE values
        # exact enclosed carrier at the inner grid node: 4 pi alpha (sin(ku0) - k u0 cos(k u0)) / k^3
        Cin0 = 4.0 * math.pi * alpha_t * (math.sin(kt * rug[0]) - kt * rug[0] * math.cos(kt * rug[0])) / kt ** 3
        C_t = np.concatenate([[Cin0], Cin0 + np.cumsum(rho_t * (4.0 * math.pi / 3.0) * np.diff(rug ** 3))])
        ht_t = held_test(rho_t, rug, C_t, baryon=False)
        # analytic potential at the same midpoints, same gauge: phi(u) = -(alpha/lambda)(j0(ku) - j0(kU))
        phi_ex_mid = -(alpha_t / lam_e) * (j0(kt * mid) - j0(kt * Ut))
        # machinery phi at midpoints, recomputed through the same antiderivative (descriptive check)
        a_, b_ = rug[:-1], rug[1:]
        Ca_ = C_t[:-1]
        contrib = np.empty_like(rho_t)
        Fmids = np.empty_like(rho_t)
        for i in range(len(rho_t)):
            ci, ri, ai = Ca_[i], rho_t[i], a_[i]
            base = -ci
            c2 = (2.0 * math.pi * ri / 3.0)
            c3 = (4.0 * math.pi * ri * ai ** 3 / 3.0)
            def F(v, base=base, c2=c2, c3=c3):
                return base / v + c2 * v * v + c3 / v
            contrib[i] = F(b_[i]) - F(a_[i])
            Fmids[i] = F(0.5 * (a_[i] + b_[i])) - F(a_[i])
        G = np.concatenate([[0.0], np.cumsum(contrib)])
        phi_mach_mid = (G[:-1] + Fmids) - G[-1]
        phi_compare_err = float(np.max(np.abs(phi_mach_mid - phi_ex_mid)))
        # convergence report: rerun at half resolution (same exact inner-node mass)
        rug2 = np.linspace(1e-3, Ut, (Nt + 1) // 2)
        mid2 = 0.5 * (rug2[:-1] + rug2[1:])
        rho_t2 = alpha_t * j0(kt * mid2)
        Cin2 = 4.0 * math.pi * alpha_t * (math.sin(kt * rug2[0]) - kt * rug2[0] * math.cos(kt * rug2[0])) / kt ** 3
        C_t2 = np.concatenate([[Cin2], Cin2 + np.cumsum(rho_t2 * (4.0 * math.pi / 3.0) * np.diff(rug2 ** 3))])
        ht_t2 = held_test(rho_t2, rug2, C_t2, baryon=False)
        conv_ratio = ht_t2["norm_residual"] / max(ht_t["norm_residual"], 1e-300)
        twin_ok = bool(ht_t["norm_residual"] <= T_TWIN and ht_t["lambda_star"] > 0.0
                       and abs(ht_t["lambda_star"] - lam_e) <= 1e-6 * lam_e
                       and abs(ht_t["c0"] - alpha_t * j0(kt * Ut)) <= 1e-6 * alpha_t
                       and ht_t["phi_strictly_increasing"] and ht_t["structural_kill"] is None
                       and conv_ratio >= 3.0)
        out["twin"] = {"PASS": twin_ok, "threshold": T_TWIN,
                       "normalized_residual": ht_t["norm_residual"],
                       "normalized_residual_half_res": ht_t2["norm_residual"],
                       "convergence_ratio_expected_4": conv_ratio,
                       "lambda_star": ht_t["lambda_star"], "lambda_exact": lam_e,
                       "rho0_fitted": ht_t["c0"], "rho0_exact": float(alpha_t * j0(kt * Ut)),
                       "phi_mach_vs_analytic_max_err": phi_compare_err,
                       "phi_strictly_increasing": ht_t["phi_strictly_increasing"],
                       "structural_kill": ht_t["structural_kill"],
                       "ansatz": "rho = 0.3 sin(k u)/(k u) on midnodes, k = sqrt(4 pi) (lambda = 1), U = 0.8, "
                                 "baryon-free; exact regular family of rho'' + (2/u) rho' + 4 pi lambda rho = 0; "
                                 "inner node carries its exact enclosed mass",
                       "note": "positive control: machinery must return COMPATIBLE on an exact held solution"}

        # ---------------------------------------------------------- K8 MUTATE planted negative shell
        base = next(r for r in cells if r["key"] == rep_key)
        ug, C_rep = base["ug"], base["C_rep"]
        cand = np.where((ug[:-1] > 0.42 * base["x"]) & (ug[1:] < 0.60 * base["x"]))[0]
        i_plant = int(cand[len(cand) // 2])
        dC_mut = base["dC"].copy()
        dC_mut[i_plant] = -0.05                          # carrier-mass units, between knots
        C_mut = np.concatenate([[C_rep[0]], C_rep[0] + np.cumsum(dC_mut)])
        _, rho_m2 = cell_densities(C_mut, ug)
        rho_min_mut = float(rho_m2.min())
        worst = int(np.argmin(rho_m2))
        out["mutations"]["K8_planted_negative_shell"] = {
            "PASS": bool(rho_min_mut < T_K5_RHO and worst == i_plant),
            "expected": "rejection scan fires at the planted cell",
            "planted_cell_index": i_plant, "planted_increment": -0.05,
            "detected_rho_min": rho_min_mut, "detected_cell_index": worst,
            "threshold": T_K5_RHO,
            "note": "MUTATE twin: must FAIL on content; firing here means the K5 scan bites"}

        # ---------------------------------------------------------- K9 MUTATE planted amplitude
        k9a, k9b = [], []
        for rec in frozen:
            st = res["rows"][rec["key"]]["static"]
            A, B = float(st["T"][0]), float(st["T"][1])
            x, X = rec["x"], float(rec["p"]["X"])
            for mult, name in [(1 / 20, "X/20"), (1 / 10, "X/10"), (1 / 4, "X/4"), (1.0, "X")]:
                m = mult * X
                dec_m = deficit(A + m, B + m, x)
                k9a.append({"record": rec["key"], "amplitude": name, "m": m,
                            "deficit_after": dec_m, "PASS": bool(dec_m > 0.0)})
            y = y_inner(A, x)
            Rreq = rhs_required(y, x)
            lo, hi = 0.0, 2.0 * X
            cure = None
            if (Rreq - B) > 0.0 and (Rreq - (B + hi)) < 0.0:
                for _ in range(200):
                    md = 0.5 * (lo + hi)
                    if Rreq - (B + md) > 0.0:
                        lo = md
                    else:
                        hi = md
                cure = 0.5 * (lo + hi)
            f_end = Rreq - (B + (cure if cure is not None else 0.0))
            k9b.append({"record": rec["key"], "deficit_at_zero": Rreq - B, "cure_amplitude": cure,
                        "final_residual": abs(f_end),
                        "within_2X": bool(cure is not None and 0.0 < cure < 2.0 * X),
                        "PASS": bool(cure is not None and abs(f_end) <= K9_BISECT_TOL
                                     and 0.0 < cure < 2.0 * X)})
        out["mutations"]["K9a_common_amplitude"] = {
            "PASS": all(r["PASS"] for r in k9a), "plantings": k9a,
            "note": "numerical bite of Astra63.all_inner_amplitudes: deficit stays > 0 for common plantings"}
        out["mutations"]["K9b_outer_only_amplitude"] = {
            "PASS": all(r["PASS"] for r in k9b), "bisects": k9b,
            "note": "sign sensitivity of the deficit test; outer-only cure amplitude equals the deficit"}

        # ---------------------------------------------------------- assemble words
        k8_pass = out["mutations"]["K8_planted_negative_shell"]["PASS"]
        k9_pass = out["mutations"]["K9a_common_amplitude"]["PASS"] and out["mutations"]["K9b_outer_only_amplitude"]["PASS"]
        checks_ok = {kk: bool(out["checks"][kk]["PASS"]) for kk in ["K1", "K2", "K3", "K4", "K5", "K6", "K7"]}
        k7_full_ok = checks_ok["K7"] and out["checks"]["K7"]["representative_compatible"] and out["twin"]["PASS"]
        n_pass = sum(checks_ok[kk] for kk in ["K1", "K2", "K3", "K4", "K5", "K6"]) \
            + int(k7_full_ok) + int(k8_pass) + int(k9_pass)
        n_total = 9
        word = "CANDIDATE BUILT" if (n_pass == n_total and out["twin"]["PASS"]) else "REJECTED"
        killer = None
        for kk in ["K1", "K2", "K3", "K4", "K5", "K6", "K7", "K8", "K9"]:
            okk = (k7_full_ok if kk == "K7" else k8_pass if kk == "K8" else k9_pass if kk == "K9"
                   else checks_ok[kk])
            if not okk:
                killer = kk
                break
        out["word"] = word
        out["killer_check"] = killer
        out["n_pass"] = n_pass
        out["n_total"] = n_total
        out["twin_gate"] = out["twin"]["PASS"]
        (LANE / "QW4_CARRIER_BUILD_results.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")

        # console summary
        print(f"K1 deficit reproduction: {'PASS' if out['checks']['K1']['PASS'] else 'FAIL'} "
              f"(worst |diff| {out['checks']['K1']['worst_abs_diff']:.2e} <= {T_K1})")
        for r in k1_rows:
            print(f"   {r['record']:12s} computed {r['computed_deficit']:.6f} vs stored {r['stored_deficit']:.3f}")
        print(f"K2 split identity: {'PASS' if out['checks']['K2']['PASS'] else 'FAIL'} "
              f"(worst node err {out['checks']['K2']['worst_node_err']:.2e} <= {T_K2})")
        print(f"K3 Supply.lean box hypotheses: {'PASS' if out['checks']['K3']['PASS'] else 'FAIL'}")
        print(f"K4 extension table ({len(ext_rows)} cells): {'PASS' if out['checks']['K4']['PASS'] else 'FAIL'}")
        for c in ext_rows[:6] + ext_rows[-3:]:
            print(f"   {c['cell']:20s} lg {c['lg_requested']:.4f}->{c['lg_snapped']:.2f} x {c['x_ta']:8.3f} "
                  f"A {c['A']:9.4f} B {c['B']:9.4f} deficit {c['deficit_unrepaired']:8.4f} box {c['box']}")
        print(f"K5 admissibility (30 cells): {'PASS' if out['checks']['K5']['PASS'] else 'FAIL'} failures={k5_fail}")
        print(f"K6 endpoint inequality of repair (30 cells): {'PASS' if out['checks']['K6']['PASS'] else 'FAIL'} "
              f"saturated {out['checks']['K6']['saturated_count']}/30")
        for r in k6_rows[:6] + k6_rows[-3:]:
            print(f"   {r['cell']:20s} margin {r['margin']:+.3e} sat={r['saturated']} "
                  f"Cfit(0.8x) {r['C_fit_at_0.8x']:+.6f} Cfit(x) {r['C_fit_at_x']:+.6f} "
                  f"drop {r['fit_carrier_drop']:+.6f} "
                  f"dT(0.8x) {r['dT_at_0.8x']:+.4f} dT(x) {r['dT_at_x']:+.4f} maxdT {r['max_dT']:+.4f}")
        s1_bad = [r for r in s1_rows if not r["K5_regular_core"]]
        print(f"S1 literal constant compensation (DEPARTURES D2): K5 regular-core fails in "
              f"{len(s1_bad)}/{len(s1_rows)} cells; C(first node) = w_bin_sum*X = "
              f"{s1_bad[0]['C_first_node_literal']:.6f} (canonical first cell) vs threshold 1e-12")
        print(f"K7 held test (30 cells): {'PASS' if out['checks']['K7']['PASS'] else 'FAIL'}; "
              f"representative {rep_key} compatible={rep_ht['compatible']} "
              f"norm_resid={rep_ht['normalized_residual']:.3e} lambda*={rep_ht['lambda_star']:.3e}")
        print(f"   restricted to u <= x: norm_resid={rep_ht['norm_residual_inner_u_le_x']:.3e} "
              f"lambda*={rep_ht['lambda_star_inner']:.3e} compatible={rep_ht['compatible_inner']}")
        sk = rep_ht["structural_kill"]
        if sk:
            print(f"   structural kill: zero-density stretch width {sk['width_u']:.3f} "
                  f"(u {sk['u_span'][0]:.3f}..{sk['u_span'][1]:.3f}), phi rise {sk['phi_rise']:.4f}, "
                  f"rho_max {sk['rho_max_on_span']:.2e}, resid_rms {sk['resid_rms_on_span']:.3e}")
        guards = [r["grid_guard_PASS"] for r in k7_rows]
        print(f"   grid-convergence guard: {sum(guards)}/{len(guards)} pass (drift <= {T_K7}); "
              f"worst drift {max(r['grid_guard_drift'] for r in k7_rows):.3e}")
        sn = out["structural_note_point_baryon"]["demo_values"]
        print(f"STRUCTURAL NOTE: point-baryon held solutions force C(0+) = -1; demo "
              f"C(1e-2)={sn['C_at_0.01']:.6f} C(1e-3)={sn['C_at_0.001']:.6f} C(1e-4)={sn['C_at_0.0001']:.6f}")
        print(f"TWIN: {'PASS' if out['twin']['PASS'] else 'FAIL'} "
              f"norm_resid={out['twin']['normalized_residual']:.3e} (half-res {out['twin']['normalized_residual_half_res']:.3e}, "
              f"ratio {out['twin']['convergence_ratio_expected_4']:.2f}) "
              f"lambda*={out['twin']['lambda_star']:.9f} vs exact {out['twin']['lambda_exact']:.9f} "
              f"rho0={out['twin']['rho0_fitted']:.6f} vs exact {out['twin']['rho0_exact']:.6f} "
              f"phi_err={out['twin']['phi_mach_vs_analytic_max_err']:.2e}")
        k8 = out["mutations"]["K8_planted_negative_shell"]
        print(f"K8 planted negative shell: {'CAUGHT' if k8['PASS'] else 'MISSED'} at cell "
              f"{k8['detected_cell_index']} (planted {k8['planted_cell_index']}), "
              f"rho_min {k8['detected_rho_min']:.3e}")
        print(f"K9a common-amplitude bite: {'PASS' if out['mutations']['K9a_common_amplitude']['PASS'] else 'FAIL'}")
        for r in k9a[:4]:
            print(f"   {r['record']:12s} m={r['amplitude']:5s} deficit {r['deficit_after']:.6f}")
        print(f"K9b outer-only cure bisection: {'PASS' if out['mutations']['K9b_outer_only_amplitude']['PASS'] else 'FAIL'}")
        for r in k9b[:3]:
            print(f"   {r['record']:12s} deficit0 {r['deficit_at_zero']:.6f} cure {r['cure_amplitude']:.9f} "
                  f"residual {r['final_residual']:.2e}")
        pr = out["profiles"][rep_key]
        print(f"PROFILE {rep_key}: x_ta={pr['x_ta']:.4f} C_rep(x)={pr['C_rep_at_x']:.6f} "
              f"C_rep_max={pr['C_rep_max']:.6f} rho_max={pr['rho_rep_max']:.3e} "
              f"zero-density cells {pr['zero_density_cells']}/{pr['total_cells']} "
              f"carrier support u <= {pr['carrier_support_u_over_x']:.4f} x")
        for row in pr["rows"]:
            print(f"   u/x {row['u_over_x']:8.4f} u {row['u']:10.3f} T_fit {row['T_fit']:11.4f} "
                  f"C_fit {row['C_fit']:+.6f} C_rep {row['C_rep']:+.6f} rho_in {row['rho_cell_inside']:+.3e}")
        print(f"WORD: {word}" + (f" (first killer: {killer})" if killer else ""))
        print(f"QW4_CARRIER_BUILD COMPLETE: {n_pass}/{n_total} checks PASS")
        print("qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
              "adopts nothing; changes no gate word.")
        return 0


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    sys.exit(main())