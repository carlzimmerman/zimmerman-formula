#!/usr/bin/env python3
"""ERGO1 E1: exact form-B vs a0-line BTFR kernel comparison on local SPARC data.

Frozen specification: see FROZEN.md in this directory.
No network, no edits outside this directory, no commit.
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
SPARC_DIR = REPO / "closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc"
ROTMOD_DIR = SPARC_DIR / "rotmod"
MRT_FILE = SPARC_DIR / "SPARC_Lelli2016c.mrt"

G = 6.67430e-11
KPC = 3.0856775814913673e19
A0_CANON = 9.3603e-11
A0_ALT = 1.1312e-10
FOOTINGS = [("canonical", A0_CANON), ("alternative", A0_ALT)]

UP_BOUNDS = [(0.01, 5.0), (0.01, 5.0)]
PRIOR_MU = (0.5, 0.7)
PRIOR_SIG = (0.1, 0.1)
FLOOR = 2.0
HIGH_ACCEL_THRESHOLD = 1.0  # g_obs >= a0

START_GRID_1D = np.array([0.1, 0.3, 0.5, 0.7, 1.0, 1.5, 2.5, 4.0])


def kernel_g(gN, a0, name):
    if name == "formB":
        return 0.5 * (gN + np.sqrt(gN * gN + 4.0 * a0 * gN))
    if name == "a0line":
        return np.sqrt(gN * (a0 + gN))
    raise ValueError(name)


def kernel_dg_dgN(gN, a0, name, g):
    if name == "formB":
        return 0.5 * (1.0 + (gN + 2.0 * a0) / np.sqrt(gN * gN + 4.0 * a0 * gN))
    if name == "a0line":
        return (a0 + 2.0 * gN) / (2.0 * g)
    raise ValueError(name)


# --------------------------------------------------------------------------- data
def parse_metadata(path):
    meta = {}
    with open(path, "r", errors="replace") as fh:
        for ln in fh:
            tok = ln.split()
            if len(tok) < 19:
                continue
            if tok[17] not in ("1", "2", "3"):
                continue
            try:
                inc = float(tok[5])
                q = int(tok[17])
                dist = float(tok[2])
            except ValueError:
                continue
            meta[tok[0]] = {"Inc": inc, "Q": q, "D_Mpc": dist}
    return meta


def load_galaxies(meta):
    gals = []
    for name, m in sorted(meta.items()):
        f = ROTMOD_DIR / f"{name}_rotmod.dat"
        if not f.exists():
            continue
        try:
            d = np.loadtxt(f, comments="#")
        except Exception:
            continue
        if d.ndim == 1:
            d = d[None, :]
        if d.shape[1] < 8:
            continue
        d = d[:, :8]
        good = (
            np.all(np.isfinite(d[:, :6]), axis=1)
            & (d[:, 0] > 0.0)
            & (d[:, 2] > 0.0)
        )
        d = d[good]
        if len(d) == 0:
            continue
        gals.append(
            {
                "name": name,
                "meta": m,
                "r_kpc": d[:, 0].astype(float),
                "vobs": d[:, 1].astype(float),
                "errv": d[:, 2].astype(float),
                "vgas": d[:, 3].astype(float),
                "vdisk": d[:, 4].astype(float),
                "vbul": d[:, 5].astype(float),
            }
        )
    return gals


def prep_arrays(gals, floor, a0):
    """Concatenate rows into flat arrays; keep galaxy ids for per-galaxy fits."""
    r, vo, sg, vg, vd, vb, gid = [], [], [], [], [], [], []
    for i, g in enumerate(gals):
        r.append(g["r_kpc"])
        vo.append(g["vobs"])
        e = g["errv"]
        sg.append(e * e + floor * floor)
        vg.append(g["vgas"] * np.abs(g["vgas"]))
        vd.append(g["vdisk"] * np.abs(g["vdisk"]))
        vb.append(g["vbul"] * np.abs(g["vbul"]))
        gid.append(np.full(len(g["r_kpc"]), i, dtype=int))
    out = {
        "r_kpc": np.concatenate(r),
        "vobs": np.concatenate(vo),
        "sig2": np.concatenate(sg),
        "v2gas": np.concatenate(vg),
        "v2disk": np.concatenate(vd),
        "v2bul": np.concatenate(vb),
        "gid": np.concatenate(gid),
    }
    out["gobs"] = (out["vobs"] * 1000.0) ** 2 / (out["r_kpc"] * KPC)
    return out


# ----------------------------------------------------------------------- chi2
def model_predict(a, ud, ub, a0, kernel_name):
    """Return Vpred [km/s] and partial derivatives wrt ud, ub."""
    v2 = a["v2gas"] + ud * a["v2disk"] + ub * a["v2bul"]
    # frozen clamp rule
    v2c = np.maximum(v2, 0.0)
    gN = v2c * 1e6 / (a["r_kpc"] * KPC)
    g = kernel_g(gN, a0, kernel_name)
    rm = a["r_kpc"] * KPC
    vpred = np.sqrt(rm * g) / 1000.0
    # derivative of vpred wrt g
    # vpred = sqrt(rm*g)/1000 ; dvpred/dg = rm/(2*1000*sqrt(rm*g)) = sqrt(rm)/(2*1000*sqrt(g))
    # avoid division by zero
    small = vpred <= 0.0
    dv_dg = np.zeros_like(vpred)
    nz = ~small
    if np.any(nz):
        dv_dg[nz] = rm[nz] / (2.0 * 1000.0 * np.sqrt(rm[nz] * g[nz]))
    dg_dgN = np.zeros_like(g)
    gN_pos = gN > 0.0
    if np.any(gN_pos):
        dg_dgN[gN_pos] = kernel_dg_dgN(
            gN[gN_pos], a0, kernel_name, g[gN_pos]
        )
    # dgN/dv2 = 1e6/(r*KPC), and clamp derivative is zero where v2<=0
    active = v2 > 0.0
    dgN_dv2 = np.where(active, 1e6 / (a["r_kpc"] * KPC), 0.0)
    common = dv_dg * dg_dgN * dgN_dv2
    dv_dud = common * a["v2disk"]
    dv_dub = common * a["v2bul"]
    return vpred, dv_dud, dv_dub


def chi2_only(x, a, a0, kernel_name, prior_sig=None):
    ud, ub = x
    vpred, _, _ = model_predict(a, ud, ub, a0, kernel_name)
    res = a["vobs"] - vpred
    c = float(np.sum(res * res / a["sig2"]))
    if prior_sig is not None:
        c += ((ud - PRIOR_MU[0]) / prior_sig[0]) ** 2
        c += ((ub - PRIOR_MU[1]) / prior_sig[1]) ** 2
    return c


def chi2_grad(x, a, a0, kernel_name, prior_sig=None):
    ud, ub = x
    vpred, du, dv = model_predict(a, ud, ub, a0, kernel_name)
    res = vpred - a["vobs"]
    w = 2.0 * res / a["sig2"]
    c = float(np.sum(res * res / a["sig2"]))
    gu = float(np.sum(w * du))
    gv = float(np.sum(w * dv))
    if prior_sig is not None:
        ru = (ud - PRIOR_MU[0]) / prior_sig[0] ** 2
        rv = (ub - PRIOR_MU[1]) / prior_sig[1] ** 2
        c += ((ud - PRIOR_MU[0]) / prior_sig[0]) ** 2
        c += ((ub - PRIOR_MU[1]) / prior_sig[1]) ** 2
        gu += 2.0 * ru
        gv += 2.0 * rv
    return c, np.array([gu, gv])


def chi2_grad_only(x, a, a0, kernel_name, prior_sig=None):
    return chi2_grad(x, a, a0, kernel_name, prior_sig)[1]


def fit_model(a, a0, kernel_name, prior_sig=None, convergence=True, label=""):
    """Deterministic 64-start L-BFGS-B + frozen convergence checks."""
    starts = np.array(
        [(u, v) for u in START_GRID_1D for v in START_GRID_1D], dtype=float
    )
    best = None
    best_succ = None
    n_success = 0
    for s in starts:
        r = minimize(
            chi2_only,
            s,
            args=(a, a0, kernel_name, prior_sig),
            jac=chi2_grad_only,
            method="L-BFGS-B",
            bounds=UP_BOUNDS,
            options={"ftol": 1e-14, "gtol": 1e-10, "maxiter": 2000},
        )
        if r.success:
            n_success += 1
            if best_succ is None or r.fun < best_succ.fun:
                best_succ = r
        if best is None or r.fun < best.fun:
            best = r
    if best_succ is not None and best_succ.fun <= best.fun + 1e-8:
        opt = best_succ
    else:
        opt = best
    # tighter rerun from best
    r2 = minimize(
        chi2_only,
        opt.x,
        args=(a, a0, kernel_name, prior_sig),
        jac=chi2_grad_only,
        method="L-BFGS-B",
        bounds=UP_BOUNDS,
        options={"ftol": 1e-15, "gtol": 1e-12, "maxiter": 5000},
    )
    dchi2_tight = abs(r2.fun - opt.fun)
    dx_tight = float(np.max(np.abs(r2.x - opt.x)))
    if r2.fun < opt.fun - 1e-12 or (not opt.success and r2.success):
        opt = r2
    c, grad = chi2_grad(opt.x, a, a0, kernel_name, prior_sig)
    # scaled projected gradient at optimum (outward components at active bounds -> 0)
    pg = grad.copy()
    for i in range(2):
        lo, hi = UP_BOUNDS[i]
        if opt.x[i] <= lo + 1e-10 and pg[i] > 0.0:
            pg[i] = 0.0
        if opt.x[i] >= hi - 1e-10 and pg[i] < 0.0:
            pg[i] = 0.0
    scale = np.array(
        [max(abs(opt.x[i]), 1e-2) for i in range(2)], dtype=float
    )
    scaled_grad = float(np.max(np.abs(pg) * scale) / max(c, 1.0))
    # dense 81x81 grid check
    grid_min = None
    if convergence:
        g1 = np.linspace(UP_BOUNDS[0][0], UP_BOUNDS[0][1], 81)
        grid_min = float("inf")
        for ud in g1:
            ub_grid = g1
            v2 = (
                a["v2gas"][None, :]
                + ud * a["v2disk"][None, :]
                + ub_grid[:, None] * a["v2bul"][None, :]
            )
            v2 = np.maximum(v2, 0.0)
            gN = v2 * 1e6 / (a["r_kpc"][None, :] * KPC)
            g = kernel_g(gN, a0, kernel_name)
            vpred = np.sqrt(a["r_kpc"][None, :] * KPC * g) / 1000.0
            res = a["vobs"][None, :] - vpred
            cg = np.sum(res * res / a["sig2"][None, :], axis=1)
            if prior_sig is not None:
                cg = cg + ((ud - PRIOR_MU[0]) / prior_sig[0]) ** 2
                cg = cg + ((ub_grid - PRIOR_MU[1]) / prior_sig[1]) ** 2
            grid_min = min(grid_min, float(np.min(cg)))
    grid_gap = None if grid_min is None else float(grid_min - opt.fun)
    # convergence checks
    checks = {
        "optimizer_success": bool(opt.success),
        "tighter_delta_chi2": float(dchi2_tight),
        "tighter_delta_param": float(dx_tight),
        "scaled_grad": scaled_grad,
        "grid_gap": grid_gap,
        "multistart_successes": int(n_success),
    }
    failed = []
    if not opt.success:
        failed.append("optimizer_success")
    if dchi2_tight >= 1e-8:
        failed.append(f"tighter_delta_chi2={dchi2_tight:.3e}")
    if dx_tight >= 1e-6:
        failed.append(f"tighter_delta_param={dx_tight:.3e}")
    if scaled_grad >= 1e-6:
        failed.append(f"scaled_grad={scaled_grad:.3e}")
    if grid_min is not None and grid_min < opt.fun - 1e-6:
        failed.append(f"grid_lower_by={opt.fun - grid_min:.3e}")
    hit_d = bool(
        min(abs(opt.x[0] - UP_BOUNDS[0][0]), abs(opt.x[0] - UP_BOUNDS[0][1]))
        <= 1e-6
    )
    hit_b = bool(
        min(abs(opt.x[1] - UP_BOUNDS[1][0]), abs(opt.x[1] - UP_BOUNDS[1][1]))
        <= 1e-6
    )
    out = {
        "model": kernel_name,
        "chi2": float(opt.fun),
        "upsilon_d": float(opt.x[0]),
        "upsilon_b": float(opt.x[1]),
        "boundary_hit_d": hit_d,
        "boundary_hit_b": hit_b,
        "convergence": checks,
        "convergence_ok": len(failed) == 0,
        "convergence_failures": failed,
        "label": label,
    }
    if failed:
        raise RuntimeError(f"Convergence check failed for {label}: {failed}")
    return out


# --------------------------------------------------------------- solver check
def verify_solvers():
    rng = np.random.default_rng(20261230)
    y = 10.0 ** rng.uniform(-6.0, 6.0, size=10000)
    res = {}
    for fname, a0 in FOOTINGS:
        gN = y * a0
        gB = kernel_g(gN, a0, "formB")
        # direct quadratic residual g^2 - gN*g - a0*gN = 0
        q = gB * gB - gN * gB - a0 * gN
        scale = np.abs(gB * gB) + np.abs(gN * gB) + a0 * gN
        relB = float(np.max(np.abs(q) / scale))
        # exact v^4 identity at arbitrary r (take r=10 kpc)
        rr = 10.0 * KPC
        M = gN * rr * rr / G
        v2 = rr * gB
        lhs = (v2 * v2) / (G * M * a0) if np.all(M > 0) else np.nan
        rhs = 1.0 + gB / a0
        relv4 = float(np.max(np.abs(lhs - rhs) / rhs))
        gL = kernel_g(gN, a0, "a0line")
        qL = gL * gL - gN * (a0 + gN)
        scaleL = np.abs(gL * gL) + np.abs(gN * (a0 + gN))
        relL = float(np.max(np.abs(qL) / scaleL))
        lhsL = (v2 * v2) / (G * M * a0)  # v2 recompute for a0line
        v2L = rr * gL
        lhsL = (v2L * v2L) / (G * M * a0)
        rhsL = 1.0 + gN / a0
        relv4L = float(np.max(np.abs(lhsL - rhsL) / rhsL))
        res[fname] = {
            "n_random_points": int(len(y)),
            "y_range": [float(y.min()), float(y.max())],
            "formB_max_rel_quadratic_residual": relB,
            "formB_max_rel_v4_identity_error": relv4,
            "a0line_max_rel_quadratic_residual": relL,
            "a0line_max_rel_v4_identity_error": relv4L,
        }
        if max(relB, relL, relv4, relv4L) > 1e-10:
            raise RuntimeError(f"Solver verification failed on {fname}: {res[fname]}")
        # known-answer table from FALSIFIERS.md
        known_y = np.array([0.01, 0.1, 1.0, 10.0])
        known_exp = np.array(
            [1.105124921972504, 1.3701562118716424, 2.618033988749895, 11.916079783099616]
        )
        got = 1.0 + kernel_g(known_y * a0, a0, "formB") / a0  # v^4/(GMa0) = 1 + g/a0
        err = float(np.max(np.abs(got - known_exp)))
        res[fname]["known_answer_max_abs_err"] = err
        if err > 1e-12:
            raise RuntimeError(f"Known-answer check failed on {fname}: {err}")
    return res


# ------------------------------------------------------------------- reporting
def verdict_for(delta):
    if delta > 9.0:
        return {"gate": "PASS", "reading": "FORM_B_FAVOURED"}
    if delta < -9.0:
        return {"gate": "FAIL", "reading": "A0LINE_FAVOURED"}
    return {"gate": "NOT_SEPARATED", "reading": "NOT_SEPARATED"}


def delta_entry(a0line, formB):
    d = float(a0line["chi2"] - formB["chi2"])
    return {
        "chi2_a0line": a0line["chi2"],
        "chi2_formB": formB["chi2"],
        "delta": d,
        "verdict": verdict_for(d),
        "formB": formB,
        "a0line": a0line,
    }


def fit_pair_global(a, a0, floor, tag, n_rows, n_gals):
    out = {}
    for name in ("formB", "a0line"):
        r = fit_model(a, a0, name, prior_sig=None, convergence=True, label=tag)
        r["n_rows"] = int(n_rows)
        r["n_galaxies"] = int(n_gals)
        r["dof"] = int(n_rows - 2)
        r["error_floor_kms"] = floor
        out[name] = r
    return out


def fit_per_galaxy(gals, a0, floor, tag):
    totals = {"formB": 0.0, "a0line": 0.0}
    n_rows_total = 0
    per_gal_max = {"tighter_delta_chi2": 0.0, "tighter_delta_param": 0.0, "grid_gap_abs": 0.0}
    boundary = {"formB": [0, 0], "a0line": [0, 0]}
    up_d_values = {"formB": [], "a0line": []}
    up_b_values = {"formB": [], "a0line": []}
    for gi, g in enumerate(gals):
        a = {
            "r_kpc": g["r_kpc"],
            "vobs": g["vobs"],
            "sig2": g["errv"] ** 2 + floor * floor,
            "v2gas": g["vgas"] * np.abs(g["vgas"]),
            "v2disk": g["vdisk"] * np.abs(g["vdisk"]),
            "v2bul": g["vbul"] * np.abs(g["vbul"]),
        }
        n_rows_total += len(g["r_kpc"])
        for name in ("formB", "a0line"):
            r = fit_model(
                a, a0, name, prior_sig=PRIOR_SIG, convergence=True,
                label=f"{tag}:{name}:{g['name']}",
            )
            totals[name] += r["chi2"]
            up_d_values[name].append(r["upsilon_d"])
            up_b_values[name].append(r["upsilon_b"])
            boundary[name][0] += int(r["boundary_hit_d"])
            boundary[name][1] += int(r["boundary_hit_b"])
            per_gal_max["tighter_delta_chi2"] = max(
                per_gal_max["tighter_delta_chi2"], r["convergence"]["tighter_delta_chi2"]
            )
            per_gal_max["tighter_delta_param"] = max(
                per_gal_max["tighter_delta_param"],
                r["convergence"]["tighter_delta_param"],
            )
            per_gal_max["grid_gap_abs"] = max(
                per_gal_max["grid_gap_abs"], abs(r["convergence"]["grid_gap"])
            )
    out = {}
    for name in ("formB", "a0line"):
        out[name] = {
            "model": name,
            "chi2": float(totals[name]),
            "n_rows": int(n_rows_total),
            "n_galaxies": int(len(gals)),
            "dof": int(n_rows_total - 2 * len(gals)),
            "error_floor_kms": floor,
            "prior": {"upsilon_d": [PRIOR_MU[0], PRIOR_SIG[0]], "upsilon_b": [PRIOR_MU[1], PRIOR_SIG[1]]},
            "upsilon_d_median": float(np.median(up_d_values[name])),
            "upsilon_b_median": float(np.median(up_b_values[name])),
            "boundary_hits": {"d": int(boundary[name][0]), "b": int(boundary[name][1])},
            "convergence": {
                "all_ok": True,
                "max_tighter_delta_chi2": float(per_gal_max["tighter_delta_chi2"]),
                "max_tighter_delta_param": float(per_gal_max["tighter_delta_param"]),
                "max_abs_grid_gap": float(per_gal_max["grid_gap_abs"]),
            },
        }
    return out


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    t0 = time.time()
    meta = parse_metadata(MRT_FILE)
    gals_all = load_galaxies(meta)
    primary = [
        g for g in gals_all
        if g["meta"]["Q"] == 1
        and g["meta"]["Inc"] >= 30.0
        and len(g["r_kpc"]) >= 5
    ]
    n_gal = len(primary)
    n_rows = sum(len(g["r_kpc"]) for g in primary)
    solver = verify_solvers()

    rotmod_files = sorted(ROTMOD_DIR.glob("*_rotmod.dat"))
    hashes = {
        "metadata_sha256": sha256(MRT_FILE),
        "metadata_bytes": MRT_FILE.stat().st_size,
        "rotmod_count": len(rotmod_files),
        "rotmod_hashes_sha256_of_sorted_lines": hashlib.sha256(
            "\n".join(f"{p.name}:{sha256(p)}" for p in rotmod_files).encode()
        ).hexdigest(),
    }

    results = {
        "lane": "ergo_1_push/empirical_btfr",
        "frozen_spec": "FROZEN.md",
        "constants": {
            "G": G, "kpc_m": KPC,
            "a0_canonical": A0_CANON, "a0_alternative": A0_ALT,
            "error_floor_kms_primary": FLOOR,
            "upsilon_bounds": UP_BOUNDS,
            "high_accel_gobs_threshold_in_a0": HIGH_ACCEL_THRESHOLD,
        },
        "inputs": {
            "rotmod_dir": str(ROTMOD_DIR),
            "metadata_file": str(MRT_FILE),
            **hashes,
        },
        "sample": {
            "n_galaxies_metadata": len(meta),
            "n_galaxies_rotmod_loaded": len(gals_all),
            "primary_cuts": {"Q": 1, "Inc_min_deg": 30.0, "min_points_per_galaxy": 5},
            "primary_n_galaxies": int(n_gal),
            "primary_n_rows": int(n_rows),
            "primary_galaxy_names": [g["name"] for g in primary],
        },
        "solver_verification": solver,
        "footings": {},
    }

    for fname, a0 in FOOTINGS:
        a = prep_arrays(primary, FLOOR, a0)
        gobs_mask = a["gobs"] >= HIGH_ACCEL_THRESHOLD * a0
        n_rows_hi = int(np.sum(gobs_mask))
        gals_hi_ids = np.unique(a["gid"][gobs_mask])
        n_gal_hi = int(len(gals_hi_ids))
        a_hi = {k: v[gobs_mask] for k, v in a.items()}

        print(f"[{fname}] primary fit: {n_rows} rows, {n_gal} galaxies", flush=True)
        prim_pair = fit_pair_global(a, a0, FLOOR, f"{fname}:primary", n_rows, n_gal)
        prim = delta_entry(prim_pair["a0line"], prim_pair["formB"])
        prim["n_rows"] = int(n_rows)
        prim["n_galaxies"] = int(n_gal)
        prim["dof"] = int(n_rows - 2)

        # robustness 1: no floor
        print(f"[{fname}] no-floor fit", flush=True)
        a_nf = prep_arrays(primary, 0.0, a0)
        nf_pair = fit_pair_global(a_nf, a0, 0.0, f"{fname}:no_floor", n_rows, n_gal)
        nf = delta_entry(nf_pair["a0line"], nf_pair["formB"])
        nf["n_rows"] = int(n_rows)
        nf["n_galaxies"] = int(n_gal)
        nf["dof"] = int(n_rows - 2)

        # robustness 2: per-galaxy Upsilon with identical Gaussian priors
        print(f"[{fname}] per-galaxy fit ({n_gal} galaxies x 2 models)", flush=True)
        pg_pair = fit_per_galaxy(primary, a0, FLOOR, f"{fname}:per_galaxy")
        pg = delta_entry(pg_pair["a0line"], pg_pair["formB"])
        pg["n_rows"] = int(n_rows)
        pg["n_galaxies"] = int(n_gal)
        pg["dof"] = int(n_rows - 2 * n_gal)

        # robustness 3: high-acceleration subset
        print(f"[{fname}] high-acceleration fit: {n_rows_hi} rows, {n_gal_hi} galaxies", flush=True)
        if n_rows_hi < 6:
            hi = {"under_powered": True, "n_rows": n_rows_hi, "n_galaxies": n_gal_hi,
                  "verdict": {"gate": "UNDER-POWERED", "reading": "NOT_SEPARATED"}}
        else:
            hi_pair = fit_pair_global(a_hi, a0, FLOOR, f"{fname}:high_accel", n_rows_hi, n_gal_hi)
            hi = delta_entry(hi_pair["a0line"], hi_pair["formB"])
            hi["n_rows"] = int(n_rows_hi)
            hi["n_galaxies"] = int(n_gal_hi)
            hi["dof"] = int(n_rows_hi - 2)

        deltas = {
            "primary": prim["delta"],
            "no_floor": nf["delta"],
            "per_galaxy": pg["delta"],
            "high_acceleration": hi.get("delta"),
        }
        nonzero_signs = {k: (1 if v > 0 else (-1 if v < 0 else 0)) for k, v in deltas.items() if v is not None}
        prim_sign = nonzero_signs.get("primary", 0)
        fragile = any(s != prim_sign for s in nonzero_signs.values())
        results["footings"][fname] = {
            "a0": a0,
            "primary": prim,
            "robustness": {
                "no_floor": nf,
                "per_galaxy": pg,
                "high_acceleration": hi,
            },
            "deltas": deltas,
            "fragile": bool(fragile),
            "fragile_definition": "sign of primary delta differs from any robustness delta",
            "high_accel_counts": {"n_rows": n_rows_hi, "n_galaxies": n_gal_hi},
        }
        print(
            f"[{fname}] primary Delta={prim['delta']:.3f} "
            f"({prim['verdict']['reading']}); no-floor={nf['delta']:.3f}; "
            f"per-gal={pg['delta']:.3f}; high-a={hi.get('delta')}; fragile={fragile}",
            flush=True,
        )

    results["runtime_seconds"] = float(time.time() - t0)
    outpath = HERE / "results.json"
    with open(outpath, "w") as fh:
        json.dump(results, fh, indent=2)
    print(f"wrote {outpath} in {results['runtime_seconds']:.1f}s")


if __name__ == "__main__":
    main()
