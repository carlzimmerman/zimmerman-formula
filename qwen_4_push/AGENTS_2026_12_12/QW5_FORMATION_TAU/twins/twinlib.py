"""Shared helpers for the QW5_FORMATION_TAU twins and controls (not a twin itself).

Reads the ladder captures from ../_scratch/runs. No number is written to the record from
here; every twin prints its own measured value and its own verdict.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(LANE))

import qw5_tau_core as tc  # noqa: E402

RUNS = tc.RUNS


def load(key: str):
    smy = json.loads((RUNS / f"{key}.json").read_text())
    with np.load(RUNS / f"{key}.npz") as z:
        A = {k: z[k] for k in z.files}
    return smy, A


def have(key: str) -> bool:
    return (RUNS / f"{key}.json").exists()


def seq(foot, conv, ladder=tc.LADDER):
    Ns, D, tau = [], [], []
    for N in ladder:
        key = tc.run_key(conv, N, foot, 481)
        if not have(key):
            continue
        s, _ = load(key)
        if s["condition"] == "SHELL_CROSSING" and s["tau_zero"] is not None:
            Ns.append(N)
            D.append(100.0 / N)
            tau.append(s["tau_zero"])
    return np.array(Ns), np.array(D), np.array(tau)


def fit_L1(D, tau):
    D = np.asarray(D, float)
    tau = np.asarray(tau, float)
    best = None
    for p in np.linspace(-3.0, 3.0, 1201):
        X = np.vstack([np.ones_like(D), D ** p]).T
        coef, *_ = np.linalg.lstsq(X, tau, rcond=None)
        pred = X @ coef
        ss = float(np.sum((tau - pred) ** 2))
        if best is None or ss < best[0]:
            best = (ss, p, coef[0], coef[1], pred)
    ss, p, T, A, pred = best
    tot = float(np.sum((tau - np.mean(tau)) ** 2))
    r2 = 1.0 - ss / tot if tot > 0 else float("nan")
    return dict(law="L1", T=float(T), A=float(A), p=float(p), r2=float(r2))


def fit_lin(D, tau):
    D = np.asarray(D, float)
    tau = np.asarray(tau, float)
    X = np.vstack([np.ones_like(D), D]).T
    coef, *_ = np.linalg.lstsq(X, tau, rcond=None)
    pred = X @ coef
    tot = float(np.sum((tau - np.mean(tau)) ** 2))
    r2 = 1.0 - float(np.sum((tau - pred) ** 2)) / tot if tot > 0 else float("nan")
    return dict(law="L2", T=float(coef[0]), A=float(coef[1]), r2=float(r2))


def loo_T(D, tau):
    D = np.asarray(D, float)
    tau = np.asarray(tau, float)
    out = []
    for i in range(len(D)):
        m = np.ones(len(D), bool)
        m[i] = False
        out.append(fit_L1(D[m], tau[m])["T"])
    return out


def accept(L1, L2, loo):
    T = L1["T"]
    spread = (max(loo) - min(loo)) / abs(T) if T else np.inf
    a = L1["p"] > 0.0
    b = L1["r2"] >= 0.99
    c = spread <= 0.10
    d = abs(L2["T"] - T) <= 0.25 * abs(T)
    return dict(p_positive=bool(a), r2_ge_099=bool(b), loo_le_10pct=bool(c),
                L2_within_25pct=bool(d), loo_spread=float(spread),
                accepted=bool(a and b and c and d))


def verdict(name, must_fail, detail):
    ok = bool(must_fail)
    print(f"\n[TWIN {name}]")
    print(f"  detail: {detail}")
    print(f"  {'FAILED AS REQUIRED' if ok else 'PASSED (criteria wrong?)'}")
    return ok


def control(name, ok, detail):
    print(f"\n[CONTROL {name}]")
    print(f"  detail: {detail}")
    print(f"  {'PASS' if ok else 'FAIL'}")
    return bool(ok)
