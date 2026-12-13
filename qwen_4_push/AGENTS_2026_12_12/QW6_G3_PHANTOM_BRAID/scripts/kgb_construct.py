#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""QW6_G3_PHANTOM_BRAID -- background construction: explicit (G2,G3) against the join's w_DE(z).

Run from the repository root:
    python3 -B qwen_4_push/AGENTS_2026_12_12/QW6_G3_PHANTOM_BRAID/scripts/kgb_construct.py

Reads the join read-only (qwen_4_push/AGENTS_2026_12_12/QW5_QCD_DE_JOIN/qcd_de_join.py).
Writes kgb_construct.out / kgb_construct.json in the lane folder.

Units: 3 M2 H0^2 = 1 (so rho is in units of rho_crit,0 and M2 = 1/3); H in units of H0; X in H0^2.
The class used here is the shift-symmetric branch of the frozen class: V(theta) = 0 (v1 = v2 = 0),
G2 = -L0 + k1 X + k2 X^2 + k3 X^3, G3 = rho_b (g1 X + g2 X^2).  It is a member of the frozen class.

The health quantities A and c_s^2 are NOT computed here: the lane's ADM reduction failed its
canonical limit check (kgb_derive.py section 6), so no A / c_s^2 number is certified.  The Q-A
word is OPEN with that exact missing step named; this script reports the background construction
and its w residual only.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import json
import os
import sys
import math
import numpy as np
from scipy.optimize import least_squares, brentq

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))
JOIN = os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', 'QW5_QCD_DE_JOIN')
sys.path.insert(0, JOIN)
import qcd_de_join as QJ  # noqa: E402

LINES = []
OUT = {"lane": "QW6_G3_PHANTOM_BRAID", "wave": "2026-12-12", "terminal_line": TERM}
ZGRID = [0.0, 0.25, 0.5, 0.63, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0]
OMEGA_B = 0.049  # cosmic baryon fraction (the G3's rho_b; the join's Omega_m is total dust)


def say(*a):
    s = " ".join(str(x) for x in a)
    LINES.append(s)
    print(s)


def bg(model, z):
    """H, Hdot, rho_b in the lane's units (3 M2 H0^2 = 1, H0 = 1)."""
    h = model.h(z)
    hp = model.h_prime(z)
    Hd = -(1.0 + z) * h * hp            # dH/dt / H0^2
    rb = OMEGA_B * (1.0 + z) ** 3
    return h, Hd, rb


def model_rho(X, p, z):
    k1, k2, k3, L0, g1, g2 = p
    h, Hd, rb = bg(JOIN_MODEL, z)
    thd = math.sqrt(2.0 * X) if X > 0 else 0.0
    return (L0 + k1 * X + 3.0 * k2 * X ** 2 + 5.0 * k3 * X ** 3
            - 9.0 * h * rb * thd * X * g1 - 15.0 * h * rb * thd * X ** 2 * g2)


def model_p(X, p, z):
    k1, k2, k3, L0, g1, g2 = p
    h, Hd, rb = bg(JOIN_MODEL, z)
    thd = math.sqrt(2.0 * X) if X > 0 else 0.0
    return (-L0 + k1 * X + k2 * X ** 2 + k3 * X ** 3
            - 3.0 * h * rb * thd * X * g1 - 3.0 * h * rb * thd * X ** 2 * g2)


def theta_eom(X, p, z):
    k1, k2, k3, L0, g1, g2 = p
    h, Hd, rb = bg(JOIN_MODEL, z)
    thd = math.sqrt(2.0 * X) if X > 0 else 0.0
    return 6.0 * Hd * rb * X * (g1 + 2.0 * g2 * X) - 3.0 * h * thd * (k1 + 2.0 * k2 * X + 3.0 * k3 * X ** 2)


def solve_X(rho_t, p, z):
    """smallest positive root of model_rho(X) = rho_t in X in (0, 50]."""
    f = lambda X: model_rho(X, p, z) - rho_t
    lo = 1e-8
    try:
        flo = f(lo)
    except Exception:
        return None
    if flo == 0.0:
        return lo
    hi = 1e-6
    while hi < 60.0:
        fhi = f(hi)
        if flo * fhi < 0.0:
            try:
                return brentq(f, lo, hi, xtol=1e-12, rtol=1e-12, maxiter=200)
            except Exception:
                return None
        lo, flo = hi, fhi
        hi *= 1.6
    return None


JOIN_MODEL = None


def residuals(p):
    res = []
    for z in ZGRID:
        rho_t = JOIN_MODEL.h(z) ** 2 - OMEGA_B * (1.0 + z) ** 3
        X = solve_X(rho_t, p, z)
        if X is None:
            res.extend([50.0, 50.0])
            continue
        pt = JOIN_MODEL.w(z) * rho_t
        res.append((model_p(X, p, z) - pt) / max(abs(rho_t), 1e-6))
        res.append(theta_eom(X, p, z) / max(abs(3.0 * JOIN_MODEL.h(z) * math.sqrt(2 * X)), 1e-6))
    return np.array(res)


def run_arm(name):
    global JOIN_MODEL
    JOIN_MODEL = [m for m in QJ.build_arms() if m.name == name][0]
    say("=" * 78)
    say("arm %s : Omega_m = %.4f, Omega_DE = %.4f, h(0) = %.6f"
        % (name, JOIN_MODEL.omega_m, JOIN_MODEL.omega_de, JOIN_MODEL.h(0.0)))
    say("=" * 78)
    # local Levenberg-Marquardt from several starts (the shift-symmetric branch's best found)
    best = None
    for x0 in (np.array([-0.5, 0.1, 0.01, 0.9, 2.0, 0.0]),
               np.array([-0.5, 0.1, 0.01, 0.9, 2.0, 0.0]) * 3.0,
               np.array([-0.5, 0.1, 0.01, 0.9, 2.0, 0.0]) * 10.0,
               np.array([1.0, -0.1, 0.01, 2.0, -5.0, 0.5])):
        try:
            r = least_squares(residuals, x0, method='lm', max_nfev=600)
        except Exception:
            continue
        if best is None or r.cost < best.cost:
            best = r
    if best is None:
        say("fit: no least-squares step completed")
        return {"fit": None}
    p = best.x
    say("best fit: cost = %.6e, optimality = %.3e, nfev = %d" % (best.cost, best.optimality, best.nfev))
    say("parameters: k1=%.6e k2=%.6e k3=%.6e L0=%.6e g1=%.6e g2=%.6e" % tuple(p))
    rows = []
    say("")
    say(" z      H        Hdot      rho_b    rho_theta  X        w_join    w_model   dw")
    wmax = 0.0
    for z in ZGRID:
        h, Hd, rb = bg(JOIN_MODEL, z)
        rho_t = h * h - rb
        X = solve_X(rho_t, p, z)
        if X is None:
            say("%5.2f  %8.4f %9.4f %8.5f %9.5f  NO ROOT" % (z, h, Hd, rb, rho_t))
            rows.append({"z": z, "X": None})
            continue
        wm = model_p(X, p, z) / rho_t
        wj = JOIN_MODEL.w(z)
        wmax = max(wmax, abs(wm - wj))
        say("%5.2f  %8.4f %9.4f %8.5f %9.5f  %8.5f  %8.5f  %8.5f  %8.5f"
            % (z, h, Hd, rb, rho_t, X, wj, wm, wm - wj))
        rows.append({"z": z, "H": h, "Hd": Hd, "rho_b": rb, "rho_theta": rho_t,
                     "X": X, "w_join": wj, "w_model": wm})
    say("")
    say("max |w_model - w_join| over the %d nodes = %.6f   (frozen bar 0.02)" % (len(ZGRID), wmax))
    # crossing of w_model - (-1): scan finely
    def wm_of_z(z, p):
        rho_t = JOIN_MODEL.h(z) ** 2 - OMEGA_B * (1.0 + z) ** 3
        X = solve_X(rho_t, p, z)
        return None if X is None else model_p(X, p, z) / rho_t
    zc = None
    zs = np.linspace(0.0, 3.0, 1201)
    prev = None
    for z in zs:
        w = wm_of_z(z, p)
        if w is None:
            continue
        if prev is not None and (prev + 1.0) * (w + 1.0) <= 0.0:
            zc = float(z)
            break
        prev = w
    say("model crossing z_cross = %s (join A1 0.630542 / A2 0.743323)" % (("%.6f" % zc) if zc else "none"))
    out = {"fit": {"cost": float(best.cost), "params": [float(x) for x in p]},
           "max_dw": float(wmax), "z_cross": zc, "rows": rows}
    OUT.setdefault("arms", {})[name] = out
    return out


def main():
    say("QW6_G3_PHANTOM_BRAID -- background construction (class: V=0, G2=-L0+k1X+k2X^2+k3X^3,")
    say("G3=rho_b(g1X+g2X^2); units 3 M2 H0^2 = 1, H0 = 1; Omega_b = %.3f)." % OMEGA_B)
    say("")
    for arm in ("A1", "A2"):
        run_arm(arm)
        say("")
    OUT["terminal_line"] = TERM
    LINES.append(TERM)
    with open(os.path.join(LANE, "kgb_construct.out"), "w") as fh:
        fh.write("\n".join(LINES) + "\n")
    with open(os.path.join(LANE, "kgb_construct.json"), "w") as fh:
        json.dump(OUT, fh, indent=1, sort_keys=True)
    say(TERM)


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
