#!/usr/bin/env python3
"""QW5_G0B_SURFACE / qw5_surf_lib.py

Shared definitions for the lane: the device's own law, the fold-point extractor on the
label map, the enclosed-charge convention, the moving-surface ledger and the transport
identity. Imported by qw5_surf_engine.py, qw5_surf_analyze.py and the twins/controls.
No dynamics here; pure functions of the recorded state.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import math
import numpy as np

G = 4.30091e-6            # kpc (km/s)^2 / Msun  (COL1/FLD1)
EPS = 1.0                 # kpc, the device's Plummer softening
KMS = 1.022712165         # kpc/Gyr per km/s (1 / 0.977792)
WS = (0.05, 0.10, 0.20)
TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n"
               "pooled; adopts nothing; changes no gate word.")


def law_g(gN, a0):
    """FLD1/COL1 law_g (col1_lib.py, read-only): the device's own 0.5 (g + sqrt(g^2+4 a0 g))."""
    return 0.5 * (gN + np.sqrt(gN * gN + 4.0 * gN * a0))


def mph(R, Mb, a0):
    """csd1_shells.mph, unchanged: the law's phantom mass of the softened point baryon."""
    R = np.asarray(R, float)
    gN = G * Mb * R / (R * R + EPS * EPS) ** 1.5
    return R * R * (law_g(gN, a0) - gN) / G


def label_J(r, X):
    """J_i = (r_{i+1}-r_i)/(X_{i+1}-X_i): the exact derivative of the piecewise-linear
    label map r(lambda)."""
    r = np.asarray(r, float); X = np.asarray(X, float)
    return np.diff(r) / np.diff(X)


def fold_points(r, X, rta):
    """Fold points of the label map: labels i (1..N-2) with J_{i-1} J_i < 0; radius r_i.
    Returns the full list (radius, index) and the inside-rta subsets."""
    J = label_J(r, X)
    turns = [(float(r[i]), int(i)) for i in range(1, len(J)) if J[i - 1] * J[i] < 0.0]
    inside = [t for t in turns if 0.0 < t[0] <= rta]
    return J, turns, inside


def surface_of(r, X, rta):
    """The frozen primary surface: outermost fold point of the turned-around material.
    Also the innermost, the multiplicities and the argmin label of J (diagnostic)."""
    J, turns, inside = fold_points(r, X, rta)
    Rf = max(inside)[0] if inside else 0.0
    Rfin = min(inside)[0] if inside else 0.0
    i_f = max(inside)[1] if inside else -1
    im = int(np.argmin(J))
    return dict(Rf=float(Rf), Rfin=float(Rfin), n_rta=len(inside), n_all=len(turns),
                i_fold=int(i_f), Jmin=float(J[im]), i_Jmin=im,
                r_at_Jmin=(float(r[im]), float(r[im + 1])))


def q_of(rs, cum, R, strict=False):
    """Enclosed charge on sorted radii. strict=False includes shells at r == R (the
    caustic shell is on the surface; fixed in FROZEN_CRITERIA section 3)."""
    if R <= 0:
        return 0.0
    if strict:
        i = np.searchsorted(rs, R, side="left")
    else:
        i = np.searchsorted(rs, R, side="right")
    return float(cum[i - 1]) if i > 0 else 0.0


def band_of(r, v, dM, R, w):
    """CSD1's band statistics at radius R: density N_out (shell mass / band volume),
    mass-weighted radial velocity v_out, and the inward band density."""
    if R <= 0:
        return 0.0, float("nan"), 0.0
    m = (r >= R) & (r < (1.0 + w) * R)
    vol = (4.0 * math.pi / 3.0) * R ** 3 * ((1.0 + w) ** 3 - 1.0)
    mi = (r >= (1.0 - w) * R) & (r < R)
    voli = (4.0 * math.pi / 3.0) * R ** 3 * (1.0 - (1.0 - w) ** 3)
    Mo = float(dM[m].sum())
    Nout = Mo / vol if vol > 0 else 0.0
    vout = float((dM[m] * v[m]).sum() / Mo) if Mo > 0 else float("nan")
    Nflowin = float(dM[mi].sum()) / voli if voli > 0 else 0.0
    return float(Nout), vout, float(Nflowin)


def rdot_series(t, R, half=0.25):
    """CSD1's local linear estimator of Rdot over +-half Gyr."""
    t = np.asarray(t, float); R = np.asarray(R, float)
    out = np.full_like(R, np.nan)
    for i in range(len(t)):
        m = np.abs(t - t[i]) <= half
        if m.sum() >= 5 and np.ptp(t[m]) > 0 and (R[m] > 0).all():
            out[i] = np.polyfit(t[m], R[m], 1)[0]
    return out


def identity(t, R, Q, Nout, vout, band, half=0.25):
    """The moving-boundary identity at a prescribed surface R(t): corrected and slipped.
    Returns None if the admissible segment is shorter than 10 outputs."""
    t = np.asarray(t, float); R = np.asarray(R, float); Q = np.asarray(Q, float)
    Nout = np.asarray(Nout, float); vout = np.asarray(vout, float)
    good = (R > 0) & np.isfinite(R) & np.isfinite(Nout) & np.isfinite(vout)
    rd = rdot_series(t, np.where(good, R, 0.0), half)
    m = good & np.isfinite(rd)
    if m.sum() < 10:
        return None
    idx = np.where(m)[0]
    rate = 4.0 * math.pi * R[idx] ** 2 * Nout[idx] * (rd[idx] - vout[idx] * KMS)
    rate_old = 4.0 * math.pi * R[idx] ** 2 * Nout[idx] * (rd[idx] + vout[idx] * KMS)
    dQ = float(Q[idx[-1]] - Q[idx[0]])
    return dict(t0=float(t[idx[0]]), t1=float(t[idx[-1]]), dQ=dQ,
                I=float(np.trapz(rate, t[idx])), I_old=float(np.trapz(rate_old, t[idx])),
                ratio=float(np.trapz(rate, t[idx]) / dQ) if dQ else float("nan"),
                ratio_old=float(np.trapz(rate_old, t[idx]) / dQ) if dQ else float("nan"),
                band=band)


def req_of(rs, cum, Mb, a0, rta):
    """CSD1's equal-charge radius: max radius in [1 kpc, R_ta] with D = cum/mph >= 1."""
    sel = (rs >= 1.0) & (rs <= max(rta, 1.0))
    if not sel.any():
        return float("nan")
    rr = rs[sel]
    D = cum[sel] / mph(rr, Mb, a0)
    ge = np.where(D >= 1.0)[0]
    return float(rr[ge].max()) if len(ge) else float("nan")


# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
