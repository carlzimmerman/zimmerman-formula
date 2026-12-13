#!/usr/bin/env python3
"""QW5_G0B_PHASE / qw5_ph_lib.py

Shared definitions for the lane: the device's own law and phantom mass, the inherited
fold-surface extractor and enclosed-charge convention, and — this lane's content — the
frozen phase-independent estimator of FROZEN_CRITERIA.md section 5 (window, level-crossing
cycles, complete-cycle trimming, trapezoid quadrature, phase scatter, independent-phase
counts, branch decomposition, sensitivities).

No dynamics here: every function is a pure function of a recorded series.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import math
import numpy as np

G = 4.30091e-6            # kpc (km/s)^2 / Msun  (COL1/FLD1)
EPS = 1.0                 # kpc, the device's Plummer softening
KMS = 1.022712165         # kpc/Gyr per km/s (1 / 0.977792)
WS = (0.05, 0.10, 0.20)
Z_LO, Z_HI = 0.20, 0.55   # the frozen window (FROZEN_CRITERIA 5.2)
N_BINS = 50               # phase-coverage bins (FROZEN_CRITERIA 5.5)
TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n"
               "pooled; adopts nothing; changes no gate word.")

_trapz = getattr(np, "trapezoid", None) or np.trapz   # numpy >= 2 renamed trapz


def law_g(gN, a0):
    """FLD1/COL1 law_g: the device's own 0.5 (g + sqrt(g^2 + 4 a0 g))."""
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
    """Fold points of the label map: labels i (1..N-2) with J_{i-1} J_i < 0; radius r_i."""
    J = label_J(r, X)
    turns = [(float(r[i]), int(i)) for i in range(1, len(J)) if J[i - 1] * J[i] < 0.0]
    inside = [t for t in turns if 0.0 < t[0] <= rta]
    return J, turns, inside


def surface_of(r, X, rta):
    """The inherited primary surface: outermost fold point of the turned-around material,
    plus the innermost, the multiplicities and the argmin label of J (diagnostic)."""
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
    caustic shell is on the surface; the inherited convention)."""
    if R <= 0:
        return 0.0
    if strict:
        i = np.searchsorted(rs, R, side="left")
    else:
        i = np.searchsorted(rs, R, side="right")
    return float(cum[i - 1]) if i > 0 else 0.0


def band_of(r, v, dM, R, w):
    """CSD1's band statistics at radius R (kept for the record comparison columns)."""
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


# ------------------------------------------------------------------ the statistic
def trapz_mean(t, y, ta, tb):
    """Trapezoid mean of y over [ta, tb]; y linearly interpolated at both ends.
    Returns (mean, length) or (nan, length) if the segment is degenerate."""
    t = np.asarray(t, float); y = np.asarray(y, float)
    if not (tb > ta):
        return float("nan"), float(tb - ta)
    m = (t > ta) & (t < tb)
    ts = np.concatenate(([ta], t[m], [tb]))
    ys = np.concatenate(([np.interp(ta, t, y)], y[m], [np.interp(tb, t, y)]))
    return float(_trapz(ys, ts) / (tb - ta)), float(tb - ta)


def trapz_runs(t, y, mask):
    """Trapezoid mean of y over the maximal contiguous runs where mask is True."""
    t = np.asarray(t, float); y = np.asarray(y, float); mask = np.asarray(mask, bool)
    tot, acc = 0.0, 0.0
    k, n = 0, len(t)
    while k < n:
        if not mask[k]:
            k += 1
            continue
        j = k
        while j + 1 < n and mask[j + 1]:
            j += 1
        if j > k:
            seg = _trapz(y[k:j + 1], t[k:j + 1])
            ln = t[j] - t[k]
            acc += seg; tot += ln
        k = j + 1
    return (acc / tot if tot > 0 else float("nan")), tot


def crossings(t, R, M):
    """Upward crossings of the level M: consecutive (k,k+1) with R_k < M <= R_{k+1};
    crossing time by linear interpolation. Returns [(t*, k)]."""
    t = np.asarray(t, float); R = np.asarray(R, float)
    out = []
    for k in range(len(R) - 1):
        if R[k] < M <= R[k + 1]:
            dt = t[k + 1] - t[k]
            dr = R[k + 1] - R[k]
            ts = t[k] + (M - R[k]) * dt / dr if dr != 0 else t[k]
            out.append((float(ts), int(k)))
    return out


def _cycles(t, R, M):
    """Complete cycles: consecutive upward crossings, both strictly inside (t[0], t[-1])."""
    cr = crossings(t, R, M)
    if len(cr) < 3:
        return cr, []
    tmin, tmax = float(t[0]), float(t[-1])
    comp = []
    for i in range(len(cr) - 1):
        a, b = cr[i][0], cr[i + 1][0]
        if a > tmin and b < tmax and b > a:
            comp.append((a, b, cr[i][1], cr[i + 1][1]))
    return cr, comp


def estimate(t, R, Q, C, z, lo=Z_LO, hi=Z_HI, use_z=True, carry=None):
    """The frozen phase-independent statistic of FROZEN_CRITERIA.md section 5.

    t, R (=R_fold), Q, C (=C_law), z: equal-length series over the run's outputs.
    use_z=True selects the window by redshift (the frozen window); use_z=False treats the
    passed arrays as already the window (the shifted-window sensitivity of 5.5 u2).
    Returns a dict with D_bar (the statistic), n_c, P_bar, the per-cycle means, the phase
    scatter, the independent-phase counts, the branch decomposition and every frozen
    sensitivity. `carry` is an optional dict copied through (kept for provenance).
    """
    t = np.asarray(t, float); R = np.asarray(R, float)
    Q = np.asarray(Q, float); C = np.asarray(C, float); z = np.asarray(z, float)
    out = dict(carry or {})
    good = np.isfinite(t) & np.isfinite(R) & np.isfinite(Q) & np.isfinite(C) & np.isfinite(z)
    sel = (z >= lo) & (z <= hi) if use_z else np.ones(len(t), bool)
    inw = good & sel & (R > 0) & (C > 0)
    n_out = int(np.sum(sel & good))
    out.update(window=(lo, hi), use_z=bool(use_z), n_window_outputs=n_out,
               n_window_defined=int(inw.sum()),
               coverage=(float(inw.sum()) / n_out if n_out else float("nan")))
    if inw.sum() < 20:
        out.update(D_bar=float("nan"), reason="fewer than 20 defined outputs in the window")
        return out
    tw, Rw, Qw, Cw = t[inw], R[inw], Q[inw], C[inw]
    Dw = Qw / Cw
    M = float(np.median(Rw))
    out["M_median_Rfold"] = M

    # ---- phase scatter of D over the window
    qs = np.quantile(Dw, [0.05, 0.25, 0.50, 0.75, 0.95])
    ge = np.where(Dw >= 1.0)[0]
    out.update(scatter=dict(min=float(Dw.min()), q05=float(qs[0]), q25=float(qs[1]),
                            median=float(qs[2]), q75=float(qs[3]), q95=float(qs[4]),
                            max=float(Dw.max()), mean=float(Dw.mean()),
                            n_ge1=int(len(ge)), z_at_ge1=[float(zw) for zw in np.asarray(z)[inw][ge][:20]],
                            t_at_ge1=[float(tt) for tt in tw[ge][:20]],
                            R_at_ge1=[float(rr) for rr in Rw[ge][:20]]))
    # ---- independent-phase counts
    out["n_eff_kish"] = float((Dw.sum() ** 2) / np.sum(Dw ** 2)) if np.sum(Dw ** 2) > 0 else float("nan")

    # ---- cycles and the statistic
    cr, comp = _cycles(tw, Rw, M)
    out["n_crossings"] = len(cr)
    out["n_c"] = len(comp)
    if not comp:
        out.update(D_bar=float("nan"), reason="no complete cycle inside the window")
        return out
    P_bar = (cr[-1][0] - cr[0][0]) / max(len(cr) - 1, 1)
    out["P_bar_gyr"] = float(P_bar)
    dcs, lens = [], []
    for (a, b, ka, kb) in comp:
        m, ln = trapz_mean(tw, Dw, a, b)
        if np.isfinite(m) and ln > 0:
            dcs.append(m); lens.append(ln)
    dcs = np.array(dcs); lens = np.array(lens)
    out["n_c"] = int(len(dcs))
    D_bar = float(dcs.mean()) if len(dcs) else float("nan")
    out.update(D_bar=D_bar, per_cycle=[float(x) for x in dcs], cycles=[[float(a), float(b)] for (a, b, _, _) in comp],
               per_cycle_min=float(dcs.min()) if len(dcs) else float("nan"),
               per_cycle_median=float(np.median(dcs)) if len(dcs) else float("nan"),
               per_cycle_max=float(dcs.max()) if len(dcs) else float("nan"),
               cycle_len_min=float(lens.min()) if len(lens) else float("nan"),
               cycle_len_max=float(lens.max()) if len(lens) else float("nan"),
               u1_cycle_se=(float(dcs.std(ddof=1) / math.sqrt(len(dcs))) if len(dcs) > 1 else float("nan")),
               D_bar_lengthweighted=(float((dcs * lens).sum() / lens.sum()) if lens.sum() > 0 else float("nan")))

    # ---- phase coverage: fold the sample times onto [0,1) with P_bar
    ph = np.mod((tw - cr[0][0]) / P_bar, 1.0) if P_bar > 0 else np.zeros_like(tw)
    cnt, _ = np.histogram(ph, bins=N_BINS, range=(0.0, 1.0))
    out["phase_bins_filled"] = int(np.sum(cnt > 0))
    out["phase_bins_total"] = N_BINS
    out["phase_coverage_fraction"] = float(np.sum(cnt > 0)) / N_BINS

    # ---- whole-window and median readings
    m_all, _ = trapz_mean(tw, Dw, float(tw[0]), float(tw[-1]))
    out["D_bar_wholewindow"] = float(m_all)
    out["D_median"] = float(np.median(Dw))

    # ---- pins: apocentre (max R) and pericentre (min R) inside each cycle, averaged
    apo, peri = [], []
    for (a, b, ka, kb) in comp:
        m = (tw > a) & (tw < b)
        if not m.any():
            continue
        idx = np.where(m)[0]
        apo.append(float(Dw[idx[int(np.argmax(Rw[idx]))]]))
        peri.append(float(Dw[idx[int(np.argmin(Rw[idx]))]]))
    out["D_apocentre_pin_mean"] = float(np.mean(apo)) if apo else float("nan")
    out["D_pericentre_pin_mean"] = float(np.mean(peri)) if peri else float("nan")
    out["R_apocentre_mean"] = float(np.mean([Rw[(tw > a) & (tw < b)].max() for (a, b, _, _) in comp])) if comp else float("nan")
    out["R_pericentre_mean"] = float(np.mean([Rw[(tw > a) & (tw < b)].min() for (a, b, _, _) in comp])) if comp else float("nan")

    # ---- branch decomposition (outer = R >= M, inner = R < M)
    out["branch_outer"] = dict(frac=float(np.mean(Rw >= M)), D_mean=float(Dw[Rw >= M].mean()) if (Rw >= M).any() else float("nan"),
                               trapz=trapz_runs(tw, Dw, Rw >= M)[0], time=trapz_runs(tw, Dw, Rw >= M)[1])
    out["branch_inner"] = dict(frac=float(np.mean(Rw < M)), D_mean=float(Dw[Rw < M].mean()) if (Rw < M).any() else float("nan"),
                               trapz=trapz_runs(tw, Dw, Rw < M)[0], time=trapz_runs(tw, Dw, Rw < M)[1])

    return out


def shifted_window(t, R, Q, C, z, P_bar):
    """u2: the same estimator on the window shifted by P_bar/2 in time. Returns the dict
    of estimate() on the shifted index set (median and cycles recomputed there)."""
    t = np.asarray(t, float); z = np.asarray(z, float)
    inw = np.isfinite(t) & np.isfinite(z) & (z >= Z_LO) & (z <= Z_HI)
    if inw.sum() < 20:
        return {"D_bar": float("nan"), "reason": "window too short"}
    t0, t1 = float(t[inw][0]), float(t[inw][-1])
    a, b = t0 + P_bar / 2.0, t1 + P_bar / 2.0
    m = np.isfinite(t) & (t >= a) & (t <= b)
    return estimate(t[m], np.asarray(R, float)[m], np.asarray(Q, float)[m],
                    np.asarray(C, float)[m], z[m], use_z=False)


def decimate(step, *arrs):
    """Every `step`-th sample (the device's default cadence from a dense run)."""
    return [np.asarray(a)[::step] for a in arrs]


# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
