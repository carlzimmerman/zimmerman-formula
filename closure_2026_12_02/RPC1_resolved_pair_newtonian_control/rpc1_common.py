#!/usr/bin/env python3
"""RPC1 common code: the Newtonian control statistic for close resolved pairs.

Everything that touches v-tilde, masses or the Newtonian forward model is IMPORTED
UNCHANGED from the registered pipeline prep_2026/gaia_dr4_prep/wide_binary_pipeline.py
(mass_of_MG, G, MSUN, AU, KAU, make_population, vtilde_of, VTCAP, A0_CAN, A0_ALT).
The v-tilde formula is the registered catalogue builder's (build_catalog.frozen_cuts):
    dist = 1000/parallax, sep_au = dist * theta_arcsec,
    M_i = mass_of_MG(G_i - 5 log10(dist/10)), Mt = M1 + M2,
    v_sky = 4.74047 * |d mu| * dist/1000 (km/s), v_c = sqrt(G Mt / sep), vt = v_sky / v_c.
See FROZEN_CRITERIA.md for the cuts, the statistic, the pass band and the labels.
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'prep_2026', 'gaia_dr4_prep'))
import wide_binary_pipeline as WBP  # registered, unchanged
from wide_binary_pipeline import (mass_of_MG, G, MSUN, AU, KAU, make_population,
                                  vtilde_of, VTCAP, A0_CAN, A0_ALT, y_extN)

# ---------------------------------------------------------------- frozen cuts
D_MIN_PC, D_MAX_PC = 25.0, 100.0          # parallax 10..40 mas
TH_MIN, TH_MAX = 1.0, 4.0                 # arcsec, primary band
TH_MIN_VAR = 0.4                          # variant V1: 0.4-1.0 arcsec (proximity-bias regime)
S_MIN_AU, S_MAX_AU = 50.0, 400.0          # projected separation
G_MAX = 17.0
B_MIN = 15.0
PLX_SN_MIN = 40.0
M_LO, M_HI = 0.464, 4.31                  # registered total-mass range
JITTER_MAX = 0.5                          # mas; = STOCHA flag false
EFF_MIN = 0.05                            # = EFF flag false
GOOD_TYPES = ('ResolvedPairLinear', 'ResolvedPairAcceleration', 'ResolvedPairJerk')
FIXED = 'ResolvedPairFixed'
DIVERSE = ('DiverseAcceleration', 'DiverseJerk')

KAPPA_WINDOW = WBP.KAPPA_WINDOW           # (0.95, 1.05), registered
FIXED_FRAC_MAX = 0.05
N_MIN = 300
LOGY_BINS = np.array([2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.5])   # descriptive only


def vtilde_registered(parallax_mas, theta_arcsec, g1, g2, dpm_masyr):
    dist = 1000.0 / parallax_mas
    sep_au = dist * theta_arcsec
    M1 = mass_of_MG(g1 - 5 * np.log10(dist / 10))
    M2 = mass_of_MG(g2 - 5 * np.log10(dist / 10))
    Mt = M1 + M2
    vsky = 4.74047 * dpm_masyr * dist / 1000.0
    vc = np.sqrt(G * Mt * MSUN / (sep_au * AU)) / 1e3
    return vsky / vc, Mt, sep_au, dist, vc


def model_population(seed=20261202, n=3_000_000, ecc='thermal', chunks=6):
    """Registered Newtonian MC (make_population, unchanged), with the lane's
    window passed through its own arguments, then the same angular, distance and
    mass cuts applied to its output as to the data."""
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(chunks):
        p = make_population(n // chunks, rng, dr4=True, dmax_pc=D_MAX_PC,
                            smin_kAU=S_MIN_AU / 1e3, smax_kAU=S_MAX_AU / 1e3,
                            Gcut=G_MAX, ecc=ecc)
        th = (p['s_obs'] / AU) / p['d_obs']
        keep = ((th >= TH_MIN) & (th < TH_MAX) & (p['d_obs'] >= D_MIN_PC)
                & (p['d_obs'] < D_MAX_PC) & (p['M_obs'] > M_LO) & (p['M_obs'] < M_HI))
        out.append({k: v[keep] for k, v in p.items()})
    return {k: np.concatenate([o[k] for o in out]) for k in out[0]}


def model_vt(pop, scale=1.0, a0=A0_CAN):
    """Newtonian (ginf = 1 gives gamma(y) = 1 exactly) model v-tilde; `scale`
    multiplies the true velocity (used only for twins / form-B shift)."""
    if scale == 1.0:
        return vtilde_of(pop, 1.0, a0)
    vX = (scale * pop['pmx'] + pop['npmx']) * 4.74e3 * (pop['d_obs'] / 1000.)
    vY = (scale * pop['pmy'] + pop['npmy']) * 4.74e3 * (pop['d_obs'] / 1000.)
    return np.hypot(vX, vY) / pop['vc_obs']


def capped_median(vt):
    v = vt[np.isfinite(vt) & (vt < VTCAP)]
    return np.median(v), len(v)


def gamma_hat(vt_data, vt_model, nboot=400, seed=7):
    """gamma_hat = median(vt_data) / median(vt_model), both capped at the registered
    VTCAP. sigma combines the data bootstrap and the model's finite-MC bootstrap."""
    rng = np.random.default_rng(seed)
    md, nd = capped_median(vt_data)
    mm, nm = capped_median(vt_model)
    vd = vt_data[np.isfinite(vt_data) & (vt_data < VTCAP)]
    vm = vt_model[np.isfinite(vt_model) & (vt_model < VTCAP)]
    bd = np.array([np.median(vd[rng.integers(0, nd, nd)]) for _ in range(nboot)])
    sub = vm if nm <= 400_000 else vm[rng.integers(0, nm, 400_000)]
    bm = np.array([np.median(sub[rng.integers(0, len(sub), len(sub))]) for _ in range(min(nboot, 100))])
    sm = bm.std(ddof=1) * np.sqrt(len(sub) / nm)
    g = md / mm
    sg = g * np.hypot(bd.std(ddof=1) / md, sm / mm)
    return g, sg, nd, nm


def _wq(vt_th, vt_fl, w, qs):
    """Quantiles of the mixture w * thermal + (1-w) * flat (registered MCs)."""
    v = np.concatenate([vt_th, vt_fl])
    wt = np.concatenate([np.full(len(vt_th), w / len(vt_th)),
                         np.full(len(vt_fl), (1 - w) / len(vt_fl))])
    o = np.argsort(v); c = np.cumsum(wt[o]); c /= c[-1]
    return np.interp(qs, c, v[o])


def capped(v):
    return v[np.isfinite(v) & (v < VTCAP)]


W_GRID = np.round(np.arange(0.0, 1.0001, 0.02), 4)


def mixture_tables(vt_th, vt_fl):
    a, b = capped(vt_th), capped(vt_fl)
    # thin the model arrays for speed (finite-MC error kept far below data error)
    rng = np.random.default_rng(99)
    a = a[rng.integers(0, len(a), min(len(a), 300_000))]
    b = b[rng.integers(0, len(b), min(len(b), 300_000))]
    Q = np.array([_wq(a, b, w, [0.25, 0.5, 0.75]) for w in W_GRID])
    return Q[:, 1], Q[:, 2] / Q[:, 0]          # median(w), shape ratio q75/q25 (w)


def gamma_mix(vt_data, med_w, R_w):
    """SECONDARY estimator: the e-mixture weight w (thermal share) is read from the
    scale-free shape ratio R = q75/q25 of the data (a pure velocity scale leaves R
    unchanged), then gamma = median(data) / median_model(w). w clamped to [0, 1]."""
    v = capped(vt_data)
    q25, q50, q75 = np.percentile(v, [25, 50, 75])
    R = q75 / q25
    # R_w is monotone in w (thermal broader): interpolate
    o = np.argsort(R_w)
    w = float(np.interp(R, R_w[o], W_GRID[o]))
    inside = (R_w.min() <= R <= R_w.max())
    m = float(np.interp(w, W_GRID, med_w))
    return q50 / m, w, R, inside


def gamma_mix_boot(vt_data, med_w, R_w, nboot=300, seed=8):
    rng = np.random.default_rng(seed)
    v = capped(vt_data)
    g0, w0, R0, ins = gamma_mix(v, med_w, R_w)
    bs = np.array([gamma_mix(v[rng.integers(0, len(v), len(v))], med_w, R_w)[:3] for _ in range(nboot)])
    return dict(gamma=g0, sigma=float(bs[:, 0].std(ddof=1)), w=w0, sigma_w=float(bs[:, 1].std(ddof=1)),
                R=R0, sigma_R=float(bs[:, 2].std(ddof=1)), R_inside_bracket=bool(ins), n=int(len(v)))


def label_primary(g_th, s_th, g_fl, s_fl, n, fixed_frac, twin_ok=True):
    """PRIMARY (registered pieces only): thermal default + flat bracket + kappa window.
    Newton with an eccentricity law between flat and thermal puts the data median
    between the two model medians; the registered window widens that by 5 %."""
    lo, hi = KAPPA_WINDOW
    if (not twin_ok) or n < N_MIN or fixed_frac > FIXED_FRAC_MAX:
        return 'NOT EVALUABLE'
    if g_th >= lo and g_fl <= hi:
        return 'PASS'
    if g_fl - 2 * s_fl > hi:
        return 'FAIL HIGH'
    if g_th + 2 * s_th < lo:
        return 'FAIL LOW'
    return 'UNDECIDED'


def label(g, sg, n, fixed_frac, twin_ok=True):
    lo, hi = KAPPA_WINDOW
    if (not twin_ok) or n < N_MIN or fixed_frac > FIXED_FRAC_MAX:
        return 'NOT EVALUABLE'
    if lo <= g <= hi:
        return 'PASS' if abs(g - 1) <= 3 * sg else 'PASS WITH OFFSET'
    if g - 2 * sg > hi:
        return 'FAIL HIGH'
    if g + 2 * sg < lo:
        return 'FAIL LOW'
    return 'UNDECIDED'


def formB_velocity_boost(y):
    """Form B law g^2/(a0+g) = gN  ->  g/gN = (1 + sqrt(1 + 4/y))/2, y = gN/a0.
    Velocity boost at fixed orbit = sqrt(g/gN) (the registered pipeline's
    phenomenological shortcut)."""
    return np.sqrt(0.5 * (1 + np.sqrt(1 + 4 / y)))
