#!/usr/bin/env python3
"""DR4CS1 per-pair mocks (criteria FROZEN_CRITERIA.md section 1; draft section 2 items 1-3, incorporated by reference).

For a catalogue given ONLY its non-velocity columns (sep_kAU, d_pc, M1_msun, M2_msun, pa_deg, l_gal, b_gal, R_chance, source ids)
and each star's error columns (parallax, parallax_error, pmra_error, pmdec_error, pmra_pmdec_corr, parallax_pmra_corr,
parallax_pmdec_corr, phot_g_mean_mag; no proper motion, radial velocity or vtilde is read), R = 64 mock skies, seeds
20261203000 + k: DR4NZ1's conditional orbit sampler (nz1_run.orbit_pool / draw_orbits, imported unchanged; pool seed as DR4NZ1),
each star's 3x3 covariance with proper-motion error inflation f, the perspective terms of DR4NZ1 D3, observables computed as the
builder computes them, then the harness's frozen gamma-hat fit (both footings) and DP8's weighted r_b.

Hypotheses (velocity factor on the true relative velocity of each mock orbit):
  H0_f1.0 / H0_f1.3 / H0_f1.5   Newton + noise (pm errors x f) + perspective
  T_<foot>                      the pipeline's declared shape gamma_of_y(g_true / a0_foot, T_foot, y_extN(a0_foot)), g_true at the
                                orbit's true 3-D separation (as vtilde_of applies it); T = 1.1375 canonical / 1.1575 alt
  H1a_<foot>                    the same shape at gamma_inf = 1.10
  H2_<foot>                     the bare law: sqrt of ARA5's mu-averaged Arm A force boost B_M1 at the orbit's 3-D separation
                                (ARA5's code executed unchanged above its K0 block, as DR4BT1 does)
A boosted hypothesis is fitted on its own footing only; H0 on both.  Ladder rungs on each H0_f1.0 realisation: V1 R_chance < 0.001,
V2 3 <= sep_kAU < 20 (filters on the pair's own catalogue columns, as dp3_sigma_sys.py filters), shift = rung - base, per sample;
the NSS-off rung is a hook (nss_off_shift_sd) that needs the shell's NSS-off catalogue.

Mock skies are by default CONDITIONED on the builder's cuts that act on noise or velocity (cuts 3, 4, 5, 6, 9 and the vtilde-error
cut 15): a pair whose mock fails one of them is redrawn (orbit, noise, barycentre motion) until it passes (DEPARTURES D-CS1-25);
--no-select gives DR4NZ1-style unconditioned skies.
Perspective terms need the pair's systemic motion, which is sealed in the shell (criteria section 7).  The mocks therefore draw it
from a fixed Galactic velocity model (DEPARTURES.md D-CS1-03): heliocentric space velocity (U, V, W) Gaussian with mean
(-11.1, -12.24 - 8.0, -7.25) km/s (Schoenrich, Binney & Dehnen 2010 solar motion plus an 8 km/s asymmetric drift) and dispersions
(37, 24, 19) km/s, projected at the pair's (l, b, d).  Validated on the 250 pc sample against DR4NZ1's measured-velocity D3 numbers.

  python3 -B cs1_mocks.py --validate250 [--nproc 4]      (the 250 pc validation, DR4NZ1-style mocks for the identity and the H0
                                                         comparison; the conditioned reference as information; cs1_mocks_250.out / .json)
  python3 -B cs1_mocks.py --catalog NONVEL.csv --stage-a A.npz --corr C.npz --out PRED.json [--subset-cols in_C1,in_C2]
kappa = 1/2 FITTED; footings never pooled; adopts nothing.  No line here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import argparse, contextlib, csv, io, json, math, os, time
import multiprocessing as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cs1_harness as H  # noqa: E402  (socket guard, hash checks, frozen fit, DP8)
ROOT = H.ROOT
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4NZ1_noise_inflation"))
import nz1_run as nz  # noqa: E402  (read-only: orbit_pool, draw_orbits, chol, mock_observables for the identity check)
sys.path.pop(0)
wbp = H.wbp
G, MSUN, KAU, PC = H.G, H.MSUN, H.KAU, wbp.PC
FOOTS = ("canonical", "alt")
SEED0 = 20261203000                     # criteria section 1: mock seeds 20261203000 + k, k = 0..63
FIT_SEED0 = 20261203500                 # bootstrap stream of the fits inside realisation k (not fixed by the criteria; fixed here)
POOL_SEED = nz.SEED0 - 1                # DR4NZ1's orbit pool (4,000,000 orbits)
R_DEFAULT = 64
H1A = 1.10
RUNG_NMIN = 20                          # rung r_b shifts: bins with < 20 pairs left out of the weighted mean (D-CS1-20)
NONVEL_COLS = ("sep_kAU", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "source_id1", "source_id2", "R_chance")
ERR_KEYS = ("parallax", "parallax_error", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag")
# velocity model for the perspective terms (fixed before any shell data; DEPARTURES.md D-CS1-03)
VSUN = (11.1, 12.24, 7.25)
V_ASYM = 8.0
VSIG = (37.0, 24.0, 19.0)
NCP_GAL = (122.93192, 27.12825)          # l, b of the north celestial pole (deg)

# ---------------------------------------------------------------- ARA5's bare-law machinery (its code above K0, unchanged)
ARA5 = os.path.join(ROOT, "closure_2026_12_03/ARA5_dr4_shape_test/ara5.py")
_A5 = {}


def a5():
    if not _A5:
        src = open(ARA5).read().split("# ================================================================ K0")[0]
        ns = {"__file__": ARA5, "__name__": "ara5_ns_cs1"}
        with contextlib.redirect_stdout(io.StringIO()):
            exec(compile(src, ARA5, "exec"), ns)
        _A5.update(ns)
    return _A5


# ---------------------------------------------------------------- inputs (non-velocity only)
def read_cols(path, cols, extra=()):
    """read only the named columns of a CSV (never the velocity column)."""
    rows = list(csv.DictReader(open(path)))
    out = {}
    for k in cols:
        if k.startswith("source_id"):
            out[k] = np.array([int(r[k]) for r in rows])
        else:
            out[k] = np.array([float(r[k]) for r in rows])
    for k in extra:
        if rows and k in rows[0]:
            out[k] = np.array([float(r[k]) if r[k] not in ("", "nan", "True", "False") else
                               (1.0 if r[k] == "True" else 0.0 if r[k] == "False" else np.nan) for r in rows])
    return out


def load_star_errors(stage_a, corr, sid1, sid2, missing_corr_zero=False):
    """each star's error columns, looked up by source_id; only the ERR_KEYS (no pm, no RV) and only the catalogue's rows are used.
    missing_corr_zero (information runs only): a star without a parallax-pm correlation row gets 0 (counted)."""
    S = np.load(stage_a)
    sid = S["source_id"]; o = np.argsort(sid)
    cz = np.load(corr); cs = cz["source_id"]; co = np.argsort(cs)
    star = {}
    for t, x in (("1", sid1), ("2", sid2)):
        k = o[np.searchsorted(sid[o], x)]
        assert np.all(sid[k] == x), "star missing from the extract"
        j = co[np.clip(np.searchsorted(cs[co], x), 0, len(cs) - 1)]
        have = cs[j] == x
        if not missing_corr_zero:
            assert np.all(have), "correlation missing"
        for f in ERR_KEYS:
            star[f + t] = np.asarray(S[f][k], float)
        star["r_pa" + t] = np.where(have, np.asarray(cz["parallax_pmra_corr"][j], float), 0.0)
        star["r_pd" + t] = np.where(have, np.asarray(cz["parallax_pmdec_corr"][j], float), 0.0)
        star["n_corr_missing" + t] = int((~have).sum())
    return star


def plx_z_width(star):
    """DR4NZ1 D2: robust width of (p1 - p2) / sqrt(e1^2 + e2^2) (1.4826 MAD); > 1.15 switches sigma_noise to f = 1.5."""
    z = (star["parallax1"] - star["parallax2"]) / np.hypot(star["parallax_error1"], star["parallax_error2"])
    return float(1.4826 * np.median(np.abs(z - np.median(z))))


# ---------------------------------------------------------------- velocity model (perspective terms without measured velocities)
def _unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def sky_frame(l_deg, b_deg):
    l, b = np.radians(l_deg), np.radians(b_deg)
    r = np.stack([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)], -1)
    lz, bz = np.radians(NCP_GAL[0]), np.radians(NCP_GAL[1])
    ncp = np.array([np.cos(bz) * np.cos(lz), np.cos(bz) * np.sin(lz), np.sin(bz)])
    E = _unit(np.cross(np.broadcast_to(ncp, r.shape), r))
    N = np.cross(r, E)
    return r, E, N


def systemic_draw(l_deg, b_deg, d_pc, zv):
    """(mu_E, mu_N) mas/yr and v_r km/s of the pair's barycentre from the velocity model; zv = standard normals (n, 3)."""
    r, E, N = sky_frame(l_deg, b_deg)
    V = np.stack([-VSUN[0] + VSIG[0] * zv[:, 0], -VSUN[1] - V_ASYM + VSIG[1] * zv[:, 1], -VSUN[2] + VSIG[2] * zv[:, 2]], -1)
    k = 4.74047 * d_pc / 1000.0
    return np.sum(V * E, -1) / k, np.sum(V * N, -1) / k, np.sum(V * r, -1)


# ---------------------------------------------------------------- one mock sky
def mock_obs(c, star, L1, L2, oi, pool, z1, z2, fpm=1.0, boost=None, persp=None):
    """DR4NZ1's mock_observables (identity checked for persp None, boost None) with a per-pair velocity factor and the D3
    perspective terms taking (mu_E, mu_N, v_r) from the velocity model instead of the sealed measured values."""
    s, d = c["sep_kAU"], c["d_pc"]
    Mt_true = c["M1_msun"] + c["M2_msun"]
    vscale = np.sqrt(G * Mt_true * MSUN / (s * KAU)) / 1e3
    th_pa = np.radians(c["pa_deg"])
    rot = np.arctan2(np.cos(th_pa), np.sin(th_pa)) - pool["phi"][oi]
    vx, vy = pool["vx"][oi], pool["vy"][oi]
    bst = 1.0 if boost is None else boost
    vE = (vx * np.cos(rot) - vy * np.sin(rot)) * vscale * bst
    vN = (vx * np.sin(rot) + vy * np.cos(rot)) * vscale * bst
    dmuE, dmuN = -vE / (4.74047 * d / 1000), -vN / (4.74047 * d / 1000)
    D = np.array([1.0, fpm, fpm])
    n1 = np.einsum("nij,nj->ni", L1, z1) * D
    n2 = np.einsum("nij,nj->ni", L2, z2) * D
    p = 1000.0 / d
    p1, p2 = p + n1[:, 0], p + n2[:, 0]
    if persp is not None:
        mE, mN, rv = persp
        zpc = pool["zl"][oi] * (s / pool["u"][oi]) * 1e3 / 206264.806
        d1t, d2t = d - zpc / 2, d + zpc / 2
        p1, p2 = 1000.0 / d1t + n1[:, 0], 1000.0 / d2t + n2[:, 0]
        thr = (s * 1e3 / 206264.806) / d
        dmuE = dmuE + mE * (d / d1t - d / d2t) + rv * thr * np.sin(th_pa) / (4.74047 * d / 1000)
        dmuN = dmuN + mN * (d / d1t - d / d2t) + rv * thr * np.cos(th_pa) / (4.74047 * d / 1000)
    dE = dmuE + n1[:, 1] - n2[:, 1]
    dN = dmuN + n1[:, 2] - n2[:, 2]
    dist = 0.5 * (1000 / p1 + 1000 / p2)
    th = s * 1e3 / d
    sep_au = 1000 / p1 * th
    M1 = wbp.mass_of_MG(star["phot_g_mean_mag1"] - 5 * np.log10(dist / 10))
    M2 = wbp.mass_of_MG(star["phot_g_mean_mag2"] - 5 * np.log10(dist / 10))
    vperp = 4.74047 * np.hypot(dE, dN) * dist / 1000
    sk = sep_au / 1e3
    Mt = M1 + M2
    vt = vperp * 1e3 / np.sqrt(G * Mt * MSUN / (sk * KAU))
    gN = G * Mt * MSUN / (sk * KAU) ** 2
    return sk, vt, gN


# ---------------------------------------------------------------- selection-conditioned mocks (DEPARTURES D-CS1-25)
SEL_ITERS = 25
VT_TRIALS = 212


_XS = np.concatenate([1 + np.logspace(-8, 0, 4000), np.logspace(np.log10(2.0), 4, 4000)[1:]])
_PDF = _XS ** -2.6 / np.sqrt(_XS ** 2 - 1)
_CDF = np.concatenate([[0], np.cumsum(0.5 * (_PDF[1:] + _PDF[:-1]) * np.diff(_XS))]); _CDF /= _CDF[-1]


def _draw_x(rng, n):
    """the builder's vt_error_mc inverse CDF of P(x) ~ x^-2.6 / sqrt(x^2 - 1), x >= 1 (same table, built once)."""
    return np.interp(rng.random(n), _CDF, _XS)


def vt_error_L(m1, m2, L1, L2, e1p, e2p, g1, g2, th_arcsec, rng, n_trials=VT_TRIALS):
    """the maths of the builder's vt_error_mc (each star's full 3x3 covariance via its Cholesky factor)."""
    n = len(g1)
    th_rad = th_arcsec / 3600 * np.pi / 180
    w1, w2 = e1p ** -2, e2p ** -2
    tr = np.empty((n_trials, n))
    for t in range(n_trials):
        o1 = m1 + np.einsum("nij,nj->ni", L1, rng.standard_normal((n, 3)))
        o2 = m2 + np.einsum("nij,nj->ni", L2, rng.standard_normal((n, 3)))
        push = _draw_x(rng, n)
        plx = (w1 * o1[:, 0] + w2 * o2[:, 0]) / (w1 + w2)
        dbar = 1000 / plx
        rsky = th_rad * dbar
        dlos = rsky * np.sqrt(np.maximum(push ** 2 - 1, 0.0))
        sgn = rng.choice([-1.0, 1.0], n)
        dd1, dd2 = dbar + sgn * dlos / 2, dbar - sgn * dlos / 2
        Ma = wbp.mass_of_MG(g1 - 5 * np.log10(dd1 / 10)) * (1 + 0.055 * rng.standard_normal(n))
        Mb = wbp.mass_of_MG(g2 - 5 * np.log10(dd2 / 10)) * (1 + 0.055 * rng.standard_normal(n))
        vx = 4.74047 * (o1[:, 1] * dd1 - o2[:, 1] * dd2) / 1000
        vy = 4.74047 * (o1[:, 2] * dd1 - o2[:, 2] * dd2) / 1000
        vc = np.sqrt(G * (Ma + Mb) * MSUN / (rsky * 206265 * H.AU)) / 1e3
        tr[t] = np.hypot(vx, vy) / vc
    return np.std(tr, axis=0)


def mock_core(c, star, L1, L2, oi, pool, z1, z2, zv, fpm=1.0, boost=None, persp_on=True):
    """mock_obs's maths (sk, vt, gN identical, checked) plus what the builder's noise- and velocity-dependent cuts need:
    each star's observed parallax and ABSOLUTE proper motion (barycentre from the velocity model, each star's orbital share)."""
    s, d = c["sep_kAU"], c["d_pc"]
    M1c, M2c = c["M1_msun"], c["M2_msun"]
    Mt_true = M1c + M2c
    vscale = np.sqrt(G * Mt_true * MSUN / (s * KAU)) / 1e3
    th_pa = np.radians(c["pa_deg"])
    rot = np.arctan2(np.cos(th_pa), np.sin(th_pa)) - pool["phi"][oi]
    vx, vy = pool["vx"][oi], pool["vy"][oi]
    bst = 1.0 if boost is None else boost
    vE = (vx * np.cos(rot) - vy * np.sin(rot)) * vscale * bst
    vN = (vx * np.sin(rot) + vy * np.cos(rot)) * vscale * bst
    k = 4.74047 * d / 1000
    D = np.array([1.0, fpm, fpm])
    n1 = np.einsum("nij,nj->ni", L1, z1) * D
    n2 = np.einsum("nij,nj->ni", L2, z2) * D
    p = 1000.0 / d
    mE, mN, rv = systemic_draw(c["l_gal"], c["b_gal"], d, zv)
    if persp_on:
        zpc = pool["zl"][oi] * (s / pool["u"][oi]) * 1e3 / 206264.806
        d1t, d2t = d - zpc / 2, d + zpc / 2
        p1, p2 = 1000.0 / d1t + n1[:, 0], 1000.0 / d2t + n2[:, 0]
        thr = (s * 1e3 / 206264.806) / d
        f1, f2 = d / d1t, d / d2t
        rE, rN = rv * thr * np.sin(th_pa) / k, rv * thr * np.cos(th_pa) / k
    else:
        p1, p2 = p + n1[:, 0], p + n2[:, 0]
        f1 = f2 = 1.0
        rE = rN = 0.0
    q1, q2 = M2c / Mt_true, M1c / Mt_true
    pm1E = mE * f1 + q1 * (-vE / k) + n1[:, 1]
    pm1N = mN * f1 + q1 * (-vN / k) + n1[:, 2]
    pm2E = mE * f2 - q2 * (-vE / k) - rE + n2[:, 1]
    pm2N = mN * f2 - q2 * (-vN / k) - rN + n2[:, 2]
    dE = pm1E - pm2E
    dN = pm1N - pm2N
    dist = 0.5 * (1000 / p1 + 1000 / p2)
    th = s * 1e3 / d
    sep_au = 1000 / p1 * th
    M1 = wbp.mass_of_MG(star["phot_g_mean_mag1"] - 5 * np.log10(dist / 10))
    M2 = wbp.mass_of_MG(star["phot_g_mean_mag2"] - 5 * np.log10(dist / 10))
    vperp = 4.74047 * np.hypot(dE, dN) * dist / 1000
    sk = sep_au / 1e3
    Mt = M1 + M2
    vt = vperp * 1e3 / np.sqrt(G * Mt * MSUN / (sk * KAU))
    gN = G * Mt * MSUN / (sk * KAU) ** 2
    return dict(sk=sk, vt=vt, gN=gN, p1=p1, p2=p2, pm1=np.stack([pm1E, pm1N], 1), pm2=np.stack([pm2E, pm2N], 1), dist=dist, sep_au=sep_au,
                Mt=Mt, th=th)


def cut_mask(o, star, dwin):
    """the builder's cuts that act on noisy observables (cut 3 distance window, 4 parallax S/N, 5 parallax consistency, 6 separation,
    9 mass range), in the builder's formulas, on one mock sky."""
    p1, p2 = o["p1"], o["p2"]
    e1, e2 = star["parallax_error1"], star["parallax_error2"]
    with np.errstate(invalid="ignore", divide="ignore"):
        sd = np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2)
        ok = (o["dist"] >= dwin[0]) & (o["dist"] < dwin[1]) & (p1 / e1 >= 40) & (p2 / e2 >= 40) & (p1 > 0) & (p2 > 0)
        ok &= np.abs(1000 / p1 - 1000 / p2) < np.minimum(4 * sd, 8)
        ok &= (o["sep_au"] > 2000) & (o["sep_au"] < 30000) & (o["Mt"] > 0.464) & (o["Mt"] < 4.31)
    return ok


def _sub(d, ix):
    return {k: (v[ix] if isinstance(v, np.ndarray) and v.ndim >= 1 and len(v) == GL_N[0] else v) for k, v in d.items()}


GL_N = [0]
VT_STAGE1, VT_ACCEPT, VT_REJECT = 24, 0.6, 1.6


def vt_cut_pass(o, star, L1, L2, idx, srng):
    """the vtilde-error cut on the pairs idx (two stages: 24 trials decide pairs far from the threshold, at most 0.6x or at least
    1.6x it, where the 24-trial SD is within about 2.7 / 4 of its error; the rest get the builder's full 212 trials)."""
    thr = 0.1 * np.maximum(1.0, o["vt"][idx] / 2)
    m1 = np.column_stack([o["p1"][idx], o["pm1"][idx]]); m2 = np.column_stack([o["p2"][idx], o["pm2"][idx]])
    args = (star["parallax_error1"][idx], star["parallax_error2"][idx], star["phot_g_mean_mag1"][idx], star["phot_g_mean_mag2"][idx], o["th"][idx])
    s1 = vt_error_L(m1, m2, L1[idx], L2[idx], *args, srng, n_trials=VT_STAGE1)
    ok = s1 <= VT_ACCEPT * thr
    mid = np.flatnonzero((s1 > VT_ACCEPT * thr) & (s1 < VT_REJECT * thr))
    if len(mid):
        a2 = tuple(x[mid] for x in args)
        s2 = vt_error_L(m1[mid], m2[mid], L1[idx][mid], L2[idx][mid], *a2, srng, n_trials=VT_TRIALS)
        ok[mid] = s2 <= thr[mid]
    return ok


def conditioned_sky(c, star, L1, L2, pool, oi, z1, z2, zv, fpm, hb, persp_on, srng, dwin):
    """rejection: each pair's orbit, noise and barycentre motion are redrawn until the mock pair passes every builder cut that acts
    on noise or velocity (cuts 3, 4, 5, 6, 9 and the vtilde-error cut 15), so each mock sky is drawn conditional on the pair being
    in the catalogue (at most SEL_ITERS rounds; pairs still failing keep their last draw and are counted)."""
    oi, z1, z2, zv = oi.copy(), z1.copy(), z2.copy(), zv.copy()
    n = len(oi)
    GL_N[0] = n
    todo = np.arange(n)
    n_redrawn, it = 0, 0
    for it in range(SEL_ITERS):
        cs, ss = _sub(c, todo), _sub(star, todo)
        o = mock_core(cs, ss, L1[todo], L2[todo], oi[todo], pool, z1[todo], z2[todo], zv[todo], fpm=fpm,
                      boost=boost_of(hb, cs, pool, oi[todo]), persp_on=persp_on)
        okc = cut_mask(o, ss, dwin)
        j = np.flatnonzero(okc)
        okv = np.zeros(len(todo), bool)
        if len(j):
            okv[j] = vt_cut_pass(o, ss, L1[todo], L2[todo], j, srng)
        todo = todo[~(okc & okv)]
        if len(todo) == 0:
            break
        n_redrawn += len(todo)
        oi[todo] = nz.draw_orbits(pool, c["sep_kAU"][todo], srng)
        z1[todo] = srng.standard_normal((len(todo), 3)); z2[todo] = srng.standard_normal((len(todo), 3)); zv[todo] = srng.standard_normal((len(todo), 3))
    o = mock_core(c, star, L1, L2, oi, pool, z1, z2, zv, fpm=fpm, boost=boost_of(hb, c, pool, oi), persp_on=persp_on)
    return o["sk"], o["vt"], o["gN"], dict(n_redrawn=int(n_redrawn), n_unresolved=int(len(todo)), iters=it + 1)


def r3d_of(c, pool, oi):
    u, zl = pool["u"][oi], pool["zl"][oi]
    return (c["sep_kAU"] * KAU / u) * np.sqrt(u ** 2 + zl ** 2)


def boost_of(hyp, c, pool, oi):
    """velocity factor of a hypothesis at each mock orbit's true 3-D separation (None for H0)."""
    if hyp.startswith("H0"):
        return None
    name, foot = hyp.split("_", 1)
    a0 = H.FOOT[foot]
    Mt = (c["M1_msun"] + c["M2_msun"]) * MSUN
    r3 = r3d_of(c, pool, oi)
    if name in ("T", "H1a"):
        ginf = H.T_F[foot] if name == "T" else H1A
        return wbp.gamma_of_y(G * Mt / r3 ** 2 / a0, ginf, wbp.y_extN(a0))
    if name == "H2":
        B = a5()["B_M1"](foot, r3, Mt, None, avg=True)
        return np.sqrt(np.maximum(B, 0.0))
    raise ValueError(hyp)


def hyp_fpm(hyp):
    return float(hyp.split("_f")[1]) if hyp.startswith("H0") and "_f" in hyp else 1.0


def hyp_foots(hyp):
    return FOOTS if hyp.startswith("H0") else (hyp.split("_", 1)[1],)


# ---------------------------------------------------------------- realisations (globals shared by fork)
GL = {}


def _gamma_or_nan(gN, vt, f, frng, m):
    """the frozen fit; NaN if it cannot fit this subset (lead, D-CS1-L04: the 655 pairs removed by cut 11/12 are too few for
    the frozen grid's Delta-chi2 <= 1 band in some realisations; their gamma feeds no word, G-pos reads r_b only)."""
    try:
        return H.gamma_fit(gN, vt, f, frng, m)[:2]
    except ValueError:
        return (float("nan"), float("nan"))


def realisation(k):
    c, star, pool, subsets, hyps = GL["c"], GL["star"], GL["pool"], GL["subsets"], GL["hyps"]
    seed0 = GL.get("seed0", SEED0)
    n = len(c["sep_kAU"])
    rng = np.random.default_rng(seed0 + k)
    oi = nz.draw_orbits(pool, c["sep_kAU"], rng)
    z1, z2 = rng.standard_normal((n, 3)), rng.standard_normal((n, 3))
    rng.standard_normal((2, n))                          # DR4NZ1's mass-scatter draws, kept for stream parity (unused)
    zv = rng.standard_normal((n, 3))
    persp = systemic_draw(c["l_gal"], c["b_gal"], c["d_pc"], zv)
    frng = np.random.default_rng(GL.get("fit_seed0", FIT_SEED0) + k)
    out = {}
    for vi, hyp in enumerate(hyps):
        noP = hyp.endswith("_noP")
        hb = hyp[:-4] if noP else hyp
        if GL.get("select", SELECT_DEFAULT):
            srng = np.random.default_rng([seed0 + k, 77, vi])
            sk, vt, gN, sel_info = conditioned_sky(c, star, GL["L1"], GL["L2"], pool, oi, z1, z2, zv, hyp_fpm(hb), hb, not noP, srng, GL["dwin"])
        else:
            sk, vt, gN = mock_obs(c, star, GL["L1"], GL["L2"], oi, pool, z1, z2, fpm=hyp_fpm(hb), boost=boost_of(hb, c, pool, oi),
                                  persp=None if noP else persp)
            sel_info = None
        res = {"_sel": sel_info}
        for sn, m in subsets.items():
            r = {"rb": H.rb_stat(sk, vt, m), "gamma": {}}
            for f in hyp_foots(hb):
                if f in GL.get("fit_foots", FOOTS):
                    r["gamma"][f] = _gamma_or_nan(gN, vt, f, frng, m)
            if hb == "H0_f1.0" and GL.get("rungs", True):
                r["rungs"] = {}
                for rn, rm in GL["rung_masks"].items():
                    mm = m & rm
                    rr = {"rb": H.rb_stat(sk, vt, mm, nmin=RUNG_NMIN)["wmean"] - H.rb_stat(sk, vt, m, nmin=RUNG_NMIN)["wmean"], "gamma": {}}
                    for f in FOOTS:
                        rr["gamma"][f] = _gamma_or_nan(gN, vt, f, frng, mm)[0] - r["gamma"][f][0]
                    r["rungs"][rn] = rr
            res[sn] = r
        out[hyp] = res
    return out


SELECT_DEFAULT = True                    # DEPARTURES D-CS1-25: mock skies conditioned on the builder's noise / velocity cuts


def _agg(vals):
    v = np.asarray(vals, float)
    return dict(mean=float(np.mean(v)), sd=float(np.std(v, ddof=1)) if len(v) > 1 else 0.0, n=int(len(v)))


def aggregate(raw, hyps, subsets):
    P = {}
    sel = [r[h]["_sel"] for r in raw for h in hyps if r[h].get("_sel")]
    if sel:
        P["_selection"] = dict(mean_redrawn=float(np.mean([x["n_redrawn"] for x in sel])), max_unresolved=int(max(x["n_unresolved"] for x in sel)),
                               mean_iters=float(np.mean([x["iters"] for x in sel])))
    for sn in subsets:
        S = {"gamma": {}, "rb": {}, "rb_bins": {}, "rungs": {}}
        for hyp in hyps:
            hb = hyp[:-4] if hyp.endswith("_noP") else hyp
            S["gamma"][hyp] = {f: _agg([r[hyp][sn]["gamma"][f][0] for r in raw]) for f in hyp_foots(hb) if f in raw[0][hyp][sn]["gamma"]}
            S["rb"][hyp] = _agg([r[hyp][sn]["rb"]["wmean"] for r in raw])
            S["rb_bins"][hyp] = np.nanmean(np.array([r[hyp][sn]["rb"]["rb"] for r in raw], float), 0).tolist()
            if hyp == "H0_f1.0" and "rungs" in raw[0][hyp][sn]:
                for rn in raw[0][hyp][sn]["rungs"]:
                    S["rungs"][rn] = {"gamma": {f: _agg([r[hyp][sn]["rungs"][rn]["gamma"][f] for r in raw]) for f in FOOTS},
                                      "rb": _agg([r[hyp][sn]["rungs"][rn]["rb"] for r in raw])}
        S["n_pairs"] = int(subsets[sn].sum())
        P[sn] = S
    return P


def run(c, star, subsets, hyps, R=R_DEFAULT, nproc=4, seed0=SEED0, fit_seed0=FIT_SEED0, rungs=True, log=print, select=None, dwin=(250.0, 500.0),
        fit_foots=FOOTS):
    """per-pair predictions: returns the aggregated dict (and the raw per-realisation list)."""
    H.models(); H.dp8_model()
    if any(h.startswith("H2") for h in hyps):
        for f in FOOTS:
            a5()["solver_m1"](f)
    if "pool" not in GL:
        GL["pool"] = nz.orbit_pool(nz.NPOOL, np.random.default_rng(POOL_SEED))
    GL.update(c=c, star=star, subsets=subsets, hyps=list(hyps), seed0=seed0, fit_seed0=fit_seed0, rungs=rungs,
              select=SELECT_DEFAULT if select is None else bool(select), dwin=tuple(dwin), fit_foots=tuple(fit_foots),
              L1=nz.chol(star, "1"), L2=nz.chol(star, "2"),
              rung_masks={"V1 R_chance < 0.001": c["R_chance"] < 0.001, "V2 sep 3-20 kAU": (c["sep_kAU"] >= 3.0) & (c["sep_kAU"] < 20.0)})
    t0 = time.time()
    raw = []
    if nproc > 1:
        with mp.get_context("fork").Pool(nproc) as Pp:
            for i, x in enumerate(Pp.imap(realisation, range(R))):
                raw.append(x)
                if (i + 1) % 16 == 0:
                    log(f"    realisation {i + 1}/{R} ({time.time() - t0:.0f} s)")
    else:
        raw = [realisation(k) for k in range(R)]
    return aggregate(raw, hyps, subsets), raw


def derived(S, f, zwidth=None):
    """the section 1-2 reference numbers of one sample and footing from an aggregated prediction dict."""
    fn = "H0_f1.5" if (zwidth is not None and zwidth > 1.15) else "H0_f1.3"
    g0, gn = S["gamma"]["H0_f1.0"][f], S["gamma"][fn][f]
    gT = S["gamma"][f"T_{f}"][f]
    r0, rn, rT = S["rb"]["H0_f1.0"], S["rb"][fn], S["rb"][f"T_{f}"]
    out = dict(foot=f, a0=H.FOOT[f], T_inf=H.T_F[f], H1a_inf=H1A,
               gamma_N=g0["mean"], gamma_N_sd=g0["sd"], T_prime=gT["mean"], T_prime_sd=gT["sd"],
               sigma_noise_gamma=abs(gn["mean"] - g0["mean"]), noise_variant=fn,
               rb_N=r0["mean"], rb_N_sd=r0["sd"], rb_T=rT["mean"], rb_T_sd=rT["sd"], sigma_noise_rb=abs(rn["mean"] - r0["mean"]))
    out["rung_sd"] = {rn: {"gamma": rr["gamma"][f]["sd"], "rb": rr["rb"]["sd"], "gamma_mean": rr["gamma"][f]["mean"], "rb_mean": rr["rb"]["mean"]}
                      for rn, rr in S.get("rungs", {}).items()}
    for nm in ("H1a", "H2"):
        k = f"{nm}_{f}"
        if k in S["gamma"]:
            out[nm] = S["gamma"][k][f]["mean"]; out[nm + "_sd"] = S["gamma"][k][f]["sd"]
            out["rb_" + nm] = S["rb"][k]["mean"]; out["rb_" + nm + "_sd"] = S["rb"][k]["sd"]
    return out


def nss_off_shift_sd(*a, **k):
    """HOOK (criteria section 2, recipe (b')): realisation SD of the NSS-off rung's shift under H0.  Needs the shell's NSS-off
    catalogue (base pairs plus the pairs the NSS screen removed, s < 30 kAU) and its stars' error columns: mock the union with
    run(..., subsets={'union': all, 'base': in_base}) and take the SD of gamma(union) - gamma(base) over the realisations.
    validate250 runs it on the 250 pc NSS-off rung as information.  Not filled for the shell until that catalogue exists."""
    raise NotImplementedError("NSS-off rung realisation SD: hook to be filled when the shell's NSS-off catalogue exists")


# ---------------------------------------------------------------- the 250 pc validation
def validate250(nproc=4, R=R_DEFAULT):
    t0 = time.time()
    lines, RES = [], {}
    P = lambda s_: (print(s_, flush=True), lines.append(s_))
    P("DR4CS1 cs1_mocks validation on the 250 pc catalogue's NON-VELOCITY columns (information about the 250 pc sample; no star with "
      "d >= 250 pc is read). " + H.HDR)
    c = read_cols(H.CAT250, NONVEL_COLS)
    assert np.all(c["d_pc"] < 250.0)
    EXT = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract")
    star = load_star_errors(os.path.join(EXT, "stage_A.npz"), os.path.join(EXT, "stage_G_corr_primary.npz"), c["source_id1"], c["source_id2"])
    n = len(c["sep_kAU"])
    zw = plx_z_width(star)
    P(f"  {n} pairs; parallax-pair z width {zw:.3f} (DR4NZ1 D2: 1.073) -> sigma_noise uses {'f = 1.5' if zw > 1.15 else 'f = 1.3'}")
    # (1) identity with DR4NZ1's own f1.0 mock (no perspective) on realisation 0 of DR4NZ1's stream
    GL["pool"] = nz.orbit_pool(nz.NPOOL, np.random.default_rng(POOL_SEED))
    pool = GL["pool"]
    L1, L2 = nz.chol(star, "1"), nz.chol(star, "2")
    rng = np.random.default_rng(nz.SEED0 + 0)
    oi = nz.draw_orbits(pool, c["sep_kAU"], rng); z1, z2 = rng.standard_normal((n, 3)), rng.standard_normal((n, 3)); zm = rng.standard_normal((2, n))
    a1 = nz.mock_observables(c, star, L1, L2, oi, pool, z1, z2, zm, nz.VARIANTS["f1.0"])
    a2 = mock_obs(c, star, L1, L2, oi, pool, z1, z2, fpm=1.0)
    ident = all(np.array_equal(x, y) for x, y in zip(a1, a2))
    a3 = nz.mock_observables(c, star, L1, L2, oi, pool, z1, z2, zm, nz.VARIANTS["f1.3"])
    a4 = mock_obs(c, star, L1, L2, oi, pool, z1, z2, fpm=1.3)
    ident13 = all(np.array_equal(x, y) for x, y in zip(a3, a4))
    a5_ = nz.mock_observables(c, star, L1, L2, oi, pool, z1, z2, zm, nz.VARIANTS["T3"])
    a6 = mock_obs(c, star, L1, L2, oi, pool, z1, z2, fpm=1.0, boost=np.full(n, 1.05))
    identT3 = all(np.array_equal(x, y) for x, y in zip(a5_, a6))
    RES["identity_nz1"] = dict(f1_0=ident, f1_3=ident13, boost_1p05=identT3)
    P(f"  [K-id] mock observables bit-identical to DR4NZ1's mock_observables on its realisation 0: f1.0 {ident}, f1.3 {ident13}, "
      f"constant boost 1.05 (its T3) {identT3}")
    # (2) the velocity model against the 250 pc catalogue's measured systemic motions (published; star 1, catalogue rows only)
    S = np.load(os.path.join(EXT, "stage_A.npz")); sid = S["source_id"]; o = np.argsort(sid)
    k1 = o[np.searchsorted(sid[o], c["source_id1"])]
    vtan_meas = 4.74047 * np.hypot(S["pmra"][k1], S["pmdec"][k1]) * c["d_pc"] / 1000
    rv_meas = S["radial_velocity"][k1]
    zv = np.random.default_rng(1).standard_normal((n, 3))
    mE, mN, vr = systemic_draw(c["l_gal"], c["b_gal"], c["d_pc"], zv)
    vtan_mod = 4.74047 * np.hypot(mE, mN) * c["d_pc"] / 1000
    rms = lambda x: float(np.sqrt(np.nanmean(np.asarray(x, float) ** 2)))
    RES["velocity_model"] = dict(rms_vtan_measured=rms(vtan_meas), rms_vtan_model=rms(vtan_mod), rms_vr_measured=rms(rv_meas),
                                 rms_vr_model=rms(vr), frac_rv_measured=float(np.mean(np.isfinite(rv_meas))),
                                 median_vtan_measured=float(np.median(vtan_meas)), median_vtan_model=float(np.median(vtan_mod)))
    P(f"  [velocity model, information] rms v_tan measured {rms(vtan_meas):.1f} / model {rms(vtan_mod):.1f} km/s; rms v_r measured "
      f"{rms(rv_meas):.1f} (star 1, {100 * np.mean(np.isfinite(rv_meas)):.0f} % with RV) / model {rms(vr):.1f} km/s; median v_tan "
      f"{np.median(vtan_meas):.1f} / {np.median(vtan_mod):.1f} km/s")
    del S
    # (3) R = 64 with the criteria's seeds
    hyps = ["H0_f1.0", "H0_f1.3", "H0_f1.5", "H0_f1.0_noP", "T_canonical", "T_alt", "H1a_canonical", "H1a_alt", "H2_canonical", "H2_alt"]
    subsets = {"R": np.ones(n, bool)}
    P(f"  running R = {R} realisations x {len(hyps)} hypotheses on {nproc} processes ...")
    agg, raw = run(c, star, subsets, hyps, R=R, nproc=nproc, log=P, select=False, dwin=(0.0, 250.0))
    S0 = agg["R"]
    RES["predictions_250pc"] = agg
    # (4) comparison with DR4NZ1's published H0 numbers
    NZ = json.load(open(os.path.join(ROOT, "closure_2026_12_03/DR4NZ1_noise_inflation/nz1_results.json")))
    nzraw = json.load(open(os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/nz1/nz1_raw.json")))["realisations"]
    def nz_stats(var, f=None):
        if f is None:
            v = [H.wmean(r[var]["rb"]["all"], NZ["table"]["all"]["sigma"])[0] for r in nzraw]
        else:
            v = [r[var]["gamma"][f]["all"][0] for r in nzraw]
        return float(np.mean(v)), float(np.std(v, ddof=1)), len(v)
    cmp_rows, ok_all = [], True
    for lab, mine, theirs in (("f1.0 no perspective", "H0_f1.0_noP", "f1.0"), ("f1.0 + perspective", "H0_f1.0", "PERSP")):
        for f in FOOTS + (None,):
            if f is None:
                m_, s_, n_ = S0["rb"][mine]["mean"], S0["rb"][mine]["sd"], S0["rb"][mine]["n"]
                wsig = np.array(NZ["table"]["all"]["sigma"])
                mine_v = [H.wmean(r[mine]["R"]["rb"]["rb"], wsig)[0] for r in raw]
                m2, s2 = float(np.mean(mine_v)), float(np.std(mine_v, ddof=1))
                t_, ts, tn = nz_stats(theirs)
                se = math.sqrt(s2 ** 2 / n_ + ts ** 2 / tn)
                ok = abs(m2 - t_) <= 2 * se
                cmp_rows.append(dict(what=lab, stat="weighted r_b (DATA bin weights, as DR4NZ1)", mine=m2, mine_sd=s2, dr4nz1=t_, dr4nz1_sd=ts, se_diff=se, ok=ok,
                                     mine_mock_weights=m_))
                P(f"  [H0 vs DR4NZ1] {lab:22s} weighted r_b: here {m2:+.5f} (SD {s2:.5f}) | DR4NZ1 {t_:+.5f} (SD {ts:.5f}) | diff {m2 - t_:+.5f}, "
                  f"2 SE {2 * se:.5f} -> {'agree' if ok else 'DIFFER'}   [with the mocks' own bin weights: {m_:+.5f}]")
            else:
                m_, s_, n_ = S0["gamma"][mine][f]["mean"], S0["gamma"][mine][f]["sd"], S0["gamma"][mine][f]["n"]
                t_, ts, tn = nz_stats(theirs, f)
                se = math.sqrt(s_ ** 2 / n_ + ts ** 2 / tn)
                ok = abs(m_ - t_) <= 2 * se
                cmp_rows.append(dict(what=lab, stat=f"gamma {f}", mine=m_, mine_sd=s_, dr4nz1=t_, dr4nz1_sd=ts, se_diff=se, ok=ok))
                P(f"  [H0 vs DR4NZ1] {lab:22s} gamma {f:9s}: here {m_:.4f} (SD {s_:.4f}) | DR4NZ1 {t_:.4f} (SD {ts:.4f}) | diff {m_ - t_:+.4f}, "
                  f"2 SE {2 * se:.4f} -> {'agree' if ok else 'DIFFER'}")
            ok_all &= ok
    RES["H0_vs_DR4NZ1"] = dict(rows=cmp_rows, all_agree=bool(ok_all),
                              note="DR4NZ1 numbers: nz1_raw.json realisations (f1.0 and PERSP), the ones behind nz1_results.json / RESULT.md "
                                   "(gamma 1.0043 / 1.0026 f1.0; 1.0161 / 1.0141 with perspective; weighted r_b +0.0026 / +0.0042)")
    P(f"  [H0 vs DR4NZ1] all agree within 2 SE of the difference: {ok_all}")
    # (5) the 250 pc reference values (information about the 250 pc sample)
    P("  250 pc reference values from these mocks (INFORMATION ABOUT THE 250 pc SAMPLE, not shell predictions):")
    RES["reference_250pc"] = {}
    for f in FOOTS:
        dv = derived(S0, f, zw)
        RES["reference_250pc"][f] = dv
        P(f"    [{f:9s}] gamma_N {dv['gamma_N']:.4f} (SD {dv['gamma_N_sd']:.4f}); T'_f {dv['T_prime']:.4f} (SD {dv['T_prime_sd']:.4f}) for T = "
          f"{H.T_F[f]}; sigma_noise {dv['sigma_noise_gamma']:.4f} ({dv['noise_variant']}); H1a {dv['H1a']:.4f}; H2 {dv['H2']:.4f}")
        P(f"    [{f:9s}] rb_N {dv['rb_N']:+.4f} (SD {dv['rb_N_sd']:.4f}); rb_T {dv['rb_T']:+.4f} (SD {dv['rb_T_sd']:.4f}); sigma_noise(r_b) "
          f"{dv['sigma_noise_rb']:.4f}; rb_H1a {dv['rb_H1a']:+.4f}; rb_H2 {dv['rb_H2']:+.4f}")
    for rn, rr in S0["rungs"].items():
        P(f"    rung {rn:22s} H0 realisation shift: canonical {rr['gamma']['canonical']['mean']:+.4f} +- {rr['gamma']['canonical']['sd']:.4f}, "
          f"alt {rr['gamma']['alt']['mean']:+.4f} +- {rr['gamma']['alt']['sd']:.4f}; r_b {rr['rb']['mean']:+.5f} +- {rr['rb']['sd']:.5f} (mean +- SD)")
    # (6) the NSS-off hook exercised on the 250 pc NSS-off rung (information)
    nss = os.path.join(H.REL, "nss_off_rung_dr4.csv")
    cu = read_cols(nss, NONVEL_COLS)
    keep = cu["sep_kAU"] < 30.0
    cu = {k: v[keep] for k, v in cu.items()}
    base_ids = set(zip(c["source_id1"].tolist(), c["source_id2"].tolist()))
    inb = np.array([(a, b) in base_ids for a, b in zip(cu["source_id1"].tolist(), cu["source_id2"].tolist())])
    assert np.all(cu["d_pc"] < 250.0)
    try:
        stu = load_star_errors(os.path.join(EXT, "stage_A.npz"), os.path.join(EXT, "stage_G_corr_primary.npz"), cu["source_id1"], cu["source_id2"],
                               missing_corr_zero=True)
        P(f"    NSS-off hook: stars without a parallax-pm correlation row (set to 0, information run): {stu['n_corr_missing1']} / {stu['n_corr_missing2']}")
        aggu, rawu = run(cu, stu, {"union": np.ones(len(inb), bool), "base": inb}, ["H0_f1.0"], R=R, nproc=nproc, rungs=False, log=P,
                         select=False, dwin=(0.0, 250.0))
        sh = {f: [r["H0_f1.0"]["union"]["gamma"][f][0] - r["H0_f1.0"]["base"]["gamma"][f][0] for r in rawu] for f in FOOTS}
        shr = [r["H0_f1.0"]["union"]["rb"]["wmean"] - r["H0_f1.0"]["base"]["rb"]["wmean"] for r in rawu]
        RES["nss_off_hook_250pc"] = dict(n_union=int(len(inb)), n_base=int(inb.sum()),
                                         gamma={f: _agg(sh[f]) for f in FOOTS}, rb=_agg(shr))
        P(f"    NSS-off hook on the 250 pc rung (information): {len(inb)} pairs ({int(inb.sum())} base); H0 shift canonical "
          f"{np.mean(sh['canonical']):+.4f} +- {np.std(sh['canonical'], ddof=1):.4f}, alt {np.mean(sh['alt']):+.4f} +- {np.std(sh['alt'], ddof=1):.4f}; "
          f"r_b {np.mean(shr):+.5f} +- {np.std(shr, ddof=1):.5f}")
    except AssertionError as e:
        RES["nss_off_hook_250pc"] = dict(error=str(e))
        P(f"    NSS-off hook on the 250 pc rung: not run ({e})")
    # (7) information: the same reference values from mock skies conditioned on the builder's cuts (D-CS1-25; cut 3 is d < 250 here)
    aggc, rawc = run(c, star, subsets, ["H0_f1.0", "T_canonical", "T_alt"], R=R, nproc=nproc, rungs=False, log=P, select=True, dwin=(0.0, 250.0))
    Sc = aggc["R"]
    RES["reference_250pc_conditioned"] = dict(selection=aggc.get("_selection"), **{f: dict(gamma_N=Sc["gamma"]["H0_f1.0"][f]["mean"], gamma_N_sd=Sc["gamma"]["H0_f1.0"][f]["sd"],
                                                                                         T_prime=Sc["gamma"][f"T_{f}"][f]["mean"], T_prime_sd=Sc["gamma"][f"T_{f}"][f]["sd"],
                                                                                         rb_T=Sc["rb"][f"T_{f}"]["mean"]) for f in FOOTS},
                                                  rb_N=Sc["rb"]["H0_f1.0"]["mean"], rb_N_sd=Sc["rb"]["H0_f1.0"]["sd"])
    P("  [information] the same, mock skies conditioned on the builder's noise / velocity cuts (D-CS1-25; selection " + json.dumps(aggc.get("_selection")) + "):")
    for f in FOOTS:
        q = RES["reference_250pc_conditioned"][f]
        P(f"    [{f:9s}] gamma_N {q['gamma_N']:.4f} (SD {q['gamma_N_sd']:.4f}); T'_f {q['T_prime']:.4f} (SD {q['T_prime_sd']:.4f}); rb_T {q['rb_T']:+.4f}")
    P(f"    rb_N {RES['reference_250pc_conditioned']['rb_N']:+.4f} (SD {RES['reference_250pc_conditioned']['rb_N_sd']:.4f})")
    RES["K_PASS"] = bool(ident and ident13 and identT3 and ok_all)
    P(f"cs1_mocks validation {'PASS' if RES['K_PASS'] else 'FAIL'} (identity and H0 agreement); wall {time.time() - t0:.0f} s. " + H.HDR)
    json.dump(RES, open(os.path.join(HERE, "cs1_mocks_250.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "cs1_mocks_250.out"), "w").write("\n".join(lines) + "\n")
    return 0 if RES["K_PASS"] else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--validate250", action="store_true")
    ap.add_argument("--catalog"); ap.add_argument("--stage-a"); ap.add_argument("--corr"); ap.add_argument("--out")
    ap.add_argument("--subset-cols", default="", help="comma list of 0/1 columns of the non-velocity CSV, each a sample (e.g. in_C1,in_C2)")
    ap.add_argument("--ruwe-col", default="", help="optional pair RUWE_max column: adds the top-RUWE-third subset (G-pos)")
    ap.add_argument("--R", type=int, default=R_DEFAULT); ap.add_argument("--nproc", type=int, default=4)
    ap.add_argument("--no-select", action="store_true", help="DR4NZ1-style mocks, not conditioned on the builder's cuts (D-CS1-25)")
    a = ap.parse_args()
    if a.validate250:
        return validate250(a.nproc, a.R)
    if not (a.catalog and a.stage_a and a.corr and a.out):
        ap.error("need --validate250 or --catalog/--stage-a/--corr/--out")
    extra = [x for x in a.subset_cols.split(",") if x] + ([a.ruwe_col] if a.ruwe_col else [])
    c = read_cols(a.catalog, NONVEL_COLS, extra)
    star = load_star_errors(a.stage_a, a.corr, c["source_id1"], c["source_id2"])
    n = len(c["sep_kAU"])
    subsets = {"R": np.ones(n, bool), "near": c["d_pc"] < 375.0, "far": c["d_pc"] >= 375.0}
    for col in a.subset_cols.split(","):
        if col and col in c:
            subsets[col.replace("in_", "")] = c[col] > 0.5
    if a.ruwe_col and a.ruwe_col in c:
        subsets["ruwe_top_third"] = c[a.ruwe_col] > np.quantile(c[a.ruwe_col], 2 / 3)
    hyps = ["H0_f1.0", "H0_f1.3", "H0_f1.5", "T_canonical", "T_alt", "H1a_canonical", "H1a_alt", "H2_canonical", "H2_alt"]
    agg, _ = run(c, star, subsets, hyps, R=a.R, nproc=a.nproc, select=not a.no_select)
    zw = plx_z_width(star)
    out = dict(catalogue=os.path.basename(a.catalog), catalogue_sha256=H.sha256(a.catalog), R=a.R, seeds=f"{SEED0} + k",
               selection_conditioned=bool(not a.no_select), selection=agg.get("_selection"),
               parallax_z_width=zw, samples=agg, derived={sn: {f: derived(agg[sn], f, zw) for f in FOOTS} for sn in agg if not sn.startswith("_")}, note=H.HDR)
    json.dump(out, open(a.out, "w"), indent=1, default=float)
    print(f"predictions -> {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
