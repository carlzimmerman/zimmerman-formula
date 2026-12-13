#!/usr/bin/env python3
"""QW5_LENS_Q2 · shared machinery.

The F2K34 `q2 < 0` witness of QW5_Q2NEG (commit 2b36579c6f) re-constructed by the committed QW5_Q2NEG
construction, imported READ-ONLY; the record's exact line-of-sight projection and ESD, the same-Lambda
background and the read-only SLACS / X-COP readers of QW5_MEMBER_VS_LENS (criteria 19349cbf6b), imported
READ-ONLY so the estimator is the same object the q2 = 0 member was taken to (control B).

No fitted parameter anywhere.  Record inputs are read-only; no network; repo-relative paths only.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
REPO = HERE.parents[3]
Q2DIR = LANE.parent / 'QW5_Q2NEG' / 'scripts'
KVDIR = LANE.parent / 'QW5_MEMBER_VS_LENS' / 'scripts'
sys.path.insert(0, str(Q2DIR))
sys.path.insert(0, str(KVDIR))
import qw5q2_common as Q2          # noqa: E402  (read-only sibling construction)
import qw5mvl_common as K          # noqa: E402  (read-only frozen estimator + data readers)

# ------------------------------------------------------------------ constants (the record's; SRH1R)
G_SI, C_LIGHT, MSUN, KPC, MPC = K.G_SI, K.C_LIGHT, K.MSUN, K.KPC, K.MPC
GPC = K.GPC
A0 = K.A0
FOOTINGS = K.FOOTINGS
VARIANTS = K.VARIANTS
KEYS = K.KEYS
GEOM = K.GEOM
DEFF, LPATH = K.DEFF, K.LPATH
MU_BENCH = K.MU_BENCH
LOG10_MB, Z = K.LOG10_MB, K.Z
UM_FRAC, UIN_FRAC, X_DON = K.UM_FRAC, K.UIN_FRAC, K.X_DON
SHELL_EDGES = np.asarray(K.SHELL_EDGES, float)
DONOR_EDGES = K.DONOR_EDGES
FOBS = {'Chabrier': 0.605, 'Salpeter': 0.310}
IMFS = ('Chabrier', 'Salpeter')
LM = {'Chabrier': 'lMc', 'Salpeter': 'lMs'}
FROZEN_KBG = {'canonical': -2.3215000734e-02, 'alt': -3.3905328634e-02}
FROZEN_XCOP_R = {'canonical': 1.6448, 'alt': 1.5153}

# ------------------------------------------------------------------ frozen sibling inputs (read-only)
Q2NEG = json.loads((LANE.parent / 'QW5_Q2NEG' / 'QW5_Q2NEG_results.json').read_text())
WIT = Q2NEG['witness_table']
DEEP = Q2NEG['exact_class_member']['table']
MVL = json.loads((LANE.parent / 'QW5_MEMBER_VS_LENS' / 'QW5_MEMBER_VS_LENS_results.json').read_text())
MVL_SLACS = MVL['SLACS']['f_DM']
MVL_XCOP = MVL['XCOP']['P5']
SLX1_FPRED = {'canonical|Chabrier': 0.2522780581085972, 'canonical|Salpeter': 0.17734625829446565,
              'alt|Chabrier': 0.27984219463097515, 'alt|Salpeter': 0.1999284537977532}


# ------------------------------------------------------------------ the witness member
def make_member(variant, footing, q2=-0.02, knot='K34', family='F2K34'):
    """Re-construct a QW5_Q2NEG member with the committed read-only construction."""
    cell = Q2.Cell(variant, footing)
    basis = Q2.Basis('spline', cell, Q2.KNOTS[knot], grid=cell.grid_inner)
    mem = Q2.linear_member(cell, basis, q2, family)
    return cell, basis, mem


def qu_spline(mem, u):
    """dQ/du of the carrier-first inner charge Q = C + u^2 B/(u^2+|B|), B = (2 C_u/u - C_uu)/eta^2,
    analytic from the spline derivatives up to C_uuu (quintic B-splines are C^4, so Qu is continuous)."""
    u = np.asarray(u, float)
    with np.errstate(all='ignore'):
        C, Cp, Cpp = mem.basis.arrays(mem.b, grid=u)
        C3 = np.nan_to_num(mem.basis.M(u, 3) @ mem.b)
        eta2 = mem.cell.eta ** 2
        B = (2.0 * Cp / u - Cpp) / eta2
        Bu = ((2.0 * Cpp / u - 2.0 * Cp / u ** 2) - C3) / eta2
        D = u * u + np.abs(B)
        Du = 2.0 * u + np.sign(B) * Bu
        p = B / D
        Qu = Cp + 2.0 * u * p + u * u * (Bu * D - B * Du) / D ** 2
    return np.nan_to_num(Qu)


def profile_of(cell, mem):
    """Bundle the FULL member (inner F2K34 piece + record charge on [u_m, 3.5 x_ta]) as the profile dict
    the frozen estimator consumes: Q, Qu analytic, umax, knots (the estimator's quadrature splits)."""
    um, U, x = mem.join, cell.U, cell.x
    Q_rec, Qu_rec, shells, total = K.charge_factory(cell.params, x)
    p = cell.params

    def Q(u):
        u = np.asarray(u, float)
        out = np.empty_like(u)
        m = u < um
        if np.any(m):
            out[m] = mem.derive(u[m])['Q']
        if np.any(~m):
            out[~m] = Q_rec(u[~m])
        return out

    def Qu(u):
        u = np.asarray(u, float)
        out = np.empty_like(u)
        m = u < um
        if np.any(m):
            out[m] = qu_spline(mem, u[m])
        if np.any(~m):
            out[~m] = Qu_rec(u[~m])
        return out

    inner_knots = mem.basis.knots[(mem.basis.knots > 0) & (mem.basis.knots < 1.0)] * um
    knots = np.unique(np.concatenate([[1e-8, um, float(p['xset'])], SHELL_EDGES * x,
                                      np.asarray(DONOR_EDGES, float) * x, [x, U], inner_knots]))
    knots = knots[(knots > 0) & (knots <= U)]
    return dict(Q=Q, Qu=Qu, umax=float(U), knots=knots, cell=cell, mem=mem, um=um, u1=cell.u1, x_ta=x,
                eta=cell.eta, rM=float(p['rM']), Mb=10.0 ** LOG10_MB, a0=cell.a0, Q_rec=Q_rec,
                Qu_rec=Qu_rec, params=p)


def profile_stored(variant, footing):
    """The committed q2 = 0 member of QW5_INNER_MATCH, read exactly as QW5_MEMBER_VS_LENS read it."""
    return K.member_stored(variant, footing)


def obs(prof, uR, Mb, rM, a0):
    """The frozen estimator at u_R, with m2d evaluated once and reused (identical numbers)."""
    m2 = K.m2d_dim(prof, uR)
    return K.lens_observables(prof, uR, Mb, rM, a0, m2d=m2)


def f_dm(prof, uR):
    m2 = K.m2d_dim(prof, uR)
    return m2 / (1.0 + m2)


# ------------------------------------------------------------------ SLACS / X-COP blocks
def slacs_f(prof, footing, imf, S=None):
    """Per-lens f_DM(<R_E) with the same IMF on both sides."""
    if S is None:
        S, _ = K.slacs_lenses()
    uE = np.array([d['RE'] * K.KPC / K.r_M(10 ** d[LM[imf]], footing) for d in S])
    fv = np.array([f_dm(prof, u) for u in uE])
    return dict(f=fv, u_E=uE, median=float(np.median(fv)),
                p16=float(np.percentile(fv, 16)), p84=float(np.percentile(fv, 84)),
                uE_median=float(np.median(uE)), uE_min=float(uE.min()), uE_max=float(uE.max()))


def slacs_einstein_block(prof, footing, imf, S=None):
    """Lens-median Sigma_dark, Sigma_bar, DeltaSigma, kappa, f_DM at each lens's own Einstein radius."""
    if S is None:
        S, _ = K.slacs_lenses()
    vals = dict(Sigma_dark=[], Sigma_bar=[], DeltaSigma=[], kappa_member=[], kappa_exc=[],
                f_DM=[], DS_accel=[], R_E=[])
    for d in S:
        Mb = 10.0 ** d[LM[imf]]
        rM = K.r_M(Mb, footing)
        uE = d['RE'] * K.KPC / rM
        o = obs(prof, uE, Mb, rM, A0[footing])
        vals['Sigma_dark'].append(o['Sigma_Msun_kpc2'])
        vals['Sigma_bar'].append(o['Sigma_bar_Msun_kpc2'])
        vals['DeltaSigma'].append(o['DS_Msun_kpc2'])
        vals['kappa_member'].append(o['kappa_member'])
        vals['kappa_exc'].append(o['kappa_exc'])
        vals['f_DM'].append(o['f_DM'])
        vals['DS_accel'].append(o['DS_accel'])
        vals['R_E'].append(d['RE'])
    out = {k: float(np.median(v)) for k, v in vals.items()}
    out['u_E_median'] = float(np.median([d['RE'] * K.KPC / K.r_M(10 ** d[LM[imf]], footing) for d in S]))
    return out


def xcop_block(prof, footing):
    """Per-cluster member mass at R500 and the frozen R_member = M_obs/M_member."""
    rows = K.xcop_rows(footing)
    out = []
    for p in rows:
        Mb = float(p['Mb_tot'])
        rM = K.r_M(Mb, footing)
        u = float(p['r_kpc']) / (rM / K.KPC)
        q = float(prof['Q'](np.array([u]))[0])
        mph = float(K.Mph(u))
        Mobs = float(p['R']) * (1.0 + mph)
        out.append(dict(name=p['name'], R500_kpc=float(p['r_kpc']), Mb=Mb, R_data=float(p['R']),
                        u_500=u, Q_member=q, Mph=mph, M_member_over_Mb=1.0 + q,
                        M_obs_over_Mb=Mobs, R_member=Mobs / (1.0 + q),
                        M_req_over_Mb=float(p['R']) - 1.0))
    med = float(np.median([r['R_member'] for r in out]))
    return dict(rows=out, median_R_member=med)


def classify_slacs(fpred, fobs):
    if abs(fpred - fobs) <= 0.05:
        return 'MATCH'
    if fpred < fobs / 10.0:
        return 'FAIL'
    return 'GAP'


def classify_xcop(Rmed, Rfrozen):
    return 'MATCH' if abs(Rmed - Rfrozen) / Rfrozen <= 0.10 else 'GAP'


# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
