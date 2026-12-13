#!/usr/bin/env python3
"""QW5_G11A_WITNESS / scripts/qw5gw_common.py

Shared definitions for lane QW5_G11A_WITNESS: the read-only record inputs, the carrier
member's field (QW5_INNER_MATCH cells), the record's charge Q_rec, the device surface
numbers (QW5_G0B_SURFACE / QW5_G0B_PHASE), and the unit bridge. No dynamics here.

Every number this module can produce is a pure function of committed files named inline.
Read-only everywhere; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import math
import runpy
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
REPO = HERE.parents[3]
WAVE = REPO / 'qwen_4_push' / 'AGENTS_2026_12_12'

TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never "
               "pooled; adopts nothing; changes no gate word.")

# ---- record constants (pinned in SOURCES.md) -------------------------------------------
C_LIGHT = 2.99792458e8
G_SI = 6.674e-11
MSUN = 1.989e30
PC = 3.0856775814913673e16
MPC = 3.0856775814913673e22
KPC = 1.0e3 * PC
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}     # m/s^2, never pooled
LOGMB = 10.75
ZG = 0.3
MU_PER_MPC = 198.0
CHI2_MAX = 73.68263852                                 # chi2_48(0.99), KRR1 line
GROUPS = ['G100', 'G200', 'G300', 'G1M', 'G3M']
KEYS = ['c|canonical', 'c|alt', 'm|canonical', 'm|alt', 'p|canonical', 'p|alt']

# ---- the record's own frozen numbers (read-only, cited in REPORT) -----------------------
ONE_SHOT = {'c|canonical': 70.591, 'c|alt': 68.409, 'm|canonical': 72.352,
            'm|alt': 71.853, 'p|canonical': 72.916, 'p|alt': 68.451}
SUPPLY = dict(F=0.56178, A=0.43822, m_ceiling=0.78004, m90_fraction=0.86670,
              m_min_fixed={'canonical': 0.836789, 'alt': 0.787286}, z=0.3)
RULE6 = dict(C_law_over_Mb={'canonical': 8.9683, 'alt': 9.8998},
             D3_frozen={'canonical': 0.08570, 'alt': 0.07770},
             delivered_Mb={'canonical': 0.76858, 'alt': 0.76921},
             Q_req_Msun={'canonical': 2.0006e11, 'alt': 2.5246e11},
             P_patch_Msun=3.3459e12, X_share=5.41)
SURFACE = dict(
    R_fold_kpc={'canonical': 3.136827307215016, 'alt': 23.430993638507363},
    Rf_min_kpc={'canonical': 0.8769040969802453, 'alt': 0.850223451379772},
    Rf_max_kpc={'canonical': 25.757241172496922, 'alt': 256.96067172551295},
    C_law_over_Mb={'canonical': 0.10480642219576335, 'alt': 2.3562687121537547},
    D_fold={'canonical': 0.0935316469025393, 'alt': 0.004192728874592202},
    D_bar={'canonical': 0.025495, 'alt': 0.023443},
    D_phase_max={'canonical': 1.0343051186946592, 'alt': 0.9085675305277745},
    n_D_ge_1={'canonical': 1, 'alt': 0},
    Q_fold_Msun={'canonical': 551247302.2289581, 'alt': 555548009.4958191},
    C_fold_Msun={'canonical': 5893698234.602477, 'alt': 132502727009.70996},
    Qreq_fold_Msun={'canonical': -298332958693.37634, 'alt': -171723929918.26886},
    phi_over_c2={'canonical': 3.103850421843337e-07, 'alt': 3.3971576195897735e-07},
    Qreq_over_Mpass={'canonical': -0.08916291727402079, 'alt': -0.05132321492178563},
)

# ---- record inputs ---------------------------------------------------------------------
COMP = json.loads((REPO / 'astra_63_push' / 'compensated.json').read_text())
COMP_RES = json.loads((REPO / 'astra_63_push' / 'compensated_results.json').read_text())
SHELLS = json.loads((REPO / 'astra_63_push' / 'shells.json').read_text())
VARIANTS = json.loads((REPO / 'astra_63_push' / 'variants.json').read_text())
RGK = runpy.run_path(str(REPO / 'closure_2026_11_29' / 'RGK1_kids_stack_rows_adopted_rule'
                        / 'rgk1_layout_eval.py'))
NODES = dict(np.load(REPO / 'closure_2026_11_29' / 'RGK1_kids_stack_rows_adopted_rule'
                     / 'rgk1_layout.npz'))
MEM = json.loads((WAVE / 'QW5_INNER_MATCH' / 'QW5_INNER_MATCH_results.json').read_text())
SURF = json.loads((WAVE / 'QW5_G0B_SURFACE' / 'QW5_G0B_SURFACE_results.json').read_text())
PHASE = json.loads((WAVE / 'QW5_G0B_PHASE' / 'QW5_G0B_PHASE_results.json').read_text())

# the frozen node: log10 Mb = 10.75, z = 0.3
NODE_I = int(np.argmin(abs(NODES['LMG'] - LOGMB)))
NODE_J = int(np.argmin(abs(NODES['ZG'] - ZG)))
FOOT_IX = {'canonical': 0, 'alt': 1}
VAR_IX = {'c': 0, 'm': 1, 'p': 2}


def node_params(footing, variant='c'):
    return RGK['node_params'](NODES, FOOT_IX[footing], VAR_IX[variant], NODE_I, NODE_J)


def mph_units(u):
    """The law's phantom in M_b units, unsoftened: (sqrt(1/4+u^2)-1/2)."""
    u = np.asarray(u, float)
    return np.sqrt(0.25 + u * u) - 0.5


def mph_device(R_kpc, footing, Mb_msun=None):
    """The device's own mph (qw5_surf_lib.py, unchanged): softened Plummer, G in kpc units."""
    G = 4.30091e-6
    EPS = 1.0
    # a0 in (km/s)^2 / kpc: 1 (km/s)^2/kpc = 1e6 m^2 s^-2 / KPC
    a0 = A0[footing] * KPC / 1.0e6
    Mb = 10.0 ** LOGMB if Mb_msun is None else Mb_msun
    R = np.asarray(R_kpc, float)
    gN = G * Mb * R / (R * R + EPS * EPS) ** 1.5
    law = 0.5 * (gN + np.sqrt(gN * gN + 4.0 * gN * a0))
    return R * R * (law - gN) / G


def rM_kpc(footing, variant='c'):
    return float(node_params(footing, variant)['rM']) / KPC


def r3_device_kpc(footing):
    """The device's benchmark R_3: the radius where mph(R) = C_law (mph's own inverse)."""
    c = RULE6['C_law_over_Mb'][footing]
    u = math.sqrt(((2.0 * c + 1.0) ** 2 - 1.0) / 4.0)
    return u * rM_kpc(footing)


def r3_settle_kpc(footing):
    """The record's static-layout junction radius x_set*r_M (RGK1 R3_kpc column)."""
    return float(NODES['R3_kpc'][FOOT_IX[footing], 0, NODE_I, NODE_J])


# ---- the record's charge Q_rec (the compensated table on the record's base M3) ----------
def table_row_for(lg, comp=COMP):
    cuts = np.array(comp['log10_Mb_edges'])
    j = int(np.searchsorted(cuts, lg, side='right') - 1)
    j = min(max(j, 0), len(comp['tenths_of_XMb']) - 1)
    return np.array(comp['tenths_of_XMb'][j], float) / 10.0


def charge_factory(footing, variant='c', lg=LOGMB, comp=COMP):
    """Q_rec(u) and dQ_rec/du (per r_M) for the frozen node, exactly as QW5_INNER_MATCH."""
    p = node_params(footing, variant)
    X = float(p['X'])
    x = float(p['xta'])
    w = table_row_for(lg, comp)
    se = np.array(comp['shell_edges'], float)
    total = float(w.sum()) * X

    def vf(u, a, b):
        u = np.asarray(u, float)
        out = np.zeros_like(u)
        m = (u > a) & (u < b)
        out[m] = (u[m] ** 3 - a ** 3) / (b ** 3 - a ** 3)
        out[u >= b] = 1.0
        return out

    def dvf(u, a, b):
        u = np.asarray(u, float)
        out = np.zeros_like(u)
        m = (u > a) & (u < b)
        out[m] = 3.0 * u[m] ** 2 / (b ** 3 - a ** 3)
        return out

    xset = float(p['xset'])
    xs = float(p['xs'])
    mt = float(p['mt'])
    tt = float(p['t'])
    xta = float(p['xta'])
    Cin = float(p['Cin'])
    CRs = float(p['CRs'])
    mode = int(round(float(p['mode'])))
    if mode != 1:
        raise SystemExit('the frozen node is mode 1; got %r' % mode)

    def CR(u):
        return X * RGK['m_nfw'](np.minimum(np.asarray(u, float), xta) / xs) / mt

    def dCR(u):
        u = np.asarray(u, float)
        out = np.zeros_like(u)
        m = u < xta
        out[m] = X * RGK['dm_nfw'](u[m] / xs) / xs / mt
        return out

    def dM3(u):
        u = np.asarray(u, float)
        inside = u < xset
        out = np.zeros_like(u)
        out[inside] = RGK['dMph'](u[inside])
        out[~inside] = tt * dCR(u[~inside])
        return out

    def M3(u):
        u = np.asarray(u, float)
        return np.where(u <= xset, RGK['Mph'](u), Cin + tt * (CR(u) - CRs))

    def Q(u):
        u = np.asarray(u, float)
        q = M3(u)
        for ww, a, b in zip(w, se[:-1], se[1:]):
            q = q + ww * X * vf(u, a * x, b * x)
        return q - total * vf(u, 1.0 * x, 3.5 * x)

    def dQ(u):
        u = np.asarray(u, float)
        d = dM3(u)
        for ww, a, b in zip(w, se[:-1], se[1:]):
            d = d + ww * X * dvf(u, a * x, b * x)
        return d - total * dvf(u, 1.0 * x, 3.5 * x)

    return dict(Q=Q, dQ=dQ, M3=M3, dM3=dM3, X=X, x_ta=x, w=w, total=total, params=p)


# ---- the member (QW5_INNER_MATCH cells) ------------------------------------------------
def member_cell(key, mem=MEM):
    return mem['cells'][key]


def member_field(key, mem=MEM):
    """C(u), Q(u), p(u) and the densities of the full member, u in r_M.

    u <= u_m: the carrier-first degree-7 pair, C = sum a_k u^k, p = B/(u^2+|B|),
    B = (2 C_u/u - C_uu)/eta^2, Q = C + u^2 p.
    u >  u_m: C = Q - u^2 p is not stored; Q(u) = Q_rec(u) (the construction's own condition).
    The carrier density rho_C is read from the committed C5 numbers; the charge density
    rho_Q = Q_u/(4 pi u^2) is computed here.
    """
    c = member_cell(key, mem)
    coef = np.array(c['c'], float)
    eta = float(c['eta'])
    um = float(c['u_m'])
    cf = charge_factory(key.split('|')[1], key.split('|')[0])

    def inner(u):
        u = np.asarray(u, float)
        C = np.zeros_like(u)
        Cp = np.zeros_like(u)
        Cpp = np.zeros_like(u)
        for k, a in enumerate(coef):
            C = C + a * u ** k
            if k >= 1:
                Cp = Cp + k * a * u ** (k - 1)
            if k >= 2:
                Cpp = Cpp + k * (k - 1) * a * u ** (k - 2)
        with np.errstate(divide='ignore', invalid='ignore'):
            B = (2.0 * Cp / u - Cpp) / eta ** 2
        p = B / (u * u + np.abs(B))
        return C, Cp, Cpp, p, B

    def Q(u):
        u = np.asarray(u, float)
        out = np.empty_like(u)
        m = u <= um
        if np.any(m):
            C, Cp, Cpp, p, B = inner(u[m])
            out[m] = C + u[m] ** 2 * p
        if np.any(~m):
            out[~m] = cf['Q'](u[~m])
        return out

    def dQ(u):
        u = np.asarray(u, float)
        out = np.empty_like(u)
        m = u <= um
        if np.any(m):
            # exact derivative of Q = C + u^2 B/(u^2+|B|) on the branch B != 0
            C, Cp, Cpp, p, B = inner(u[m])
            # dB/du = (2 (C_uu/u - C_u/u^2) - C_uuu)/eta^2; C_uuu from the polynomial
            Cuuu = np.zeros_like(u[m])
            for k in range(3, len(coef)):
                Cuuu = Cuuu + k * (k - 1) * (k - 2) * coef[k] * u[m] ** (k - 3)
            dB = (2.0 * (Cpp / u[m] - Cp / u[m] ** 2) - Cuuu) / eta ** 2
            den = u[m] ** 2 + np.abs(B)
            dp = dB / den - B * (2.0 * u[m] + np.sign(B) * dB) / den ** 2
            out[m] = Cp + 2.0 * u[m] * p + u[m] ** 2 * dp
        if np.any(~m):
            out[~m] = cf['dQ'](u[~m])
        return out

    return dict(Q=Q, dQ=dQ, inner=inner, cell=c, cf=cf)


def member_density(key, u):
    """The member's charge density in M_b per r_M^3: rho_Q = Q_u/(4 pi u^2)."""
    f = member_field(key)
    u = np.asarray(u, float)
    return f['dQ'](u) / (4.0 * math.pi * u * u)


def energy_scales(footing):
    """The record's energy book at the benchmark (QW5_G0B_POST P9)."""
    return dict(phi_over_c2=SURFACE['phi_over_c2'][footing],
                Qreq_over_Mpass=SURFACE['Qreq_over_Mpass'][footing])

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
