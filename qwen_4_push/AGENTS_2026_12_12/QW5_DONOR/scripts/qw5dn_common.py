#!/usr/bin/env python3
"""QW5_DONOR / scripts/qw5dn_common.py

Shared definitions for lane QW5_DONOR: the read-only record inputs, the record's own
population accounting (run unchanged), the RGK1 layout, the two supply ceilings, and the
frozen candidate table. No dynamics here; every number is a pure function of committed files
named inline.

Read-only everywhere; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import math
import runpy
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
REPO = HERE.parents[3]
SCR = LANE / '_scratch'
SCR.mkdir(exist_ok=True)

TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never "
               "pooled; adopts nothing; changes no gate word.")

# ---- record constants (pinned in SOURCES.md) -------------------------------------------
MSUN = 1.989e30
PC = 3.0856775814913673e16
LOGMB = 10.75
ZG = 0.3
MB = 10.0 ** LOGMB                      # 5.623413251903491e10 M_sun
CHI2_MAX = 73.68263852                  # chi2_48(0.99), the KRR1 line
SHARE = 5.41                            # the fitted cosmic share (FITTED)
CFAC = 1.0 + 1.0 / SHARE                # 1.1848, the record's region accounting
DTA = 11.81                             # turnaround overdensity
SHELL_VOL = (3.5 ** 3) - 1.0            # 41.875, the 1-3.5 x_ta shell in region volumes
FOOTS = ('canonical', 'alt')

# ---- committed inputs ------------------------------------------------------------------
COMP = json.loads((REPO / 'astra_63_push' / 'compensated.json').read_text())
VARIANTS = json.loads((REPO / 'astra_63_push' / 'variants.json').read_text())
FDP1 = json.loads((REPO / 'closure_2026_12_10' / 'FDP1_field_depletion_cost' / 'fdp1.json').read_text())
A2 = json.loads((REPO / 'closure_2026_12_10' / 'FXG11_g11a_fix' / 'fxg11_a2.json').read_text())['A2']
RGK = runpy.run_path(str(REPO / 'closure_2026_11_29' / 'RGK1_kids_stack_rows_adopted_rule'
                        / 'rgk1_layout_eval.py'))
NODES = dict(np.load(REPO / 'closure_2026_11_29' / 'RGK1_kids_stack_rows_adopted_rule'
                     / 'rgk1_layout.npz'))
NODE_I = int(np.argmin(abs(NODES['LMG'] - LOGMB)))
NODE_J = int(np.argmin(abs(NODES['ZG'] - ZG)))
FOOT_IX = {'canonical': 0, 'alt': 1}
VAR_IX = {'c': 0, 'm': 1, 'p': 2}

X = {f: float(A2['budget|' + f]['X']) for f in FOOTS}
XTA1 = {f: float(A2['budget|' + f]['xta1']) for f in FOOTS}
BIN_EDGES = np.array(COMP['log10_Mb_edges'], float)     # 10.0, 10.4771, 10.8467, 11.0617, 11.3
ROWS = np.array(COMP['tenths_of_XMb'], float).sum(axis=1) / 10.0    # row sums 1.0, 1.0, 1.0, 0.8


def node_params(footing, variant='c'):
    return RGK['node_params'](NODES, FOOT_IX[footing], VAR_IX[variant], NODE_I, NODE_J)


# ---- the record's own population accounting, run UNCHANGED ------------------------------
def population_run(tag='QW5DN_POP'):
    """Run astra_63_push/population.py unchanged into _scratch (never the repo), load its npz.

    population.py runs fdp1.py's budget prefix through replay.py's save-disabled exec, so no
    record file is written; its only output is the npz named here.
    """
    npz = SCR / 'pop_z03.npz'
    cap = SCR / 'pop.out'
    if npz.exists():
        npz.unlink()                # population.py opens in 'xb' mode; the scratch npz is ours
    r = subprocess.run([sys.executable, '-B', str(REPO / 'astra_63_push' / 'population.py'), str(npz)],
                       cwd=str(REPO), capture_output=True, text=True)
    cap.write_text(r.stdout + r.stderr)
    if r.returncode != 0:
        raise SystemExit('population.py failed (exit %d); see _scratch/pop.out' % r.returncode)
    return dict(np.load(npz)), r.stdout


def mass_fractions():
    """Charge-weighted fractions of the cosmic cold charge at z = 0.3 (raw, vs RHO).

    population.py writes w = W*MTA/RHO per mass grid point; a cut fraction is the sum of w
    above the cut. The record's own printed (F,S) table is reproduced by K4 in the controls.
    """
    global POP_STDOUT
    d, stdout = population_run()
    POP_STDOUT = stdout
    lg = np.asarray(d['canonical0.3'], float)      # the weights (footing-independent)
    lgm = np.asarray(d['canonicallg'], float)
    tot = float(lg.sum())
    def above(c):
        return float(lg[lgm >= c].sum())
    def between(a, b):
        return float(lg[(lgm >= a) & (lgm < b)].sum())
    lgmin = float(A2['budget|canonical']['node_check'][0]['lgMb'])
    out = dict(total_w=tot, lg_min_region=lgmin,
               F_min_region=above(lgmin),          # the record's F = 0.56178
               F_cut10=above(10.0),                # the record's F in Supply.lean = 0.59972
               S=between(BIN_EDGES[0], BIN_EDGES[-1]),
               w_ge_11p3=above(11.3), w_ge_11p6=above(11.6), w_ge_12=above(12.0),
               total=1.0)
    out['bins'] = [between(BIN_EDGES[i], BIN_EDGES[i + 1]) for i in range(4)]
    # the FDP1 f = 1 crossings: charge-poor massive regions (f < 1 above these masses)
    f1, fgt1, flt1, frange = {}, {}, {}, {}
    for f in FOOTS:
        aud = FDP1['budget']['K0|' + f]['audit']
        f1[f] = float(aud['Mb_where_f_is_1'])
        fgt1[f] = float(aud['E_from_f_gt_1'])
        flt1[f] = float(aud['E_from_f_lt_1'])
        frange[f] = [float(aud['f_range'][0]), float(aud['f_range'][1])]
    out['f1_crossing'] = f1
    out['f_gt1'] = fgt1
    out['f_lt1'] = flt1
    out['f_range'] = frange
    out['charge_poor_above'] = {f: above(math.log10(f1[f])) for f in FOOTS}
    return out


# ---- the two ceilings and the required addition -----------------------------------------
def ceilings(mf):
    """Universal (LENSING/G11A C2) and selected (Supply.lean) ceilings at z = 0.3."""
    F = float(FDP1['budget']['z|canonical']['rows']['0.3']['F_ta'])
    A = float(FDP1['budget']['z|canonical']['rows']['0.3']['A'])
    return dict(F=F, A=A,
                universal=A / F,
                selected=(1.0 - mf['F_cut10']) / mf['S'],
                all_outside=(1.0 - mf['S']) / mf['S'],
                a_over_S=A / mf['S'])


def m_min(footing):
    """The smaller root of the frozen chi-square polynomial at the KRR1 line (variants.json).

    chi2(m) falls through the line between m = 0 and the smaller root; the record's
    m_min = 0.836789 / 0.787286 is that smaller root.
    """
    a, b, c = [float(x) for x in VARIANTS['c|' + footing]['chi2_polynomial']]
    disc = b * b - 4.0 * a * (c - CHI2_MAX)
    return (-b - math.sqrt(disc)) / (2.0 * a)


def zscan_rows():
    """FDP1's committed z-scan rows (E, A, D) at z = 0 and 0.3, per footing."""
    o = {}
    for f in FOOTS:
        b = FDP1['budget']['z|' + f]
        o[f] = dict(z0={k: float(b['rows']['0'][k]) for k in ('F_ta', 'E', 'A', 'D', 'rho_f')},
                    z03={k: float(b['rows']['0.3'][k]) for k in ('F_ta', 'E', 'A', 'D', 'rho_f')},
                    z_x=b['z_x'], word_time=b['word_time'], word_feasible=b['word_feasible'])
    return o


# ---- the record's own supply theorem arithmetic -----------------------------------------
def supply_clauses(F, S, m=1.0):
    """Supply.lean's three printed clauses, evaluated (not proved here; the Lean file is the record's)."""
    return dict(global_supply=dict(lhs=S * m, rhs=1.0 - F, ok=bool(S * m <= 1.0 - F)),
                summed_volume=dict(lhs=F + SHELL_VOL * S, rhs=DTA, ok=bool(F + SHELL_VOL * S < DTA)),
                local_shell=dict(lhs=m * (DTA - F), rhs=(1.0 - F) * SHELL_VOL,
                                 ok=bool(m * (DTA - F) < (1.0 - F) * SHELL_VOL),
                                 fraction=m * (DTA - F) / ((1.0 - F) * SHELL_VOL)))


def spatial(mf, ceilings_d):
    """Per-volume withdrawal vs the charge available, in the record's uniform-field model.

    Per unit cosmic volume: one four-bin recipient region per (V_reg) with volume fraction
    S/DTA; each withdraws X M_b from its own 1-3.5 x_ta shell of volume 41.875 V_reg. The
    local fair cosmic charge density is (1+1/5.41) X M_b / V_reg (the record's region
    accounting). Shells overlap with multiplicity 41.875*S/DTA.
    """
    f_S = mf['S'] / DTA
    mult = SHELL_VOL * f_S
    # withdrawal per unit volume / fair charge density per unit volume
    w_tot = f_S / CFAC                       # total withdrawal over the fair charge density
    w_out = w_tot / (1.0 - mf['F_cut10'])    # against the outside (donor) charge density
    # per single shell: one debit X M_b against the outside charge inside the shell
    per_shell = 1.0 / ((1.0 - mf['F_cut10']) * SHELL_VOL * CFAC)
    # the record's own local clause (its normalization: m(DTA-F) vs (1-F)*41.875)
    rec_local = 1.0 * (DTA - mf['F_cut10']) / ((1.0 - mf['F_cut10']) * SHELL_VOL)
    return dict(vol_fraction_receivers=f_S, shell_multiplicity=mult,
                withdrawal_over_fair=w_tot, withdrawal_over_outside=w_out,
                per_shell_over_outside=per_shell, record_local_clause=rec_local,
                coverage=(mf['F_cut10'] + SHELL_VOL * mf['S']) / DTA)


# ---- the RGK1 layout: the K3 debit-shell stock ------------------------------------------
def shell_stock(footing, variant='c'):
    p = node_params(footing, variant)
    x = float(p['xta'])
    m35 = float(RGK['M3'](p, np.array([3.5 * x]))[0])
    m10 = float(RGK['M3'](p, np.array([1.0 * x]))[0])
    return dict(M3_3p5=m35, M3_1p0=m10, stock=m35 - m10, x_ta=x, x_set=float(p['xset']))


def json_dump(path, obj):
    path.write_text(json.dumps(obj, indent=1, default=float) + '\n')


# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
