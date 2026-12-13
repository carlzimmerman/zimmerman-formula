#!/usr/bin/env python3
"""QW7_TWOFLUID_BOGOLIUBOV / R2 / scripts / r2_harness.py

Loads the committed G11R1 harness exactly as astra_63_push/response.py and replay.py do
(replay.run of closure_2026_12_10/FXG11_g11a_fix/fxg11.py up to its K0 block, which executes
G11R1's prefix = GLX1's prefix of ISO1's build; sha256 pins checked by replay.PINS) and exposes:

  model(f, variant, profile)  -> the LIN 60-vector (CENTRAL, a1 neighbours, c_F 0.013, W1 counts)
  grade(vec)                  -> KRR1 grade (B21 data and covariance, 48 points)

`profile` is a factory (f, variant, Mb) -> M(<r) [M_sun, r in Mpc] installed as NS["M3_formB"]
(the only hook replaced). Record files are read-only; nothing is written outside R2/.
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Footings never pooled.
"""
import hashlib
import math
import os
import runpy
import sys
from pathlib import Path

for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'

import numpy as np

HERE = Path(__file__).resolve().parent
R2 = HERE.parent
REPO = HERE.parents[4]
ASTRA = REPO / 'astra_63_push'
TERM = ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
        'adopts nothing; changes no gate word.')

RP = runpy.run_path(str(ASTRA / 'replay.py'), run_name='r2_replay_lib')
for _p, _h in RP['PINS'].items():
    assert hashlib.sha256(_p.read_bytes()).hexdigest() == _h, _p
S = RP['run'](RP['FX'] / 'fxg11.py',
              '# ======================================================================== K0')
assert S['NS']['KA_OK']
NS, node, E, asm, lin, g_krr, NC = (S[k] for k in ('NS', 'node', 'E', 'asm', 'lin', 'g_krr', 'NC'))
shell_frac = S['shell_frac']
GROUPS = list(S['GROUPS'])
FOOTS = ('canonical', 'alt')
VARIANTS = ('c', 'm', 'p')
A0_HARNESS = {f: float(NS['A0'][f]) for f in FOOTS}
G_SI, MSUN, MPC = float(NS['G']), float(NS['MS']), float(NS['MPC'])


def rM_of(f, Mb):
    return NS['rM_Mpc'](Mb, NS['A0'][f])


def model(f, variant, profile):
    """Run the harness with NS['M3_formB'] = profile(f-bound); return the LIN vector (60)."""
    NS['M3_formB'] = lambda ff, Mb, z, k, sup='S1', mult=1.0, t1=False: profile(ff, variant, Mb)
    NS['NCNT'] = NC['W1']
    NS['_cache'].clear()
    try:
        comp = NS['components']('B', f, 3, 'central', 'R6' + variant + 'X')
        return lin(asm(comp, 'a1', 0.013))
    finally:
        NS['_cache'].clear()


def grade(vec):
    g = g_krr(vec)
    return dict(chi2=float(g['chi2']), p=float(g['p']), n=int(g['n']),
                z={k: float(g[k]['nsig']) for k in GROUPS},
                logA={k: float(g[k]['logA']) for k in GROUPS},
                row_pass=bool(g['pass_']))


# ---------------------------------------------------------------- profiles
def body_numbers(f, variant, Mb):
    p = node(f, variant, math.log10(Mb))
    rm = rM_of(f, Mb)
    xta = float(p['xta'])
    Rout = 3.5 * xta * rm                                   # Mpc
    Md = float(E.M3(p, np.array([3.5 * xta]))[0])           # M_b units
    v = math.sqrt(G_SI * Mb * (1.0 + Md) * MSUN / (Rout * MPC)) / 1e3   # km/s
    return dict(p=p, rm=rm, xta=xta, Rout=Rout, Md=Md, X=float(p['X']), v_vir=v)


def record_profile(f, variant, Mb):
    """The record's own layout (C0, rule 6) at the variant's node: Mb (1 + M3)."""
    b = body_numbers(f, variant, Mb)
    p, rm = b['p'], b['rm']
    return lambda r: Mb * (1.0 + E.M3(p, np.asarray(r, float) / rm))


def twofluid_factory(v_c=None, f_force=None, log=None, table=False):
    """(S): M_dark = (1-f) M3 + f M_d,tot min(r/R_out, 1); f = min(1,(v_vir/v_c)^3) or forced."""
    comp = None
    if table:
        import json
        comp = json.loads((ASTRA / 'compensated.json').read_text())

    def prof(f, variant, Mb):
        b = body_numbers(f, variant, Mb)
        if f_force is not None:
            fn = float(f_force)
        else:
            fn = min(1.0, (b['v_vir'] / v_c) ** 3)
        if log is not None:
            log[(f, variant, round(math.log10(Mb), 6))] = (b['v_vir'], fn)
        p, rm, Rout, Md, X, xta = b['p'], b['rm'], b['Rout'], b['Md'], b['X'], b['xta']
        if table:
            cuts = np.array(comp['log10_Mb_edges'])
            j = int(np.searchsorted(cuts, math.log10(Mb), side='right') - 1)
            w = (np.array(comp['tenths_of_XMb'][j], float) / 10.0) if 0 <= j < 4 else np.zeros(5)
            e = np.array(comp['shell_edges'], float) * xta * rm
        else:
            w = None

        def M(r):
            r = np.asarray(r, float)
            m3 = E.M3(p, r / rm)
            dark = (1.0 - fn) * m3 + fn * Md * np.minimum(r / Rout, 1.0)
            if w is not None and np.any(w):
                extra = sum(w[k] * shell_frac(r, e[k], e[k + 1]) for k in range(5) if w[k])
                extra = extra - w.sum() * shell_frac(r, xta * rm, 3.5 * xta * rm)
                dark = dark + X * extra
            return Mb * (1.0 + dark)
        return M
    return prof

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
