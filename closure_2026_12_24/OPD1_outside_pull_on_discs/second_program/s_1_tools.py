"""Shared: discs, SUR1's joint robust fit, the rule for an outside pull."""
import os, sys, importlib.util
_h = os.path.dirname(os.path.abspath(__file__)); EXT = os.path.join(_h, '..', '..', '..', '_external_data', 'opd1b')
_s = importlib.util.spec_from_file_location('sur', os.path.join(_h, '..', '..', 'SUR1_what_a0_follows', 'second_program', 's_1_tools.py'))
sur = importlib.util.module_from_spec(_s); _s.loader.exec_module(sur)
rfs, np, pd, SETS, FOOT, unit, shuffle, Joint, NUM = sur.rfs, sur.np, sur.pd, sur.SETS, sur.FOOT, sur.unit, sur.shuffle, sur.Joint, sur.NUM
BETA, VEXT, CELL, NG, BOX = sur.BETA, sur.VEXT, sur.CELL, sur.NG, sur.BOX
A12 = 1.2e-10
TO_A0 = 87.3 * 1e6 / (3.0857e22 / 0.7) / A12          # flow velocity in km/s -> pull in a0 (straight rule)

def nu(z, e):
    A = e * (1 + e / 2) / (1 + e); h = .5 - A / z; q = (1 + e) / z; r = np.sqrt(h * h + q)
    return np.where(h > 0, h + r, q / (r - h))        # the second form is the same, without loss of figures
def e_m21(p, f=.157): n = f * p; return n / 2 + np.sqrt(n * n / 4 + n)
RULE = {'M21': e_m21, 'A20': lambda p: p, 'N21': lambda p: e_m21(p, .157 / 8)}
def places(d, Dcol='Dm'): return unit(d.ra, d.dec) * (d[Dcol].values * .7)[:, None]
