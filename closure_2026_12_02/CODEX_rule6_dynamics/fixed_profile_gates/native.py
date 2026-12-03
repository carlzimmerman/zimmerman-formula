"""Load only the lens halo functions from the native analysis and skip its KiDS map I/O."""
import ast
import json
import math
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
RGE = ROOT / 'closure_2026_11_29/RGE1_euclid_lens_rows_adopted_rule'
XJ = ROOT / 'closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface'
SR = ROOT / 'closure_2026_11_10/SRH1_settled_radius_history/srh1_lens.py'
E17 = ROOT / 'closure_2026_11_13/EUC17_mask_aperture_mass_reread'
ONE = ROOT / 'fable52_push/ONE1_counted_once/one1.json'
sys.path[:0] = [str(RGE), str(XJ), str(E17)]
import xj1_lib2 as shells
import rge1_layout as layout
import euc17


def load_functions(filename, names, namespace):
    source = ast.parse(filename.read_text(), filename=str(filename))
    source.body = [node for node in source.body if isinstance(node, ast.FunctionDef) and node.name in names]
    assert {node.name for node in source.body} == set(names)
    exec(compile(source, str(filename), 'exec'), namespace)


def engine(cache=None):
    shells.install()
    tables = shells.X.rec()
    fr = tables['F']
    share = json.loads(ONE.read_text())['foot']
    units = dict(G=6.674e-11, Msun=1.989e30, Mpc=3.0857e22,
                 A0=dict(canonical=9.3603e-11, alt=1.1312e-10))
    ns = dict(np=np, math=math, brentq=brentq, _CZ={}, _HALO={}, FR=fr,
              XP={name: float(row['X']) for name, row in share.items()},
              FB=fr['FB'], hh=fr['h'], hbz=fr['halo_basics_z'], m_nfw=fr['m_nfw'],
              surf_kpc=shells.surf_kpc, rfold_kpc=tables['rfold_kpc'], S=units, **units)
    load_functions(SR, ['Mph','dMph','dm_nfw','conc_z','halo'], ns)
    load_functions(XJ/'xj1_lens3.py', ['fzv','fk','profile_E'], ns)
    layout._NS.update(ns)
    E = layout.import_euc1()
    layout.install(E)
    layout.CFG.update(mode='adopted', fast_ids=layout.membership(), tables=layout.tables(log=lambda s: None, cache=cache))
    return E
