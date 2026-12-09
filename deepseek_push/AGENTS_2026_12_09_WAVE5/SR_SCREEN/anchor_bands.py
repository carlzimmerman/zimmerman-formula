#!/usr/bin/env python3
"""SR_SCREEN -- anchor bands, read from the committed ALT1 file.

One source of truth: `closure_2026_12_08/ALT1_screen_alternation_g2_g6/alt1.json`.
The bands are the frozen ALT1 bands used by HALI2; this module reproduces them
independently and can be checked against HALI2.screen_search.load_anchors().

Two P4 readings (ALT1 section 5):
  G6    P4 is NEWTON  -> SCREEN, S >= 0.98   (reading a, the primary one: the
        only 5/5 object known, HALI2's 4-parameter band-pass, passes this way)
  P4R1  P4 is LAW     -> BOOST,  S <= 0.02   (reading b, the corner; this is what
        the WAVE5 brief's literal "Pal 4 <= 0.02" describes)

Footings are never pooled.  kappa = 1/2 and 5.41 remain FITTED.  No network.
"""
import functools
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
ALT1 = os.path.join(ROOT, 'closure_2026_12_08', 'ALT1_screen_alternation_g2_g6', 'alt1.json')

A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
XE = {'canonical': (0.0747, 0.0923, 0.1346), 'alt': (0.0678, 0.0836, 0.1178)}
G_WB = 1.9e-10                 # SS and WB share the actual field (CQ1 primary)
G_DW = (3.333e-12, 3.617e-11)  # D10 g_mw over E_lo..E_hi
G_SP_ENV = (3.3e-12, 1.9e-10)  # SP has no field on record -> envelope (NE)
X_E_LO, X_E_HI = 0.0747, 0.1346


@functools.lru_cache(maxsize=None)
def _bands_raw(footing):
    d = json.load(open(ALT1))
    return d['footings'][footing]['bands']


@functools.lru_cache(maxsize=None)
def anchor_bands(footing='canonical', p4_state=1):
    """Return the five frozen anchor bands.

    state 1 = SCREEN (S >= 0.98), state 0 = BOOST (S <= 0.02).
    glo == ghi for the one-dimensional bands (SS, WB) which sit at one field.
    """
    b = _bands_raw(footing)
    a0 = A0[footing]
    xe = XE[footing]
    p4g = [x * a0 for x in xe]
    rows = [
        ('SS', 1, b['SS'], (G_WB, G_WB)),
        ('WB', 0, b['WB'], (G_WB, G_WB)),
        ('P4', int(p4_state), b['P4'], (min(p4g), max(p4g))),
        ('DW', 0, b['DW_MW'], G_DW),
        ('SP', 0, b['SP'], G_SP_ENV),
    ]
    out = []
    for name, state, band, ge in rows:
        out.append(dict(name=name, state=state,
                        ulo=math.log10(band['T'][0]), uhi=math.log10(band['T'][1]),
                        glo=math.log10(ge[0]), ghi=math.log10(ge[1]),
                        T=(band['T'][0], band['T'][1]), g_ext=tuple(ge)))
    return tuple(out)


def band_dict(footing='canonical', p4_state=1, nu=25, ng=5):
    """Sample grids for a band set: u (5,nu) and g (5,nu,ng)."""
    import numpy as np
    A = anchor_bands(footing, p4_state)
    U = np.stack([np.linspace(a['ulo'], a['uhi'], nu) for a in A])
    G = np.stack([np.linspace(a['glo'], a['ghi'], ng) for a in A])
    G = np.broadcast_to(G[:, None, :], (5, nu, ng))
    return A, U, G


def flat_anchor_points(footing='canonical', p4_state=1, nu=25, ng=5):
    """(n,3) array of (u, g, target) covering the anchor bands, for PySR."""
    import numpy as np
    A, U, G = band_dict(footing, p4_state, nu, ng)
    rows = []
    for k, a in enumerate(A):
        for i in range(U.shape[1]):
            gs = np.linspace(a['glo'], a['ghi'], ng) if a['ghi'] > a['glo'] else np.array([a['glo']])
            for g in gs:
                rows.append((U[k, i], g, float(a['state'])))
    return np.asarray(rows)


def band_strings(footing='canonical', p4_state=1):
    A = anchor_bands(footing, p4_state)
    return [(a['name'], 'SCREEN' if a['state'] else 'BOOST',
             round(a['ulo'], 4), round(a['uhi'], 4), round(a['glo'], 4), round(a['ghi'], 4))
            for a in A]


if __name__ == '__main__':
    for foot in ('canonical', 'alt'):
        for p4s in (1, 0):
            print(f"--- {foot}  P4 state {'SCREEN(G6)' if p4s else 'BOOST(P4R1)'}")
            for row in band_strings(foot, p4s):
                print("   %-3s %-6s u=[%8.4f,%8.4f]  g=[%8.4f,%8.4f]" % row)
