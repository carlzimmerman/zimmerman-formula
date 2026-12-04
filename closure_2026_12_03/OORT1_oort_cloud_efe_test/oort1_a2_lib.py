#!/usr/bin/env python3
"""OORT1 Amendment A2: the discovery-sky selection (twin T5), the control bound B and the A2 word rule, as functions.

The four functions below are copied VERBATIM from oort1_a2_forecast.py (committed with the A2 draft, c00299859b), which
cannot be imported (its module body runs the forecast). oort1_data_code.py checks at run time, with ast, that each
function's source here is identical to the one in oort1_a2_forecast.py, and refuses to run otherwise.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import oort1_common as C
import oort1_stats as S

AP, NN = "ANISOTROPY AS PREDICTED BY THE UNSCREENED LAW", "NO ANISOTROPY BEYOND THE NEWTONIAN TIDE"
SD = "UNSCREENED-LAW SIZE DISFAVOURED"


def select_ds(aph, rng, k=1.0, plane=0.0):
    """Discovery-sky selection (A2 twin T5, PROVISIONAL shape) on the perihelion direction, two discovery eras.
    Era 1 (half the comets, before the large surveys): favours the north and low ecliptic latitude; south of
    dec -40 deg suppressed. Era 2 (half, survey era): weaker north bias. k scales these amplitudes (1 nominal,
    2 strong). plane: fraction of comets lost when the perihelion direction lies at |b| < 15 deg (Galactic-plane
    discovery deficit, both eras; applied to the perihelion direction itself, the worst case)."""
    per = -aph
    beta = np.arcsin(np.clip(S.gal_to_ecl(per)[:, 2], -1, 1))
    sdec = np.einsum("ij,jk->ik", per, C.R_EQ2GAL)[:, 2]
    era1 = rng.uniform(size=len(per)) < 0.5
    a_dec = np.where(era1, min(0.6 * k, 0.95), min(0.25 * k, 0.95))
    a_ecl = np.where(era1, 0.6 * k, 0.3 * k)
    s = (1 + a_ecl * np.cos(beta) ** 2) * (1 + a_dec * sdec)
    s = s * np.where(era1 & (sdec < np.sin(np.radians(-40))), max(1 - 0.45 * k, 0.05), 1.0)
    if plane > 0:
        s = s * np.where(np.abs(per[:, 2]) < np.sin(np.radians(15)), 1 - plane, 1.0)
    return rng.uniform(size=len(s)) < s / s.max()


def mock_ds(tpl, n, rng, k=1.0, plane=0.0, c=0.0):
    """As oort1_stats.mock, with select_ds in place of the frozen select; tpl None = isotropic sky."""
    out, need = [], n
    while need > 0:
        m = 6 * need + 50
        nc = m if tpl is None else rng.binomial(m, c)
        parts = [C.random_unit(nc, rng)] + ([] if tpl is None else [tpl.draw(m - nc, rng)])
        a = np.concatenate(parts)
        rng.shuffle(a)
        a = a[select_ds(a, rng, k, plane)]
        out.append(a[:need]); need -= len(a[:need])
    return np.concatenate(out)


def bound_B(rng, k, plane, n_ctrl):
    """A2 control: dynamically old comets of the same export (isotropic sky here) through the same selection.
    B = max(0, V_ctrl + 2 sigma_ctrl): one-sided bound on the Galactic-latitude selection bias of V."""
    a = mock_ds(None, n_ctrl, rng, k, plane)
    V, _, se = S.V_stat(a)
    return max(0.0, V + 2 * se)


def word_a2(V, s, VN, VU, B):
    """A2 reading, frozen words and thresholds. A Galactic-plane discovery deficit can only RAISE V, so the
    selection-free value lies in [V - B, V]. AP: from V as measured (frozen rule). NN / SD: only if the frozen
    condition holds over the whole interval: NN if dU(V - B) >= 3, dNlo(V - B) >= -2 and dNhi(V) <= 2; SD if
    dU(V - B) >= 3 (not NN), or dU(V) <= -3. Otherwise UNDECIDED. B = None (control too small): NN / SD not
    available."""
    wv = S.word(V, s, VN, VU)
    if wv[0] == AP:
        return AP, wv
    if B is None:
        return "UNDECIDED", wv
    dU_lo, dU_hi = (V - B - VU) / s, (V - VU) / s
    dNlo_lo, dNhi_hi = (V - B - (1 - S.C_MAX) * VN) / s, (V - VN) / s
    if dU_lo >= 3:
        return (NN if (dNlo_lo >= -2 and dNhi_hi <= 2) else SD), wv
    if dU_hi <= -3:
        return SD, wv
    return "UNDECIDED", wv
