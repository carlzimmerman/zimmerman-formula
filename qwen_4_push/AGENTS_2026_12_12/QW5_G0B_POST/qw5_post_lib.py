#!/usr/bin/env python3
"""QW5_G0B_POST / qw5_post_lib.py

The device's initial data and the two force laws, extracted read-only for the
twins/controls algebra (S1's rank charge vs the device's label charge). Nothing
here integrates: the runs live in qw5_post_engine.py.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO, "fable52_push", "COL1_clock_collapse"))
sys.dont_write_bytecode = True
import col1_lib as L  # noqa: E402

KD1 = json.load(open(os.path.join(REPO, "closure_2026_11_06", "KD1_unpinned_kq_dust", "kd1.json")))
EPS = 1.0
ZW = 10.0
A_S = 11.3          # CSD1's tuned S-cos share (AMENDMENT A2)
FW = 1.2


def ics(footing, logMb, N=2400):
    s = KD1["footings"][footing]["setting"]
    cos = L.Cosmo(s["h"], s["omega_d"], s["omega_b"])
    a0 = L.a0_of(footing)
    Mb = 10 ** logMb
    nb0 = cos.nbar0
    XM = (Mb / ((4 * math.pi / 3) * nb0)) ** (1 / 3)
    X = np.logspace(math.log10(0.03 * XM), math.log10(15 * XM), N)
    MX = (4 * math.pi / 3) * nb0 * X ** 3
    dM = np.diff(np.concatenate([[0.0], MX]))
    ai = 1 / (1 + ZW)
    H = cos.H_of_a(ai)
    d = np.minimum(A_S * Mb / MX, 0.3)
    r = X / (1 + ZW) * (1 - d / 3)
    v = H * r * (1 - d / 3)
    a = cos.a_of_t(cos.t_of_a(ai))
    bg_a = -(4 * math.pi / 3) * L.G * cos.rhob0 * a ** -3
    bg_b = cos.OL * cos.H0 ** 2
    return dict(footing=footing, logMb=logMb, N=N, cos=cos, a0=a0, Mb=Mb, nb0=nb0, XM=XM,
                X=X, MX=MX, dM=dM, r=r, v=v, bg_a=bg_a, bg_b=bg_b)


def qtot_rank(r, dM):
    """Position-only enclosed charge, the device's own counting convention (self included)."""
    o = np.argsort(r)
    rs, cum = r[o], np.cumsum(dM[o])
    i = np.searchsorted(rs, r, side="right") - 1
    ii = np.clip(i, 0, len(r) - 1)
    return np.where(i >= 0, cum[ii], 0.0)


def qtot_cic(r, dM, ngrid=1201):
    lo, hi = max(float(np.min(r)), 1e-4), float(np.max(r))
    xg = np.logspace(math.log10(lo), math.log10(hi), ngrid)
    dep = np.zeros(len(xg))
    j = np.clip(np.searchsorted(xg, r, side="right") - 1, 0, len(xg) - 2)
    fr = (r - xg[j]) / (xg[j + 1] - xg[j])
    np.add.at(dep, j, dM * (1.0 - fr))
    np.add.at(dep, j + 1, dM * fr)
    return np.interp(r, xg, np.cumsum(dep))


def accel(s, kind, r=None, dM=None):
    """The device's acceleration at t = t_i (the point-baryon ramp is 0 there), with the
    enclosed charge taken from the label ('label': MX_i, always attached to the label),
    the exact rank sum ('rank') or CIC ('cic'). The default state is the initial one."""
    r = s["r"] if r is None else np.asarray(r, float)
    dM = s["dM"] if dM is None else np.asarray(dM, float)
    a0 = s["a0"]
    if kind == "label":
        Q = s["MX"]
    elif kind == "rank":
        Q = qtot_rank(r, dM)
    elif kind == "cic":
        Q = qtot_cic(r, dM)
    else:
        raise ValueError(kind)
    m = Q - (4 * math.pi / 3) * s["nb0"] * r ** 3
    y = np.clip(L.G * m / r ** 2, -0.999999 * a0, 0.999999 * a0)
    U = a0 * y / (a0 - np.abs(y))
    return -L.G * Q / r ** 2 + (s["bg_a"] + s["bg_b"]) * r + U

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
