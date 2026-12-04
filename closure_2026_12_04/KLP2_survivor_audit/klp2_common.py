#!/usr/bin/env python3
"""KLP2 common: the survivors, KLP1's modules imported read-only, tabulated kernels in the forms each grader takes.

Contract: FROZEN_CRITERIA.md (commit 02f65351bd). Information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Rule 6 and P9 stay ADOPTED. Adopts nothing.
Scope: single-kernel QUMOND, no screen, no second field, discretised; AQUAL by the record's solver.

Read-only imports: closure_2026_12_04/KLP1_kernel_linear_programme/{klp1_core, klp1_lp, klp1_pipe, klp1_audit}.py
(klp1_lp @ d5f20180ee, the others @ f5e9ee6172 / d5f20180ee). KLP1's response cache is read; every write goes to this lane's
cache/ (Resp.path is redirected).
"""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
KLP1 = os.path.join(REPO, "closure_2026_12_04", "KLP1_kernel_linear_programme")
CACHE = os.path.join(HERE, "cache")
os.makedirs(CACHE, exist_ok=True)
sys.path.insert(0, KLP1)
import klp1_core as C  # noqa: E402
import klp1_lp as LP  # noqa: E402

SCOPE = "single-kernel QUMOND, no screen, no second field, discretised; AQUAL by the record's solver"
FOOTER = "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."
GRID = C.Grid()

# survivors: key -> (KLP1 csv column, footing, class, t)
SURV = {
    "S1_B1": ("C_canonical_B1_0.1", "canonical", "B1", 0.10),
    "S1_B2": ("C_canonical_B2_0.1", "canonical", "B2", 0.10),
    "S2_B1": ("C_canonical_B1_0.15", "canonical", "B1", 0.15),
    "S2_B2": ("C_canonical_B2_0.15", "canonical", "B2", 0.15),
    "S3_B1": ("C_alt_B1_0.15", "alt", "B1", 0.15),
    "S3_B2": ("C_alt_B2_0.15", "alt", "B2", 0.15),
}
CONTROLS = {"QB_can_B1": ("B_canonical_B1", "canonical"), "QB_can_B2": ("B_canonical_B2", "canonical")}
KLP1_TABLED = {"S1": dict(P=0.11615, gv=1.0669), "S2": dict(P=0.16000, gv=1.0838), "S3": dict(P=0.16822, gv=1.0831)}


def load_csv():
    d = np.genfromtxt(os.path.join(KLP1, "klp1_survivors.csv"), delimiter=",", names=True)
    cols = {}
    for n in d.dtype.names[1:]:
        cols[n] = np.asarray(d[n], float) - 1.0          # nu - 1 at KLP1's nodes
    # the csv header has dots stripped by genfromtxt ("C_canonical_B1_01"); map back
    return cols


def column(name):
    cols = load_csv()
    key = name.replace(".", "")
    return cols[key]


def nodes_of(nm1):
    return np.asarray(nm1(GRID.y), float)


def nm1_table(v):
    v = np.asarray(v, float)[:GRID.n]
    return lambda y: GRID.eval_table(v, np.asarray(y, float))


def resp(foot, per_dex=16):
    """KLP1's Resp with KLP1's D3 cache loaded and every save redirected into this lane's cache/."""
    R = LP.Resp(foot, per_dex=per_dex)
    R.path = os.path.join(CACHE, os.path.basename(R.path))
    return R


# ------------------------------------------------------------------ AQUAL form of a tabulated kernel: x = y nu(y), mu = y / x
class AqualTable:
    """dense monotone table of (ln x, ln y) for nu given as nu - 1 = nm1(y); 256 points per node segment of KLP1's grid,
    extended to y in [1e-16, 1e16]; where y nu is flat the closure x -> x (1 + 1e-12 k / N) keeps it strictly increasing."""

    def __init__(self, nm1, per_seg=256):
        lo = np.linspace(-16.0, GRID.l10[0], 1201)[:-1]
        mid = np.linspace(GRID.l10[0], GRID.l10[-1], (GRID.n - 1) * per_seg + 1)
        hi = np.linspace(GRID.l10[-1], 16.0, 1201)[1:]
        ly10 = np.concatenate([lo, mid, hi])
        y = 10.0 ** ly10
        x = y * (1.0 + nm1(y))
        N = x.size
        x = np.maximum.accumulate(x) * (1.0 + 1e-12 * np.arange(N) / N)
        self.LX, self.LY = np.log(x), np.log(y)
        self.SL = np.diff(self.LY) / np.diff(self.LX)           # d ln y / d ln x per table interval
        self.nm1 = nm1

    def lny(self, x):
        lx = np.log(np.maximum(np.asarray(x, float), 1e-300))
        out = np.interp(lx, self.LX, self.LY)
        lo = lx < self.LX[0]; hi = lx > self.LX[-1]
        out = np.where(lo, self.LY[0] + 2.0 * (lx - self.LX[0]), out)     # deep tail: x ~ y^(1/2)
        out = np.where(hi, lx, out)                                         # Newtonian: y = x
        return out, lx

    def slope(self, lx):
        k = np.clip(np.searchsorted(self.LX, lx) - 1, 0, self.SL.size - 1)
        s = self.SL[k]
        s = np.where(lx < self.LX[0], 2.0, s)
        s = np.where(lx > self.LX[-1], 1.0, s)
        return s

    def mu(self, x):
        ly, lx = self.lny(x)
        return np.exp(ly - lx)

    def q(self, x):
        ly, lx = self.lny(x)
        return -np.expm1(ly - lx)

    def dq(self, x):
        x = np.maximum(np.asarray(x, float), 1e-300)
        ly, lx = self.lny(x)
        return -np.exp(ly - lx) * (self.slope(lx) - 1.0) / x


def newton_nodes():
    return np.zeros(GRID.n)


def rar_nodes():
    return nodes_of(C.NM1["nu_RAR"])
