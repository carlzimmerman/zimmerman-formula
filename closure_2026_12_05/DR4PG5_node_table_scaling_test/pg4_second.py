#!/usr/bin/env python3
"""DR4PG4 second path: DR4PG3's pg3_second (imported read-only) on this lane's rows.  Its own interpolation, weights,
masses and optimiser are DR4PG3's second path unchanged; this file only (i) sets its taper scale to this lane's tau,
(ii) gives it the row's companion shifts (with the stage-C factor), and (iii) reads every table through a memory map
opened per access (LazyMap) instead of one kept open, so mapped pages do not accumulate.
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg4_lib as L  # noqa: E402
sys.path.pop(0)
sys.path.insert(0, L.PG3)
import pg3_second as S3  # noqa: E402  (read-only)
sys.path.pop(0)


class Tabs4(S3.Tabs):
    def __init__(self, row4):
        S3.TAU = row4.tau
        n, ng, nb, kk = row4.n, L.NG, L.NB, len(row4.nodes)
        super().__init__(row4, L.X0, L.DX, L.NG, L.NB, L.EPS, L.Q.HK)
        self.NAf = L.LazyMap(row4.NA.path, (n * ng, kk, 3))
        self.STf = L.LazyMap(L.pg2_tab("S_T"), (n * nb * ng, 3))
        self.BTf = L.LazyMap(L.pg2_tab("B_T"), (n * nb * ng, 3))
        self.DEL = row4.DEL
        self.tau = row4.tau

    def lin(self, flat, ridx, y):
        u = (y - self.x0) / self.dx
        off = (u < 0) | (u > self.ng - 1)
        i0 = np.clip(np.floor(u), 0, self.ng - 2).astype(np.int64)
        w = np.clip(u - i0, 0.0, 1.0)
        bidx = ridx[:, None] * self.ng + i0
        lo = flat.take(bidx).astype(np.float64)
        hi = flat.take(bidx + 1).astype(np.float64)
        sh = w.shape + (1,) * (lo.ndim - w.ndim)
        r = lo + (hi - lo) * w.reshape(sh)
        r[off] = 0.0
        return r


def second_fit(row4, x, bins, tb):
    S3.TAU = row4.tau
    return S3.second_fit(row4, x, bins, tb)
