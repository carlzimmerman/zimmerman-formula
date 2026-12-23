#!/usr/bin/env python3
"""MFG2 second hand: the paper's radius on made-up skies (ring2.c) and a check on plain exponential systems. Information only."""
import ctypes as c, os, subprocess
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); D = c.POINTER(c.c_double); _l = None
def lib():
    global _l
    if _l is None:
        so, src = os.path.join(H, "cache", "ring2.so"), os.path.join(H, "ring2.c")
        if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src): subprocess.run(["clang", "-O3", "-ffast-math", "-shared", "-o", so, src], check=True)
        _l = c.CDLL(so)
    return _l
def weights(k): c.c_int.in_dll(lib(), 'WT').value = k
def mock(rad, lam, bg, cen, nmock, seed, nboot=100):
    rad = np.ascontiguousarray(rad, float); o = np.empty((nmock, 4)); lib().mock(rad.ctypes.data_as(D), c.c_int(len(rad)), c.c_double(lam), c.c_double(bg), c.c_double(cen), c.c_int(nboot), c.c_int(nmock), c.c_uint64(seed), o.ctypes.data_as(D)); return o
def keep(o): return (o[:, 0] > 0) & (0.5 * (o[:, 1] + o[:, 2]) < 2)
if __name__ == "__main__":
    import time; rng = np.random.default_rng(1); R = rng.gamma(2, 1 / 1.6783469900166605, 20000)
    import sys
    bg = float(sys.argv[1]) if len(sys.argv) > 1 else 0.10; weights(int(sys.argv[2]) if len(sys.argv) > 2 else 0); print("background", bg, "weights", c.c_int.in_dll(lib(), "WT").value)
    for h in (0.3, 0.6, 1.0, 1.7, 3.0, 5.0):
        for N in (12, 25, 60):
            t = time.time(); o = mock(R * h, 0.45 * N, bg, 0.0, 1500, 3); k = keep(o); x = o[k, 0] / h; print("true %.1f kpc, N %2d: gets a radius %.2f | measured/true: median %.2f, 16-84%% %.2f-%.2f | its own error %.2f, real spread %.2f (ln)" % (h, N, k.mean(), np.median(x), *np.quantile(x, [.16, .84]), np.median(0.5 * (o[k, 1] + o[k, 2]) / o[k, 0]), 0.5 * np.log(np.quantile(x, .84) / np.quantile(x, .16))))
