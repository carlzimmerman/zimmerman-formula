#!/usr/bin/env python3
"""MFG2: C versions (mfg2_fast.c) of the published radius (mfg2_emulate.py) and of the fit of the start rule (mfg2_words.py). python3 -B mfg2_fast.py compares them with the Python versions. Adopts nothing."""
import ctypes as c, os, subprocess
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D = c.POINTER(c.c_double)
def lib():
    src = os.path.join(HERE, "mfg2_fast.c"); d = os.environ.get("MFG_CACHE", os.path.join(HERE, "cache")); os.makedirs(d, exist_ok=True); so = os.path.join(d, "mfg2_fast.so")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src): t = so + str(os.getpid()); subprocess.run(["clang", "-O3", "-ffast-math", "-shared", "-o", t, src], check=True); os.replace(t, so)
    L = c.CDLL(so); L.published.restype = L.fit.restype = c.c_double; L.published.argtypes = [D, D, c.c_int, c.c_double, c.c_double]; return L
L = lib(); p = lambda a: a.ctypes.data_as(D); A = lambda a: np.ascontiguousarray(a, dtype=np.float64)
def published_radius(r3, w, Re, centre=0.1): r3, w = A(r3), A(w); return L.published(p(r3), p(w), len(r3), Re, centre)
class FS(c.Structure): _fields_ = [("n", c.c_int), ("nq", c.c_int), ("nt", c.c_int), ("two", c.c_int), ("T", c.POINTER(c.c_float)), ("X", D), ("lt", c.POINTER(c.c_int)), ("q0", c.c_double), ("dq", c.c_double), ("lo", D), ("hi", D)]
def fit(T, X, TH, light, two, q0, dq, lo, hi):
    """T: (scatter, galaxy, start); returns best value, rule, scatter, scatter of the light ones"""
    t = np.ascontiguousarray(np.moveaxis(T, 0, 2), dtype=np.float32); X, TH, lo, hi = map(A, (X, TH, lo, hi)); lt = np.ascontiguousarray(light, dtype=np.int32); out = np.zeros(6); f = FS(t.shape[0], t.shape[1], t.shape[2], int(two), t.ctypes.data_as(c.POINTER(c.c_float)), p(X), lt.ctypes.data_as(c.POINTER(c.c_int)), q0, dq, p(lo), p(hi)); v = L.fit(c.byref(f), p(TH), len(TH), p(out)); return v, out[:4].copy(), int(out[4]), int(out[5])
if __name__ == "__main__":
    import time, mfg2_emulate as e; rng = np.random.default_rng(3); d = []; tp = tc = 0
    for k in range(60):
        Re = rng.uniform(0.7, 3.5); n = 700; r = rng.gamma(2.5, Re * rng.uniform(0.15, 1.8), n); r = np.where(rng.random(n) < rng.uniform(0, 0.6), 0.03 * Re * rng.random(n), r); w = rng.random(n); a = time.process_time(); x = e.published_radius(r, w, Re); b = time.process_time(); y = published_radius(r, w, Re); z = time.process_time(); tp += b - a; tc += z - b; d.append(np.log(y / x))
    print(f"published radius, 60 made-up galaxies: largest |ln ratio| C / Python {max(map(abs, d)):.5f}, median {np.median(np.abs(d)):.6f}; time {tp / 60 * 1e3:.1f} against {tc / 60 * 1e3:.2f} ms")
