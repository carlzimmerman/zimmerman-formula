#!/usr/bin/env python3
"""The cut WBJ1's skies lacked (ADDENDUM_A): the catalogue builder keeps a pair only if its relative motion is below that of a circular
orbit round 5 solar masses plus two errors (build_catalog.py, stage C; same formula as DR4SX1's cut_ok).
  python3 -B wbj1_cut.py U|R OUT NPROC [case ...]    WBJ1's skies again, with this cut, into OUT (cats.npz of `wbj1.py data` must be there)"""
import sys; sys.dont_write_bytecode = True
import numpy as np


def allowed(o, star):
    d = o["pm1"] - o["pm2"]; dmu = np.maximum(np.hypot(d[:, 0], d[:, 1]), 1e-12)
    s = np.sqrt(d[:, 0] ** 2 * (star["pmra_error1"] ** 2 + star["pmra_error2"] ** 2) + d[:, 1] ** 2 * (star["pmdec_error1"] ** 2 + star["pmdec_error2"] ** 2)) / dmu
    with np.errstate(invalid="ignore"):
        return dmu < 0.44428 * o["p1"] ** 1.5 * o["th"] ** -0.5 + 2 * s


def patch(M):
    if not hasattr(M, "cut_mask_before"):
        M.cut_mask_before = M.cut_mask
        M.cut_mask = lambda o, star, dwin: M.cut_mask_before(o, star, dwin) & allowed(o, star)


if __name__ == "__main__":
    import wbj1 as W
    patch(W.M); W.skies(sys.argv[2], sys.argv[1], int(sys.argv[3]), sys.argv[4:])
