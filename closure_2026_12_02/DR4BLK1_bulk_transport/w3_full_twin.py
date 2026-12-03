#!/usr/bin/env python3
"""DR4BLK1 W3, twin for the full C7 comparison (w3_spotcheck.py --full): copy the bulk neighbours file into a scratch
folder with ONE planted altered row, so that w3_spotcheck.py --full pointed at the copy must read TRANSPORT DIFFERS.
  TWIN=1: pmra of one row moved by one unit in the last place (np.nextafter); TWIN=2: phot_g_mean_mag of one row with a
  finite G set to NULL (NaN). The row is chosen by a fixed seed. The original file is read, never written.
Usage: TWIN=1 python3 -I -B w3_full_twin.py BULK_FITS OUT_DIR  (writes OUT_DIR/q1_dr4_all_neighbours.fits)"""
import sys, os
sys.dont_write_bytecode = True
from pathlib import Path
import numpy as np
from astropy.table import Table


def main():
    src, out = sys.argv[1], Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    dst = out / "q1_dr4_all_neighbours.fits"
    if dst.resolve() == Path(src).resolve():
        raise SystemExit("refused: the twin may not overwrite its source")
    T = Table.read(src, format="fits")
    rng = np.random.default_rng(20261203)
    tw = os.environ.get("TWIN", "1")
    if tw == "1":
        i = int(rng.integers(len(T)))
        old = float(T["pmra"][i]); T["pmra"][i] = np.nextafter(T["pmra"][i], np.inf)
        what = f"pmra row {i}: {old!r} -> {float(T['pmra'][i])!r}"
    else:
        g = np.asarray(T["phot_g_mean_mag"], float)
        cand = np.flatnonzero(np.isfinite(g))
        i = int(cand[rng.integers(len(cand))])
        old = float(g[i]); T["phot_g_mean_mag"][i] = np.nan
        what = f"phot_g_mean_mag row {i}: {old!r} -> NaN"
    T.write(dst, format="fits", overwrite=True)
    print(f"TWIN={tw} planted: {what}; pair_id {int(T['pair_id'][i])}, comp {int(T['comp'][i])}, source_id {int(T['source_id'][i])}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
