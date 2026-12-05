#!/usr/bin/env python3
"""DR4RW1 stage N: nearest extract neighbours (positions only).

Information only; the registered Gaia DR4 wide-binary label stays UNDECIDED on both footings; kappa = 1/2 and 5.41 FITTED;
adopts nothing.

For every 'evaluable' star of the shell extract (G < 17, |b| > 14.5) the two nearest OTHER extract stars within 30 arcsec:
index of the nearest, its separation, and the separation of the second nearest (inf if none). Only ra, dec, G and b are read.
The neighbour catalogue is the extract itself (parallax > 1.75 mas, parallax_over_error > 5, parallax_error < 2, |b| > 10):
stars outside that volume or with poorer parallaxes are not in it, so 'isolated' means isolated against the extract only.
Resumable (one part per block of declination bands); SIGTERM stops after the current part.
  python3 -I -B rw1_nbr.py
"""
import sys
sys.dont_write_bytecode = True
import os, time
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rw1_io as IO  # noqa: E402

RMAX = 30.0                     # arcsec
BAND = 0.25                     # deg
PER_PART = 40                   # bands per part
PARTS = os.path.join(IO.WORK, "nbr_parts")


def unit(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)], -1)


def main():
    IO.install_sigterm()
    os.makedirs(PARTS, exist_ok=True)
    t0 = time.time()
    S = IO.load_stars(("ra", "dec", "phot_g_mean_mag", "b"))
    ra, dec = S["ra"], S["dec"]
    ev = (S["phot_g_mean_mag"] < 17.0) & (np.abs(S["b"]) > 14.5)
    del S
    o = np.argsort(dec, kind="stable")
    ds = dec[o]
    chord = 2 * np.sin(np.radians(RMAX / 3600.0) / 2)
    m = RMAX / 3600.0
    edges = np.arange(-90.0, 90.0 + BAND, BAND)
    nb = len(edges) - 1
    print(f"{IO.HDR}\n[N] stars {len(ra)}, evaluable {int(ev.sum())}, bands {nb}", flush=True)
    for p0 in range(0, nb, PER_PART):
        fn = os.path.join(PARTS, f"part_{p0:04d}.npz")
        if os.path.exists(fn):
            continue
        if IO.STOP["flag"]:
            break
        I, J, D1, D2 = [], [], [], []
        for k in range(p0, min(p0 + PER_PART, nb)):
            lo, hi = edges[k], edges[k + 1]
            a0, a1 = np.searchsorted(ds, lo - m), np.searchsorted(ds, hi + m)
            pool = o[a0:a1]
            if len(pool) < 2:
                continue
            q = pool[(dec[pool] >= lo) & (dec[pool] < hi) & ev[pool]]
            if len(q) == 0:
                continue
            tree = cKDTree(unit(ra[pool], dec[pool]))
            dd, jj = tree.query(unit(ra[q], dec[q]), k=3, distance_upper_bound=chord)
            jj = np.where(jj >= len(pool), -1, jj)
            gj = np.where(jj >= 0, pool[np.clip(jj, 0, len(pool) - 1)], -1)
            # drop self (the closest at distance 0 with the same index); keep the next two
            selfm = gj == q[:, None]
            keep = ~selfm
            # each row has at most one self; take the first two kept columns
            idx_cols = np.argsort(~keep, axis=1, kind="stable")[:, :2]
            out_j = np.take_along_axis(gj, idx_cols, 1)
            out_d = np.take_along_axis(dd, idx_cols, 1)
            out_d = np.where(out_j >= 0, out_d, np.inf)
            I.append(q); J.append(out_j[:, 0]); D1.append(out_d[:, 0]); D2.append(out_d[:, 1])
        if I:
            I = np.concatenate(I); J = np.concatenate(J); D1 = np.concatenate(D1); D2 = np.concatenate(D2)
        else:
            I = J = np.zeros(0, np.int64); D1 = D2 = np.zeros(0)
        to_as = lambda c: np.where(np.isfinite(c), np.degrees(2 * np.arcsin(np.minimum(c, 2) / 2)) * 3600.0, np.inf)
        IO.atomic_savez(fn, i=I.astype(np.int64), j=J.astype(np.int64), d1=to_as(D1).astype(np.float32),
                        d2=to_as(D2).astype(np.float32))
        print(f"[N] part {p0:4d}: {len(I)} stars, {time.time() - t0:.0f} s, rss {IO.rss_gb():.2f} GB", flush=True)
    parts = sorted(f for f in os.listdir(PARTS) if f.startswith("part_") and f.endswith(".npz") and ".tmp" not in f)
    if len(parts) == (nb + PER_PART - 1) // PER_PART:
        Z = [np.load(os.path.join(PARTS, f)) for f in parts]
        out = {k: np.concatenate([z[k] for z in Z]) for k in ("i", "j", "d1", "d2")}
        o2 = np.argsort(out["i"])
        out = {k: v[o2] for k, v in out.items()}
        assert np.all(np.diff(out["i"]) > 0) and len(out["i"]) == int(ev.sum())
        IO.atomic_savez(os.path.join(IO.WORK, "nbr.npz"), **out)
        for f in parts:                      # keep work/ small: the merged file replaces the parts
            os.remove(os.path.join(PARTS, f))
        print(f"[N] done: {len(out['i'])} evaluable stars; within 30 arcsec: {int(np.isfinite(out['d1']).sum())}; "
              f"rss {IO.rss_gb():.2f} GB; {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
