#!/usr/bin/env python3
"""NWT32 addendum, step 1 (after WORDS.md): NWT30's own footprint points, made by its function with its seeds, and points by the same rule but four times as many (other seeds).
-> cache/n30.npz. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode = True; sys.path.insert(0, os.path.join(HERE, "..", "NWT30_two_stacks"))
import nwt30_stack as T, numpy as np
out = {}
for k in ("WrU", "VrU"): a, d, z, b, _, _ = T.positions(k); out.update({k + "_ra": a % 360, k + "_dec": d, k + "_z": z}); print(k, len(a), a[:2], d[:2], flush=True)
a, d, _ = T.footprint_randoms(4000000, 777, near=False); out.update(X_ra=a % 360, X_dec=d); np.savez(os.path.join(HERE, "cache", "n30.npz"), **out)
