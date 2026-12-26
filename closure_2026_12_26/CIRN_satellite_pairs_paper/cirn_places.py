"""CIRN, after the reading, no word hangs on it: how often are two satellites on opposite sides at all? The number of pairs within 15 degrees of opposite over the number expected from 60 to 120 degrees, by the rules of 2014 and by the wider speeds inside 150 kpc, real and simulated. Errors: big galaxies drawn again.
python3 -W ignore -B cirn_places.py -> cirn_places.out
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys, time; sys.dont_write_bytecode = True
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "CIR1_do_companions_circle"))
import numpy as np
from cir1_lib import *
import cir1, cir1_sky as K
t0 = time.time(); O = os.path.join(X, "cirn")
def stack(v): T = np.vstack(v); T[:, 0] += 1e8 * np.repeat(range(len(v)), [len(q) for q in v]); return T
def crowd(nm, T, nb=400):
    u, i = np.unique(T[:, 0], return_inverse=True); W = np.random.default_rng(2).multinomial(len(u), np.full(len(u), 1 / len(u)), size=nb); c = lambda a, b: np.bincount(i[(T[:, 1] >= a) & (T[:, 1] < b)], minlength=len(u)).astype(float); a, b, s = c(0, 15), c(60, 120) / 4, c(165, 180.01); f = lambda x, y: (x.sum() / y.sum(), (np.einsum("ij,j->i", W, x) / np.einsum("ij,j->i", W, y)).std())
    print("%-46s opposite over right angles %.2f +- %.2f (%d pairs against %d) | side by side %.2f +- %.2f" % (nm, *f(a, b), a.sum(), 4 * b.sum(), *f(s, b)), flush=True)
A = cir1.table_a("claim"); crowd("2014 rules, new pairs", A[A[:, 4] == 0]); crowd("2014 rules, all pairs", A); W = cir1.table_a("wide", R=(20., 150.)); crowd("inside 150 kpc, speeds to 400, new pairs", W[W[:, 4] == 0]); crowd("inside 150 kpc, speeds to 400, all pairs", W)
for w in ("um", "tng"):
    T = stack([np.load(os.path.join(K.S, "sky_%s_%d.npz" % (w, a)))["claim"] for a in range(3)]); crowd("2014 rules, simulated sky " + w, T[T[:, 6] == 0]); T1 = stack([np.load(os.path.join(O, "in150_%s_%d.npy" % (w, a))) for a in range(3)]); crowd("inside 150 kpc, simulated sky " + w, T1[T1[:, 6] == 0])
print("%.0fs" % (time.time() - t0)); print("CIRN; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
