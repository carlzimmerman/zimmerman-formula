"""DSP1 store: how each disc's gas lies, from its listed gas pull (rings that may not be negative, smooth, right total mass), so that the disc's spin can be worked out. No measured speed is read here.
python3 -W ignore -B dsp1_store.py part k n | join      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, glob; sys.dont_write_bytecode = True
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_22", "GSH1_gas_share_of_equal_discs"))
import numpy as np, gsh1 as A
from scipy.optimize import nnls
P_ = A.P; EXT = os.path.join(A.B.REPO, "_external_data"); NR, NT, TOP = 28, 80, 4.          # gas rings to 2.5 last radii; pull of the gas on an even grid to 4 last radii
def layout(r, v2, M):
    """ring masses (sum 1) at radii a (in last radii) and the gas pull v^2 r_last / M on the even grid"""
    L = r[-1]; e = np.linspace(0, 2.5 * L, NR + 1); a = .5 * (e[1:] + e[:-1]); da = a[1] - a[0]; ker = lambda R: np.mean([P_.ring_v2(R, a + s * da / 3, .35 * da) for s in (-1, 0, 1)], 0); K = ker(r); sc = max(v2.max(), 1e-9)
    W = 1 / (2 * math.pi * a * da) / (M / (2 * math.pi * (L / 2.2) ** 2)); T = np.diff(np.eye(NR), 2, axis=0) * W[None]; m, _ = nnls(np.vstack([K / sc / .03, 3. * T, np.ones((1, NR)) / M / .02]), np.r_[v2 / sc / .03, np.zeros(NR - 2), 50.])
    t = np.arange(1, NT + 1) * TOP / NT * L; return a / L, m / m.sum(), (ker(t) @ m) * L / m.sum(), float(np.abs(K @ m - v2).max() / sc)
def part(k, n):
    D = dict(np.load(os.path.join(EXT, "rgo1_rings.npz"))); del D["V"], D["eV"]; J = np.arange(len(D["ms"]))[k::n]; o = [layout(D["r"][q], D["gs"][q], 10 ** D["mg"][j]) for j in J for q in [D["id"] == j]]; fb = []
    for j in J:
        fn = os.path.join(P_.DATA, "sparc_data", str(D["name"][j]) + "_rotmod.dat"); f = 0.
        if D["src"][j] == 0: d = np.loadtxt(fn, ndmin=2); d = d[(d[:, 0] > 0) & (d[:, 1] > 0)]; f = .5 * d[-1, 5] ** 2 * d[-1, 0] / P_.G / 10 ** D["ms"][j]      # share of the starlight in a bulge, from the bulge's pull at the last ring
        fb.append(min(max(f, 0.), .9))
    np.savez(os.path.join(EXT, f"dsp1_part_{k}.npz"), J=J, a=[u[0] for u in o], w=[u[1] for u in o], g=[u[2] for u in o], bad=[u[3] for u in o], fb=fb)
def join():
    F = sorted(glob.glob(os.path.join(EXT, "dsp1_part_*.npz"))); Z = [np.load(f) for f in F]; i = np.argsort(np.concatenate([z["J"] for z in Z])); R = {k: np.concatenate([z[k] for z in Z])[i] for k in ("J", "a", "w", "g", "bad", "fb")}; assert (R["J"] == np.arange(len(i))).all(); np.savez(os.path.join(EXT, "dsp1_layout.npz"), **R); [os.remove(f) for f in F]
    print(len(i), "discs; gas pull missed at worst ring, share of its top, 50/84/97 per cent:", np.round(np.percentile(R["bad"], (50, 84, 97)), 3), "; discs with a bulge:", int((R["fb"] > .02).sum()))
if __name__ == "__main__": part(int(sys.argv[2]), int(sys.argv[3])) if sys.argv[1] == "part" else join()
