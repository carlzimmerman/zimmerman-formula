"""SUP2 check on DECADE's shapes: the first and the second shape number must give the same signal. Lenses: ALL DESI galaxies above log star mass 10.6 at 0.08 < z < 0.35 on covered sky (no pair is singled out). python3 -B sup2_components.py -> sup2_components.out. kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import os, sys, glob, ctypes, time; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "FSK1_crowding_on_fresh_sky")); sys.path.insert(0, os.path.join(HERE, "..", "SUP1_do_two_pull_like_two"))
from fsk1_shear import np, run, grid, DC, KG2SUN, W as WF; import healpy as hp; from sup2_catalog import load; T0 = time.time(); W = os.path.join(HERE, "..", "..", "_external_data", "sup2"); OUT = []; NP = 40; R = [(0, 3), (3, 6), (6, 9), (9, 10), (10, 11), (11, 12)]
def P(s): print(s, flush=True); OUT.append(s)
f = [q for q in glob.glob(os.path.join(W, "raw", "*_*.npy")) if "tmp" not in q]; x = (np.concatenate([np.load(q) for q in f]) / np.array([1e5, 1e5, 1e4, 1e4, 1e2, 1])).T; have = np.zeros(49152, bool)
for q in f: a, z = os.path.basename(q)[:-4].split("_"); have[int(a):int(z) + 1] = True
con = lambda r: 95 + (r - 95) % 360; b = x[5].astype(int); ra = con(x[0]); Rb = np.where(ra < 285, np.array([0, .836, .771, .741, .621])[b], np.array([0, .844, .778, .748, .626])[b]); zs = np.array([0, .33, .505, .715, .91])[b]; mean = [float((x[4] * x[2 + i]).sum() / x[4].sum()) for i in (0, 1)]
lr, ld, lz, lm = load(False)[:4]; nb = hp.get_all_neighbours(64, lr, ld, nest=True, lonlat=True); p = hp.ang2pix(64, lr, ld, nest=True, lonlat=True); k = have[p] & (have[nb].sum(0) >= 3) & (lz > .08) & (lz < .35) & (lm > 10.6); lr, ld, lz = con(lr[k]), ld[k], lz[k]; LIB = ctypes.CDLL(os.path.join(WF, "loop_0.2.so")); q = np.clip(np.searchsorted(np.quantile(lr, np.linspace(0, 1, NP + 1)), lr, side="right") - 1, 0, NP - 1); P(f"{len(f)} blocks, {x.shape[1]:,} sources, {k.sum():,} lenses whose own cell and at least three of its eight neighbours are on disk; mean shapes {mean[0]:+.5f}, {mean[1]:+.5f}")
G = lambda v: np.stack([v[..., i:j].sum(-1) for i, j in R], -1); RES = {}
def meas(e1, e2, sel=None):
    s = np.stack([ra, x[1], e1 / Rb, e2 / Rb, x[4] * Rb, zs]); s = s if sel is None else s[:, sel]; o = G(run(LIB, grid(s), lr, ld, lz, DC(lz))); o[:, :2] *= KG2SUN; J = np.stack([np.stack([np.bincount(q, o[:, i, r], NP) for r in range(len(R))], 1) for i in range(3)]); t = J.sum(1, keepdims=True); c = np.concatenate([t, t - J], 1); return c[:2] / c[2]
je = lambda j: np.sqrt((NP - 1) / NP * ((j - j.mean(0)) ** 2).sum(0)); w = np.array([1, 1, 1, 1, 1, 1.])
def show(nm, sel=None):
    A, B = meas(x[2], 0 * x[3], sel), meas(0 * x[2], x[3], sel); T = A[0] + B[0]; w = T[0] / je(T[1:]) ** 2; a, b = 2 * A[0] @ w, 2 * B[0] @ w; r = a / b; P(f"{nm}: signal by ring {np.round(T[0], 2)} +- {np.round(je(T[1:]), 2)}; first number alone over second alone {r[0]:.3f} +- {je(r[1:]):.3f}; across {np.round((A[1] + B[1])[0], 2)}  ({time.time() - T0:.0f} s)")
show("all sources")
for i in (3, 4): show(f"distance bin {i} alone", b == i)
open(os.path.join(HERE, "sup2_components.out"), "w").write("\n".join(OUT) + "\n")
