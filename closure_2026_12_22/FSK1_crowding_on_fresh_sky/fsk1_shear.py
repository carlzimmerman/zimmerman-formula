#!/usr/bin/env python3
"""FSK1 step 2 (FROZEN_CRITERIA.md, bb12311cd2): per-lens shear sums on KiDS-Legacy with GAP1's loop, and random points in the same patches. Prints no signal. nice -n 10 python3 -B fsk1_shear.py -> _external_data/fsk1/sums_<sky>.npz (outside git), fsk1_shear.out"""
import os, sys, time, ctypes, subprocess; sys.dont_write_bytecode = True; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np; from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); EXT = os.path.join(REPO, "_external_data"); W = os.path.join(EXT, "fsk1"); GP = os.path.join(REPO, "closure_2026_12_21", "GAP1_flip_in_the_speed_gap"); LR = os.path.join(REPO, "real_research", "data", "lensing_rar"); sys.path.insert(0, GP); from gap1_lib import R_SUB
c = 2.998e8; G = 6.674e-11; Msun = 1.989e30; Mpc = 3.0857e22; H0 = 70 * 1e3 / Mpc; KG2SUN = (3.0857e16) ** 2 / Msun; PREF = 4 * np.pi * G / c ** 2; CH = (c / H0) / Mpc; CELL = .1; ED = R_SUB / 1e3; NP = 20; LOG = []      # GAP1's constants
def P(s): print(s, flush=True); LOG.append(s)
def DC(z, n=2048): zz = np.linspace(0, 1.0, n); E = np.sqrt(.3 * (1 + zz) ** 3 + .7); return np.interp(z, zz, np.r_[0, np.cumsum(.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))]) * CH
def lib(dz=.2):
    s = open(os.path.join(GP, "gap1_loop.c")).read(); assert s.count("zl[g]+0.2") == 1; p = os.path.join(W, f"loop_{dz}.c"); open(p, "w").write(s.replace("zl[g]+0.2", f"zl[g]+{dz}")); subprocess.run(["cc", "-O2", "-shared", "-fPIC", "-o", p[:-2] + ".so", p, "-lm"], check=True); return ctypes.CDLL(p[:-2] + ".so")
def grid(x):
    r0, d0 = x[0].min() - .01, x[1].min() - .01; nx = int((x[0].max() - r0) / CELL) + 2; ny = int((x[1].max() - d0) / CELL) + 2; c_ = ((x[1] - d0) / CELL).astype(int) * nx + ((x[0] - r0) / CELL).astype(int); o = np.argsort(c_, kind="stable"); return np.ascontiguousarray(x[:, o]), np.searchsorted(c_[o], np.arange(nx * ny + 1)).astype(np.int64), nx, ny, r0, d0
def run(LIB, G_, ra, de, zl, ch, ED=ED, NT=4):
    P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p); l_, d_ = ctypes.c_long, ctypes.c_double; n, nk = len(ra), len(ED) - 1; O = np.zeros((n, 5, nk)); T_ = np.zeros(1); a = [np.ascontiguousarray(x, "f8") for x in (ra, de, zl, ch, ED)]; ct = np.linspace(0, n, 8 * NT + 1).astype(int)
    f = lambda x: LIB.loop(l_(int(x[0])), l_(int(x[1])), P_(a[0]), P_(a[1]), P_(a[2]), P_(a[3]), P_(G_[0]), l_(G_[0].shape[1]), P_(G_[1]), l_(G_[2]), l_(G_[3]), d_(G_[4]), d_(G_[5]), d_(CELL), P_(a[4]), l_(nk), d_(PREF * Mpc), d_(CH), d_(0.), d_(1.), l_(2), l_(0), P_(T_), P_(O))
    with ThreadPoolExecutor(NT) as ex: list(ex.map(f, zip(ct[:-1], ct[1:])))
    return O
def legacy(): x = np.load(os.path.join(W, "legacy_north.npy"), mmap_mode="r"); x = np.array(x[:6]); return grid(x[:, x[4] > 0])
def patches(ra, n=NP): q = np.quantile(ra, np.linspace(0, 1, n + 1)); q[0], q[-1] = 0, 360; return q
def randoms(mask, sky, q, patch, rng, NR):
    """random points on the usable part of a 0.1 degree cell mask, each in the same right-ascension patch as its lens"""
    U = np.unpackbits(sky["U"])[:np.prod(sky["Ushape"])].reshape(sky["Ushape"]).astype(bool); R0, D0, C, c_ = (float(sky[k]) for k in ("R0", "D0", "C", "c")); a, b = np.nonzero(mask); need = NR * len(patch); out = np.zeros((need, 2)); pp = np.tile(patch, NR); t = rng.integers(0, len(a), 40 * need // 10); r, d = R0 + (a[t] + rng.random(len(t))) * C, D0 + (b[t] + rng.random(len(t))) * C; g = U[((r - R0) / c_).astype(int), ((d - D0) / c_).astype(int)]; r, d = r[g], d[g]; k = np.clip(np.searchsorted(q, r, side="right") - 1, 0, len(q) - 2)
    for p in range(len(q) - 1): w = np.flatnonzero(pp == p); pool = np.flatnonzero(k == p); out[w] = np.c_[r, d][rng.choice(pool, len(w), len(pool) < len(w))]
    return out
def stage(LIB, G_, ra, de, z, mask, sky, NR=3, seed=1, NT=4):
    q = patches(ra); patch = np.clip(np.searchsorted(q, ra, side="right") - 1, 0, NP - 1); ch = DC(z); O = run(LIB, G_, ra, de, z, ch, NT=NT); X = randoms(mask, sky, q, patch, np.random.default_rng(seed), NR); Or = np.zeros_like(O)
    for k in range(NR): s = slice(k * len(ra), (k + 1) * len(ra)); Or += run(LIB, G_, X[s, 0], X[s, 1], z, ch, NT=NT)
    O[:, :2] *= KG2SUN; Or[:, :2] *= KG2SUN; return O, Or, patch
if __name__ == "__main__":
    T0 = time.time(); L2, L3 = lib(.2), lib(.3); ln = np.load(os.path.join(LR, "lr_lenses.npz")); K = np.load(os.path.join(LR, "ksy1_perlens_R.npz")); pk = np.flatnonzero(ln["dec"] > -15); pk = pk[np.random.default_rng(1).permutation(len(pk))[:300]]; old = grid(np.load(os.path.join(EXT, "gap1", "src_north.npy"))); O = run(L2, old, ln["ra"][pk], ln["dec"][pk], ln["z"][pk], ln["chi"][pk], K["R_edges"]); del old
    dv = max(float(np.max(np.abs(O[:, i] - K[k][pk])) / np.max(np.abs(K[k][pk]))) for i, k in enumerate(("WGt", "WGx", "WW", "NN", "WR"))); P(f"KA2 loop on 300 of KSY1's lenses, largest difference {dv:.1e} -> {'PASS' if dv <= 1e-9 else 'FAIL'}")
    G_ = legacy(); P(f"KiDS-Legacy north, weighted sources {G_[0].shape[1]:,} ({time.time() - T0:.0f} s)"); Z = np.load(os.path.join(W, "lens.npz")); sky = np.load(os.path.join(W, "sky.npz"))
    for nm, t, mask in (("old", ~Z["fresh"], sky["OLD"]), ("fresh", Z["fresh"], sky["FRESH"])):
        t = np.flatnonzero(t); out = {}
        for tag, LB in (("", L2), ("3", L3)): O, Or, patch = stage(LB, G_, Z["ra"][t], Z["dec"][t], Z["z"][t], mask, sky); out.update({"O" + tag: O, "Or" + tag: Or})
        np.savez(os.path.join(W, f"sums_{nm}.npz"), patch=patch, idx=t, NR=3, **out); P(f"{nm} sky: {len(t):,} lenses and {3 * len(t):,} random points stored; sources per lens inside 250 kpc {out['O'][:, 3, :9].sum(1).mean():.1f} ({time.time() - T0:.0f} s)")
    open(os.path.join(HERE, "fsk1_shear.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(0 if dv <= 1e-9 else 1)
