"""KTP1 common parts (FROZEN_CRITERIA.md, ed2a8e2656). WGH1_TREE = the MGP1 folder of the tree copy with MSS1's masses and area 2680; MGP1_SCRATCH = _external_data/ktp1/sc. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, subprocess, numpy as np; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); X = os.path.join(REPO, "_external_data", "ktp1"); os.environ.setdefault("MGP1_SCRATCH", X + "/sc"); sys.path.insert(0, os.environ["WGH1_TREE"])
import mgp1_lib as ML
assert ML.W2.AREA == 2680.
LBOX = 250000 / .678; A1 = .842842; T8 = 3.8; FT = ("canonical", "alt"); WIN = dict(canonical=.95, alt=.76); MUS = lambda f: (0, WIN[f], 2, 3.5, 6.3)
_base = ML.simbase
def rows(g):
    """the simulated galaxies as the C program's table (held halo put in per footing)"""
    b = 1.3 * 10 ** g["lm"].astype(float); n = len(b); return np.c_[(g["P"].astype(float) % 250) * 1e3 / .678, g["V"].astype(float), g["M"], g["Rv"], b, np.zeros(n), np.ones(n), np.arange(n)]
def kick(A, v, seed=11):
    """amendment A1: the same small random kick, v km/s per axis, for every forward run"""
    A = A.copy(); A[:, 3:6] += np.random.default_rng(seed).normal(0, v, (len(A), 3)); return A
def move(A, tag, foot="canonical", **k):
    A = A.copy(); A[:, 9] = ML.m6(A[:, 8], foot); fi, fo = f"{X}/{tag}.in", f"{X}/{tag}.out"
    with open(fi, "wb") as f: np.array([len(A)], "i8").tofile(f); A.tofile(f)
    r = subprocess.run([X + "/ktp1_move2", fi, fo, f"a0={ML.A0[foot]!r}"] + [f"{a}={b}" for a, b in k.items()], capture_output=True, text=True, check=True); os.remove(fi)
    with open(fo, "rb") as f: n = np.fromfile(f, "i8", 1)[0]; B = np.fromfile(f, "f8").reshape(n, 12)
    os.remove(fo); return B[np.argsort(B[:, 11])], r.stdout.strip()
def sky(B, a=A1, **k):
    """MGP1's own mock sky from a moved table"""
    g = _base(); al = B[:, 10] > .5; f = 1e-3 * .678; h = {x: g[x][al] for x in g}; h["P"] = (B[al, :3] * f).astype(float); h["V"] = B[al, 3:6]; o = (ML.K2, ML.HZ, ML.simbase); ML.simbase = lambda: h
    if a != A1: ML.K2 = 1e3 * a / .678; ML.HZ = 67.8 * math.sqrt(.307 / a ** 3 + .693) / 1e3
    try: return ML.sim(**k)
    finally: ML.K2, ML.HZ, ML.simbase = o
