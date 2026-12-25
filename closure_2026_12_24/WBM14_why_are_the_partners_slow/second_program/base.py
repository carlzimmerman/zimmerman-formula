"""(copied from WBM13's second program; only the folders are new)
WBM13, second program, shared parts: the pairs, their two stars, colour excess. Written blind from the frozen rules.
Speeds are kept apart: real speeds come only from real(list), which the photometry and sky programs never call.
Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import os
for q in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ.setdefault(q, "1")
import numpy as np
np.seterr(all="ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..")); EXT = os.path.join(ROOT, "_external_data"); OLD = os.path.join(EXT, "wbm13", "second"); TMP = os.path.join(EXT, "wbm14", "second")
D24 = os.path.join(ROOT, "closure_2026_12_24")
sys.path.insert(0, os.path.join(D24, "WBM11_what_makes_them_fast"))
CLOSE = ("cU", "cR", "cN")
A0 = {"canonical": 9.3603e-11, "alt": 1.1303e-10}; FOOTS = ("canonical", "alt"); WIDE = ("U", "R", "N"); ALL6 = ("U", "R", "N", "cU", "cR", "cN")
NAME = dict(U="old near", R="old far", N="never used", cU="old close near", cR="old close far", cN="never used close")
_S = {}


def pairs(l):
    """everything about the pairs of a list except how fast they move"""
    import wbm11_lib as L
    if "S" not in _S: _S["S"] = np.load(os.path.join(EXT, "wbm11", "stars.npz"))
    p = L.load(l, _S["S"]); p.pop("v"); st = p["st"]; p["G"] = np.stack([st["phot_g_mean_mag1"], st["phot_g_mean_mag2"]]); p["MG"] = p["G"] - 5 * np.log10(p["d"] / 10); p["C"] = np.stack([st["bp_rp1"], st["bp_rp2"]]); p["R"] = np.stack([st["ruwe1"], st["ruwe2"]])
    p["err"] = np.sqrt(sum(st[k + n] ** 2 for k in ("pmra_error", "pmdec_error") for n in "12") / 2); return p


def real(l):
    """scaled speeds of the real pairs"""
    Z = np.load(os.path.join(EXT, "wbm7/pairs7.npz" if l[-1] == "N" else "wbm_shared/pairs.npz")); g = lambda k: Z["%s_main|%s" % (l, k)]; return g("v_perp_kms") / (29.7847 * np.sqrt((g("M1_msun") + g("M2_msun")) / (g("sep_kAU") * 1e3)))


def line(P):
    """middle colour at each brightness: running median over 401 stars, all lists of P together"""
    m, c = np.concatenate([p["MG"].ravel() for p in P.values()]), np.concatenate([p["C"].ravel() for p in P.values()]); k = np.isfinite(m + c); o = np.argsort(m[k]); m, c = m[k][o], c[k][o]; i = np.arange(200, len(m) - 200, 100); y = np.array([np.median(c[j - 200:j + 201]) for j in i]); x = m[i]
    y = np.convolve(np.pad(y, 3, mode="edge"), np.ones(7) / 7, "valid"); return x, y
