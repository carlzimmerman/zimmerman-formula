"""WFI21 common part: WFI7's DECADE program with three things changed: the authors' own source distances per cap, the south's own shear bias, all 638 blocks of sky. WFI7's functions and main parts are taken from its files as they stand; load() runs their definitions in a name space where HERE is this lane's work folder, so nothing is written into WFI7's.
WFI7_STORE = this lane's store (outside git, links to WFI7's simulated signals and KiDS sums); WFI7_CAT = the DESI BGS group catalogue (WFI2 addendum A5, copy ML). kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; "cold" means cold dark energy, never a particle."""
import os, sys, json, time; sys.dont_write_bytecode = True
H21 = os.path.dirname(os.path.abspath(__file__)); H7 = os.path.join(os.path.dirname(H21), "WFI7_equal_mass_by_light"); sys.path[:0] = [H21, H7]
import wfi7_lib as W0; EXT = W0.EXT; STORE = W0.STORE; WORK = os.path.join(STORE, "out"); os.makedirs(WORK, exist_ok=True); W0.HERE = H7
import wfi7_shear as SH; import wfi7_new as N; import numpy as np; from astropy.io import fits; from wfi7_lib import *
SH.NT = N.NT = 1; NZF = {"n": "2pt_decade_ngc_20241128.fits", "s": "2pt_decade_sgc_20250218.fits"}
MB = {"n": N.MB, "s": np.array([-.0133, -.0226, -.0367, -.0572])}; SIG = {"n": np.array([.01629, .01392, .01011, .01172]), "s": np.array([.01614, .01403, .01009, .01168])}      # release page and settings file of the authors
ZM = N.ZM; OLDWAY = os.environ.get("WFI21_OLD") == "1"         # check (f): WFI7's blocks and its shear bias in the south
def _own():
    o = {}
    for c, f in NZF.items(): d = fits.open(os.path.join(EXT, "decade_nz", f))["nz_source"].data; e = np.r_[d["Z_LOW"], d["Z_HIGH"][-1]].astype(float); o[c] = e, np.array([d[f"BIN{b}"] for b in range(1, 5)], float) * np.diff(e)
    return o
OWN = _own(); _g = np.linspace(.06, .3, 97) - .012; _t = {}
def kfac(zl, b, cap, sh=0.):
    """mean over the bin's own redshifts (moved by sh) of 1 - D_l / D_s, 0 in front, over its value at the published mean: what the sums at the published mean must be multiplied by"""
    k = (b, cap, round(sh, 5))
    if k not in _t:
        e, p = OWN[cap]; f = np.concatenate([a + (z - a) * (np.arange(12) + .5) / 12 for a, z in zip(e[:-1], e[1:])]) + sh; q = np.repeat(p[b] / p[b].sum() / 12, 12); g = np.linspace(.03, .34, 156); s = np.where(f > 0, DC(np.maximum(f, 1e-4)), 1e-6); s = np.where(f > 1.5, _far(f), s); _t[k] = g, (np.maximum(1 - DC(g)[:, None] / s, 0) * q).sum(1)
    g, y = _t[k]; return np.interp(zl, g, y) / np.maximum(1 - DC(zl) / DC(ZM[b]), 1e-9)
_zf = np.linspace(0, 8, 40001); _cf = np.r_[0, np.cumsum(.5 * (1 / np.sqrt(.3 * (1 + _zf[1:]) ** 3 + .7) + 1 / np.sqrt(.3 * (1 + _zf[:-1]) ** 3 + .7)) * np.diff(_zf))] * W0.C / 70
def _far(f): return np.interp(f, _zf, _cf)         # WFI7's table of distances ends at z 1.5
def sources(sg=1., new=False):
    f = [q for q in open(os.path.join(STORE, "blocks.txt")).read().split() if N.NEED[int(q[:-4].split("_")[0]):int(q[:-4].split("_")[1]) + 1].any()]; v = [np.load(os.path.join(N.RAW, q)) for q in f]; b = np.concatenate([q[:, 5] for q in v]).astype(int) - 1; x = np.empty((6, len(b)))
    for i in range(5): x[i] = np.concatenate([q[:, i] / (N.SC[i] if q.dtype.kind == "i" else 1.) for q in v])
    del v; x[0] = N.con(x[0]); no = x[0] < 285; r = np.where(no, N.RESP["n"][b] * (1 + MB["n"][b]), N.RESP["s"][b] * (1 + MB["n" if OLDWAY else "s"][b])); x[2] /= r; x[3] *= sg / r; x[4] *= r * r; x[5] = ZM[b]; return x, len(f)
def join(B, z, ra, dz=.2, sh=0., bins=range(4), borrowed=False, exact=False):
    """WFI7's join() with the bending of the lens's own cap. sh: all means moved by sh times the authors' errors (exact: by sh itself)"""
    o = 0.; no = ra < 285
    for b in bins:
        k = N.bend(z, b, 0) if borrowed else np.where(no, *(kfac(z, b, c, sh * (1. if exact else SIG[c][b])) for c in "ns")); k = k * (ZM[b] > z + dz); y = B[b].astype(float); y[:, :2] *= k[:, None, None]; y[:, 2] *= (k ** 2)[:, None]; y[:, 4] *= (k ** 2)[:, None]; y[:, 3] *= (k > 0)[:, None]
        if y.shape[1] > 5: y[:, 5] *= (k ** 2)[:, None]
        o = o + y
    return o
def grids():
    m = json.load(open(os.path.join(STORE, "grid.json"))); return [(np.load(os.path.join(STORE, f"grid{b}.npy"), mmap_mode="r"), np.load(os.path.join(STORE, f"grid{b}_i.npy")), *m[b]) for b in range(4)]
def mask(): F = np.load(os.path.join(STORE, "mask.npz")); return F["M"], F["F"], float(F["D0"]), float(F["A"])
def load(name, edits=(), stop=None, **over):
    """the program `name` of WFI7 run as it stands, with the listed replacements (each must hit exactly once), names in over put in after its definitions, HERE = this lane's work folder"""
    s = open(os.path.join(H7, name)).read()
    for a, b in edits: assert s.count(a) == 1, (s.count(a), a); s = s.replace(a, b)
    if stop: assert s.count(stop) == 1; s = s[:s.index(stop)]
    h = 'if __name__ == "__main__":'; d, m = s.split(h) if h in s else (s, ""); ns = {"__name__": "wfi7_run", "__file__": os.path.join(H7, name)}
    if not m: W0.HERE = WORK; exec(compile(d, name, "exec"), ns); W0.HERE = H7; return ns
    exec(compile(d, name, "exec"), ns); ns.update(HERE=WORK, **over); exec(compile("if 1:" + m, name + " main", "exec"), ns); return ns
