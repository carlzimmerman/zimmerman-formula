#!/usr/bin/env python3
"""NWT30 step 1: pair sums from the raw catalogue, per (mass bin, patch, ring), for many estimators in one pass.
   nice -n 10 python3 -B nwt30_stack.py <job> [i/n]   jobs: see JOBS -> cache/sum_<job>[_i].npz
No model is loaded. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, ctypes, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
H = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(H, "..", "..", "..")); C = os.path.join(H, "cache"); D = os.path.join(REPO, "real_research", "data", "lensing_rar"); T0 = time.time()
c, G, Msun, Mpc = 2.998e8, 6.674e-11, 1.989e30, 3.0857e22; KG2SUN = (3.0857e16) ** 2 / Msun; K4 = 4 * np.pi * G / c ** 2 * Mpc; EDG = [8.5, 10.3, 10.6, 10.8, 11.0]; MT = np.array([-0.009, -0.011, -0.015, 0.002, 0.007])
ZT = np.linspace(0, 8.0, 160001); CHI = {}
def dc(z, om):
    if om not in CHI: E = np.sqrt(om * (1 + ZT) ** 3 + 1 - om); CHI[om] = np.concatenate([[0], np.cumsum(0.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(ZT))]) * (c / (70e3 / Mpc)) / Mpc
    return np.interp(z, ZT, CHI[om])
# ---- RAW11's own head: lenses, its randoms, its patches (its text, run read only)
R11 = os.path.join(REPO, "closure_2026_12_09", "RAW11_g11a_raw_kids"); TX = open(os.path.join(R11, "raw11_stage.py")).read()
ns = dict(np=np, cKDTree=cKDTree, fits=fits, os=os, D=D, c=c, H0=70e3 / Mpc, Mpc=Mpc, RES=dict(counts={}), say=lambda s: None); exec(TX[TX.index("def DC(z"):TX.index("def patch_edges")], ns); exec(TX[TX.index("def patch_edges"):TX.index("# ---------------- lenses")], ns); exec(TX[TX.index("# ---------------- lenses"):TX.index("# positions: lenses then randoms")], ns)
LN = np.load(os.path.join(C, "lens.npz")); mbin = lambda l: np.where((l >= 8.5) & (l < 11), np.digitize(l, EDG) - 1, -1)
def footprint_randoms(n, seed, near=True):
    """uniform on the sky inside RAW11's boxes, within 0.05 deg of a W10 lens (its own rule), more of them; near=False: anywhere a source lies within 0.5 arcmin, no lens needed (DEPARTURES D5)"""
    rng = np.random.default_rng(seed); a, d = [], []; k = 0; bx = ns["boxes"]; ar = [(b[1] - b[0]) * (np.sin(np.radians(b[3])) - np.sin(np.radians(b[2]))) for b in bx]
    while k < n:
        for b, f in zip(bx, np.array(ar) / sum(ar)): m = int(400000 * f); u = rng.uniform(b[0], b[1], m); de = np.degrees(np.arcsin(rng.uniform(np.sin(np.radians(b[2])), np.sin(np.radians(b[3])), m))); r = (u - 180) % 360 if b[4] else u; ok = ns["ltree"].query_ball_point(ns["unitvec"](r, de), ns["chord"], return_length=True) > 0 if near else has_source(r, de); a.append(r[ok]); d.append(de[ok]); k += ok.sum()
    a, d = np.concatenate(a), np.concatenate(d); i = rng.permutation(len(a))[:n]; return a[i], d[i], rng
def has_source(r, d):
    global STREE
    if "STREE" not in globals(): STREE = cKDTree(ns["unitvec"](S["ra"][::3], S["dec"][::3]))
    return np.isfinite(STREE.query(ns["unitvec"](r, d), distance_upper_bound=2 * np.sin(np.radians(0.5 / 60) / 2))[0])
def positions(lst):
    """ra, dec, z, mass bin, chi(0.3) or None, log M*"""
    if lst == "W": return ns["lra"], ns["ldec"], ns["zA"], ns["lbin"], ns["chiA"], np.asarray(ns["ln"]["logM"])
    if lst == "Wr1": s = ns["rsrc"]; return ns["rra"], ns["rdec"], ns["rzA"], ns["rbin"], ns["rchiA"], np.asarray(ns["ln"]["logM"])[s]
    if lst in ("B", "V8", "WmB", "both", "Bm0", "Vm0", "WV"):
        if lst == "WmB": j = LN["row_W"]; l = (LN["mbest"] + LN["fs1"])[j] + 0.056
        elif lst == "WV": j = np.intersect1d(LN["row_W"], LN["row_V8"]); l = (LN["mbest"] + LN["fs8"])[j] + 0.056
        elif lst == "both": j = np.intersect1d(LN["row_W"], LN["row_B"]); l = (LN["mbest"] + LN["fs1"])[j] + 0.056
        else: k = "V8" if lst[0] == "V" else "B"; j, l = LN["row_" + k], LN["lm_" + k] - (0.056 if lst.endswith("m0") else 0)
        return LN["ra"][j], LN["dec"][j], LN["z"][j], mbin(l), None, l
    if lst in ("WrU", "VrU"): a, d, rng = footprint_randoms(1000000, dict(WrU=40, VrU=41)[lst], near=False); _, _, z, b, ch, l = positions("W" if lst[0] == "W" else "V8"); s = rng.choice(np.where(b >= 0)[0], len(a)); return a, d, z[s], b[s], None, l[s]
    if lst in ("WrM", "BrM", "Br1"): a, d, rng = footprint_randoms(255000 if lst == "Br1" else 1000000, dict(WrM=30, BrM=31, Br1=32)[lst]); _, _, z, b, ch, l = positions(lst[0]); s = rng.choice(np.where(b >= 0)[0], len(a)); return a, d, z[s], b[s], None, l[s]
NZ = fits.open(os.path.join(REPO, "reviews", "claude_closure_review_2026_11_29", "rule6", "kids1000_inputs", "xipm_KIDS1000.fits"))["NZ_SOURCE"].data; ZM = np.asarray(NZ["Z_MID"], "f8"); PZ = np.array([NZ[f"BIN{i}"] for i in range(1, 6)], "f8"); PZ /= PZ.sum(1, keepdims=True); TE = np.array([0.1, 0.3, 0.5, 0.7, 0.9, 1.2])
S = np.load(os.path.join(C, "src.npz")); zv = S["zv"]; TB = np.clip(np.searchsorted(TE, zv, side="left") - 1, 0, 4); wz = np.bincount(S["zi"], weights=S["w"], minlength=len(zv)); zbar = np.array([(wz * zv)[TB == t].sum() / wz[TB == t].sum() for t in range(5)]); mz = MT[TB]
VAR = ["pt", "tomo", "mix", "shift", "mixpz", "all", "dz0.1", "dz0.3", "scom", "wonly", "Mw", "mixMw"]
def tables(zl, chil, lm, om, var):
    """k (inverse critical density, SI) and weight factor g per position, estimator and Z_B value"""
    n = len(zl); K = np.zeros((n, len(var), len(zv))); GF = np.zeros_like(K); Dl = chil / (1 + zl); cz = dc(zv, om); cm = dc(ZM, om); beta = lambda ch: np.clip(1 - ch[:, None] / cm[None], 0, None)
    pt = K4 * Dl[:, None] * np.clip(1 - chil[:, None] / cz[None], 0, None); be = beta(chil) @ PZ.T; cut = zv[None] > zl[:, None] + 0.2; W = cut * wz[None]; mix = (W[:, :, None] * be[:, TB][:, :, None]).sum((1, 2)) / np.maximum(W.sum(1), 1e-300)
    for v, nm in enumerate(var):
        ct = cut
        if nm in ("pt", "scom", "wonly", "Mw"): k = pt
        elif nm.startswith("dz"): k = pt; ct = zv[None] > zl[:, None] + float(nm[2:])
        elif nm == "tomo": k = K4 * Dl[:, None] * be[:, TB]
        elif nm in ("mix", "mixMw"): k = np.repeat((K4 * Dl * mix)[:, None], len(zv), 1)
        elif nm == "shift": k = K4 * Dl[:, None] * np.array([np.clip(1 - chil[:, None] / np.maximum(dc(np.maximum(ZM + zv[i] - zbar[TB[i]], 1e-3), om), 1e-9)[None], 0, None) @ PZ[TB[i]] for i in range(len(zv))]).T
        elif nm == "all": pa = np.array([wz[TB == t].sum() for t in range(5)]) @ PZ / wz.sum(); k = np.repeat((K4 * Dl * (beta(chil) @ pa))[:, None], len(zv), 1)
        elif nm == "mixpz":
            a = 0
            for x, h in zip(*np.polynomial.hermite.hermgauss(5)): zz = np.maximum(zl + np.sqrt(2) * x * 0.02 * (1 + zl), 0.01); ch = dc(zz, om); b2 = beta(ch) @ PZ.T; a = a + h / np.sqrt(np.pi) * ch / (1 + zz) * (W * b2[:, TB]).sum(1) / np.maximum(W.sum(1), 1e-300)
            k = np.repeat((K4 * a)[:, None], len(zv), 1)
        if nm == "scom": k = k * (1 + zl[:, None]) ** 2
        g = np.where(ct & (k > 0), k ** 2, 0.0)
        if nm == "wonly": g = np.where(g > 0, 1.0, 0.0)
        if nm.endswith("Mw"): g = g * 10 ** (lm[:, None] - 10.6)
        K[:, v] = np.where((k > 0) | ~ct, k, -1e-300); GF[:, v] = g        # behind the cut but k = 0: counted for the five-source rule only
        K[:, v] = np.where(ct, K[:, v], 0.0)
    return K, GF
ALL = VAR; FEW = ["pt", "tomo", "mix", "mixpz"]
JOBS = {"W": ("W", 0.3, 1, 1, ALL), "Wr1": ("Wr1", 0.3, 1, 1, ALL), "WrM": ("WrM", 0.3, 1, 1, ALL), "B": ("B", 0.3, 1, 1, ALL), "BrM": ("BrM", 0.3, 1, 1, ALL),
        "W_om": ("W", 0.2793, 1, 1, FEW), "WrM_om": ("WrM", 0.2793, 1, 1, FEW), "B_om": ("B", 0.2793, 1, 1, FEW + ["mixMw"]), "BrM_om": ("BrM", 0.2793, 1, 1, FEW + ["mixMw"]), "V8_om": ("V8", 0.2793, 1, 1, FEW), "Bm0_om": ("Bm0", 0.2793, 1, 1, FEW), "both_om": ("both", 0.2793, 1, 1, FEW), "WmB_om": ("WmB", 0.2793, 1, 1, FEW),
        "W_rc": ("W", 0.3, 0, 1, ["pt", "scom"]), "WrM_rc": ("WrM", 0.3, 0, 1, ["pt", "scom"]), "W_ed": ("W", 0.3, 1, 1.0312, ["pt"]), "WrM_ed": ("WrM", 0.3, 1, 1.0312, ["pt"]),
        "WrU": ("WrU", 0.3, 1, 1, ALL), "VrU_om": ("VrU", 0.2793, 1, 1, FEW), "VrU": ("VrU", 0.3, 1, 1, FEW), "V8": ("V8", 0.3, 1, 1, ALL), "Vm0_om": ("Vm0", 0.2793, 1, 1, FEW), "WV_om": ("WV", 0.2793, 1, 1, FEW), "V8_mut": ("V8", 0.3, 1, 1, ALL), "V8_om_mut": ("V8", 0.2793, 1, 1, FEW),
        "Br1": ("Br1", 0.3, 1, 1, ALL), "Br1_om": ("Br1", 0.2793, 1, 1, FEW), "Wr1_om": ("Wr1", 0.2793, 1, 1, FEW), "Wr1_rc": ("Wr1", 0.3, 0, 1, ["pt", "scom"]), "Wr1_ed": ("Wr1", 0.3, 1, 1.0312, ["pt"]),
        "W_inj": ("W", 0.3, 1, 1, ["pt", "tomo"]), "W_rot": ("W", 0.3, 1, 1, ["pt"]), "Wr1_rot": ("Wr1", 0.3, 1, 1, ["pt"]), "W_mut": ("W", 0.3, 1, 1, ALL), "B_om_mut": ("B", 0.2793, 1, 1, FEW + ["mixMw"])}
def run(job, part="0/1"):
    lst, om, proper, ef, var = JOBS[job]; i, n = map(int, part.split("/")); a, d, z, b, ch, lm = positions(lst); pt = ns["apply_edges"](a, d, ns["Q"], 200); sel = np.where(b >= 0)[0][i::n]; a, d, z, b, lm, pt = a[sel] % 360, d[sel], z[sel], b[sel], lm[sel], pt[sel]; ch = dc(z, om) if ch is None or om != 0.3 else ch[sel]
    ed = np.logspace(np.log10(0.03), np.log10(3.0), 16) * ef; out = np.zeros((800, len(var), 8, 15)); sc = ch / (1 + z) if proper else ch; th = 3.0 * (1 + z) / ch if proper else 3.0 * ef / ch
    if ef != 1: th = th * ef
    lib = ctypes.CDLL(os.path.join(C, "stack.so")); f8 = lambda x: np.ascontiguousarray(x, "f8").ctypes.data_as(ctypes.c_void_p); src = {k: np.ascontiguousarray(S[k]) for k in ("ra", "dec", "e1", "e2", "w", "zi", "start")}
    if job.endswith("_mut"): src["e1"] = src["e1"] * np.float32(1.2); src["e2"] = src["e2"] * np.float32(1.2)
    p = lambda x: x.ctypes.data_as(ctypes.c_void_p); inj = 40.0 / KG2SUN if job.endswith("inj") else 0.0; D8 = ctypes.c_double
    for j in range(0, len(a), 4000):
        s = slice(j, j + 4000); K, GF = tables(z[s], ch[s], lm[s], om, var); arr = [np.ascontiguousarray(x[s], "f8") for x in (a, d, sc, th)]; g = np.ascontiguousarray(b[s] * 200 + pt[s], "i4"); zk = np.ascontiguousarray(np.maximum(K[:, 0], 0))
        lib.stack(ctypes.c_int64(len(g)), *map(p, arr), p(g), len(var), len(zv), p(K), p(GF), p(mz), p(src["start"]), D8(float(S["SW"])), p(src["ra"]), p(src["dec"]), p(src["e1"]), p(src["e2"]), p(src["w"]), p(src["zi"]), p(ed), D8(inj), D8(1.0 if job.endswith("rot") else 0.0), p(zk), p(out))
        if j % 80000 == 0: print(f"{job} {part}: {j:,}/{len(a):,} [{time.time() - T0:.0f} s]", flush=True)
    np.savez(os.path.join(C, f"sum_{job}_{i}of{n}.npz"), out=out.reshape(4, 200, len(var), 8, 15), n=np.bincount(b * 200 + pt, minlength=800).reshape(4, 200), var=var); print(f"{job} {part} done [{time.time() - T0:.0f} s]", flush=True)
if __name__ == "__main__":
    for q in sys.argv[1].split(","): run(q, sys.argv[2] if len(sys.argv) > 2 else "0/1")
