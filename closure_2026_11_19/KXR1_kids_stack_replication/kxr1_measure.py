"""KXR1 re-measurement of the M3 clusters on the KiDS-1000 SOM-gold catalogue already on disk (cache from kxr1_extract.py).
Estimator: F1's esd() copied from X2's x2_replay.py (verbatim F1 L19-L117): Z_B cut, Sigma_crit^-1 with F1's DM(z, h) table,
weights w Sigma_crit^-2, tangential ESD / (1 + m), m = -0.01, 8 log bins 0.15-3 Mpc. h 0.672 only.
Variants (same 10 random positions per cluster, 1-3 deg, seed 20261119, F1's acceptance count > 0.5 x cluster count):
  xfit_zl+0.2   X-ray fit centre (RA_XFIT), Z_B > z_l + 0.2 (the record's choice; KA2 against X7's Draw)
  xfit_zl+0.4   X-ray fit centre, Z_B > z_l + 0.4
  det_zl+0.2    catalogue detection position (RA, DEC), Z_B > z_l + 0.2
Writes kxr1_measure[_MUTATE].npz and .out into this folder. --mutate: e2 sign flipped, first 8 clusters (KA2 must FAIL).
Usage: python -I kxr1_measure.py <kids cache dir> [--mutate]"""
import os, sys, json, time, resource, numpy as np
from scipy.interpolate import PchipInterpolator
from astropy.io import fits
T0 = time.time(); HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
MUT = "--mutate" in sys.argv; ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]; CACHE = ARGS[0]; TAG = "_MUTATE" if MUT else ""
OUTL = []
def say(*a): s = " ".join(str(x) for x in a); print(s, flush=True); OUTL.append(s)
G = 6.674e-11; C = 2.998e8; MSUN = 1.989e30; MPC = 3.0857e22; KG_PC2 = MSUN / (3.0857e16) ** 2
zb_ = [0.510, 0.706, 0.934, 1.321, 1.484, 2.330]; DMr = [13.588, 17.351, 21.576, 27.601, 30.512, 38.988]
DHb = 21.863 + (21.863 - 19.455) / (0.706 - 0.510) * (0.510 - 0.295); DMb = np.sqrt(7.942 ** 3 / (0.295 * DHb))
PCH = PchipInterpolator(np.r_[0, 0.295, zb_], np.r_[0, DMb, DMr]); HRD = 101.54
def DM(z, h): return PCH(np.minimum(np.asarray(z, float), 2.33)) * HRD / h
H = 0.672; HSALL = {"h070": 0.70, "h0672": 0.672, "h0686": 0.686}
CELL = 0.2; NRA = int(round(360 / CELL)); ZBMAX = 1.2
EDGES = np.logspace(np.log10(0.15), np.log10(3.0), 9); M_BIAS = -0.01
S = {}
def remap():
    global CELLS
    import gc; S.clear(); CELLS = None; gc.collect()
    S.update({k: np.load(os.path.join(CACHE, f"{k}.npy"), mmap_mode="r") for k in ("ra", "dec", "e1", "e2", "w", "zb", "cell")}); CELLS = S["cell"]
remap(); say(f"sources in cache {len(CELLS):,}")
def gather(ra, de, th_deg):
    d0 = int(np.floor((de - th_deg + 90) / CELL)); d1 = int(np.floor((de + th_deg + 90) / CELL))
    dra = th_deg / max(np.cos(np.radians(min(abs(de) + th_deg, 89.0))), 1e-3); idx = []
    for di in range(d0, d1 + 1):
        r0 = int(np.floor(((ra - dra) % 360) / CELL)); n = int(np.ceil(2 * dra / CELL)) + 1
        cells = (np.arange(r0, r0 + n) % NRA) + di * NRA
        lo = np.searchsorted(CELLS, cells, "left"); hi = np.searchsorted(CELLS, cells, "right")
        idx += [np.arange(a, b) for a, b in zip(lo, hi) if b > a]
    return np.concatenate(idx) if idx else np.zeros(0, int)
def esd(ra, de, zl, dz):
    """F1 esd() (tangential), aperture as F1 (max over F1's three h), Z_B > z_l + dz, h 0.672 distances."""
    thmax = max(3.0 / (DM(zl, h) / (1 + zl)) for h in HSALL.values()) * 1.02
    ii = gather(ra, de, np.degrees(thmax))
    if ii.size < 10: return None
    zs = np.asarray(S["zb"][ii], float); keep = (zs > zl + dz) & (zs <= ZBMAX); ii = ii[keep]; zs = zs[keep]
    rs = np.asarray(S["ra"][ii]); ds = np.asarray(S["dec"][ii]); e1 = np.asarray(S["e1"][ii], float); e2 = np.asarray(S["e2"][ii], float); ws = np.asarray(S["w"][ii], float)
    if MUT: e2 = -e2
    dra = (np.radians(rs) - np.radians(ra)) * np.cos(np.radians(de)); dra = (dra + np.pi) % (2 * np.pi) - np.pi; dde = np.radians(ds) - np.radians(de)
    th = np.hypot(dra, dde); phi = np.arctan2(dde, dra); et = -(e1 * np.cos(2 * phi) - e2 * np.sin(2 * phi))
    DlM = float(DM(zl, H)); Dl = DlM / (1 + zl); DMs = DM(zs, H)
    isc = np.clip(4 * np.pi * G / C ** 2 * (Dl * MPC) * ((DMs - DlM) / (1 + zs)) / (DMs / (1 + zs)), 0, None)
    k = np.digitize(th * Dl, EDGES) - 1; g = (k >= 0) & (k < 8) & (isc > 0); ww = ws * isc ** 2; val = et / np.where(isc > 0, isc, 1)
    num = np.bincount(k[g], (ww * val)[g], 8); den = np.bincount(k[g], ww[g], 8); var = np.bincount(k[g], (ww ** 2 * val ** 2)[g], 8)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.nan_to_num(num / den / KG_PC2 / (1 + M_BIAS)), np.nan_to_num(np.sqrt(var) / den / KG_PC2, nan=1e9), den, int(g.sum())
# ---------------------------------------------------------------- the M3 clusters (X7's list, tercile as the grader)
X = np.load(os.path.join(REPO, "rebuild_2026_10_22", "X7_cluster_core_significance", "x7_measure_percluster.npz"))
Mg = np.asarray(X["Mgas500"], float); M3 = np.where(np.digitize(Mg, np.quantile(Mg, [1 / 3, 2 / 3])) == 2)[0]
E = fits.open(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"))[1].data; idx = {str(s).strip(): k for k, s in enumerate(E["NAME"])}
CL = []
for j in M3:
    r = E[idx[str(X["name"][j]).strip()]]; assert abs(float(r["RA_XFIT"]) - X["ra"][j]) < 1e-9 and abs(float(r["BEST_Z"]) - X["z"][j]) < 1e-9
    CL.append(dict(name=str(X["name"][j]), j=int(j), ra=float(r["RA_XFIT"]), dec=float(r["DEC_XFIT"]), rad=float(r["RA"]), decd=float(r["DEC"]), z=float(r["BEST_Z"])))
if MUT: CL = CL[:8]
VARS = [("xfit_zl+0.2", "x", 0.2), ("xfit_zl+0.4", "x", 0.4), ("det_zl+0.2", "d", 0.2)]
rng = np.random.default_rng(20261119); OUT = {v: dict(D=[], E=[], Draw=[], Rmean=[], den=[], n=[], nr=[]) for v, _, _ in VARS}
for c_i, cl in enumerate(CL):
    if c_i % 15 == 14: remap()
    pos = [(rng.uniform(0, 2 * np.pi), rng.uniform(1, 3)) for _ in range(10)]
    for v, cen, dz in VARS:
        ra, de = (cl["ra"], cl["dec"]) if cen == "x" else (cl["rad"], cl["decd"])
        m = esd(ra, de, cl["z"], dz)
        rnd = []
        for a, s in pos:
            rr = esd((cl["ra"] + s * np.cos(a) / np.cos(np.radians(cl["dec"]))) % 360, cl["dec"] + s * np.sin(a), cl["z"], dz)
            if rr is not None and m is not None and rr[3] > 0.5 * m[3]: rnd.append(rr[0])
        Rm = np.mean(rnd, 0) if rnd else np.zeros(8)
        o = OUT[v]; o["Draw"].append(m[0]); o["Rmean"].append(Rm); o["D"].append(m[0] - Rm); o["E"].append(m[1]); o["den"].append(m[2]); o["n"].append(m[3]); o["nr"].append(len(rnd))
    if (c_i + 1) % 20 == 0: say(f"  {c_i + 1}/{len(CL)} clusters [{time.time() - T0:.0f} s, RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9:.2f} GB]")
# ---------------------------------------------------------------- KA2: raw cluster-centred ESD equals X7's Draw (h 0.672)
Dr = np.array(OUT["xfit_zl+0.2"]["Draw"]); ref = X["Draw"][[c["j"] for c in CL], 1]; dmax = float(np.max(np.abs(Dr - ref))); sc = float(np.max(np.abs(ref)))
ka2 = dmax <= 1e-6 * sc; say(f"KA2 {'PASS' if ka2 else 'FAIL'}: max |Draw_mine - Draw_X7| {dmax:.3e} (scale {sc:.1f}) for {len(CL)} M3 clusters; line 1e-6 x scale")
Eref = X["E"][[c["j"] for c in CL], 1]; say(f"     E agreement max rel {float(np.max(np.abs(np.array(OUT['xfit_zl+0.2']['E']) / Eref - 1))):.2e}")
for v, _, _ in VARS: say(f"  {v}: sources per cluster median {int(np.median(OUT[v]['n'])):,}; randoms accepted min {min(OUT[v]['nr'])} median {int(np.median(OUT[v]['nr']))}")
pk = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9; say(f"peak RSS {pk:.2f} GB; runtime {time.time() - T0:.0f} s")
sav = dict(name=np.array([c["name"] for c in CL]), variants=np.array([v for v, _, _ in VARS]))
for v, _, _ in VARS:
    for k_, a_ in OUT[v].items(): sav[f"{v}_{k_}"] = np.array(a_)
np.savez_compressed(os.path.join(HERE, f"kxr1_measure{TAG}.npz"), **sav); open(os.path.join(HERE, f"kxr1_measure{TAG}.out"), "w").write("\n".join(OUTL) + "\n")
sys.exit(0 if (ka2 or MUT) else 1)
