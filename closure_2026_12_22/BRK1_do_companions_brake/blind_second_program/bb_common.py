"""BRK1 blind second program: shared settings and the cached inputs. Own code except wfi5_lib (allowed by the criteria).
Information only; kappa = 1/2, 5.41 and L* are FITTED; no footing enters here."""
import os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
BIG = os.path.join(REPO, "_external_data", "brk1_blind"); CACHE = os.path.join(BIG, "cache")
os.environ.setdefault("WFI5_CAT", os.path.join(REPO, "_external_data", "wfi10", "ML", "bgs-groups-dr1-v1.0.fits"))
os.environ.setdefault("WFI5_CACHE", CACHE)
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_22", "WFI5_missing_companions"))
import numpy as np
import wfi5_lib as L

CB = np.array([9.5, 10.0, 10.3, 10.6, 10.9, 11.55])            # companions' log star mass bins
GRID_M = np.array([11.7, 12.1, 12.5, 12.9, 13.3, 13.8])        # hosts' log virial mass for the orbit model
MUE = np.linspace(-2.6, 0.0, 10); XE = np.array([0, .12, .2, .3, .42, .56, .72, 1.0])   # mass ratio (log10, peak over host now) and distance / virial radius
KG = np.array([0, .03, .07, .13, .2, .3, .42, .6, .85, 1.2, 1.7, 2.5, 3.8, 6.0])        # total braking constant


def world(): return L.cached("world", L.world)
def ptab(): return L.cached("ptab", lambda: L.ptable(world()))
def sky(s): return L.cached("sky_" + s, lambda: L.sky(world(), ptab(), s))


def um_small():
    """as wfi5_lib.um, but hosts above 10.25 only (smaller file)"""
    d = np.memmap(os.path.join(L.EXT, "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin"), L.DT, "r"); g = []
    for i in range(0, len(d), 2000000):
        x = d[i:i + 2000000]; g.append(np.array(x[(x['obs_sm'] > 10 ** 8.85) & ((x['flags'] & 16) == 0)]))
    g = np.concatenate(g); lm = np.log10(g['obs_sm'].astype(float)); f = 1e3 * L.ASC / L.HS; H = 100 * np.sqrt(.307 / L.ASC ** 3 + .693) * L.HS / 1e3
    pos, vel = g['pos'][:, :3].astype(float) * f, g['pos'][:, 3:].astype(float); host = np.flatnonzero(lm > 10.25); cen = g['upid'] == -1
    return dict(lm=lm, host=host, P=L.pairs(pos, vel, 250 * f, H, host, L.CONV), V=(250 / L.HS * L.CONV) ** 3, cen=cen, orph=(g['flags'] & 8) > 0, ss=np.log10(np.maximum(g['obs_sfr'], 1e-6)).astype(float) - lm,
                Mv=(np.where(cen, g['m'], g['mp']) / L.HS).astype(float), Rv=(g['r'] * L.ASC / L.HS * L.CONV).astype(float), up=g['upid'].copy(), id=g['id'].copy(),
                cell=(np.floor(pos / (250 * f) * 3).astype(int) % 3 * [9, 3, 1]).sum(1))


if __name__ == "__main__":
    import time
    t = time.time()
    if sys.argv[1] == "sky":
        world(); print("world", time.time() - t, flush=True); ptab(); print("ptab", time.time() - t, flush=True)
        for s in L.SM: sky(s); print(s, time.time() - t, flush=True)
    if sys.argv[1] == "um":
        S = L.cached("um_small", um_small); print("um", time.time() - t, len(S["lm"]), len(S["host"]), [len(p["I"]) for p in S["P"]], "lowest host mass kept 10.25", flush=True)
