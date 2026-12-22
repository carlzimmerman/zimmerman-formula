#!/usr/bin/env python3
"""MSS1 step 2b (DEPARTURES D2): LVM1's light side with 60 random points per host, masses as published (old) and corrected (new). python3 -W ignore -B mss1_randoms.py sums <old|new> | check | grade <old|new> | sets -> _external_data/mss1/, corrected/lvm1_real_<tree>_60.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, glob, json, shutil, subprocess, time; sys.dont_write_bytecode = True; import numpy as np
from mss1_build import REPO, SR, X, C22, LANES, HERE
LV = LANES[1]; M = os.path.join(X, "mss1"); T2 = lambda t: os.path.join(M, f"light60_{t}"); RT = dict(old=REPO, new=SR); U = np.r_[478.71013021618904, 478.71013021618904, 1, 1, 1][:, None]      # DEPARTURES D3: FSK1's stage() turns the first two sums into Msun/pc^2 (its KG2SUN) after the loop; the stored sums are before it
def sums(t):
    sys.path.insert(0, os.path.join(RT[t], C22, "FSK1_crowding_on_fresh_sky")); sys.argv = ["x"]; from fsk1_shear import lib, legacy, randoms, run, patches, DC, NP; from astropy.io import fits
    L = np.load(os.path.join(RT[t], "_external_data", "lvm1", "light.npz")); S = np.load(os.path.join(X, "fsk1", "sky.npz")); D = fits.open(os.path.join(X, "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; h = L["h"]; ra, z = np.array(D["RA"], float)[h], L["z"]; H = S["FRESH"] | S["OLD"]; q = patches(ra); pa = L["patch"]; ch = DC(z); G_ = legacy(); lb = {"": lib(.2), "3": lib(.3)}; out = {"": [], "3": []}; t0 = time.time()
    for s in range(101, 113):
        P = randoms(H, S, q, pa, np.random.default_rng(s), 5)
        for k in lb: out[k].append(sum(run(lb[k], G_, P[a * len(h):(a + 1) * len(h), 0], P[a * len(h):(a + 1) * len(h), 1], z, ch, NT=2) for a in range(5)))
        print(t, "set", s, f"{time.time() - t0:.0f} s", flush=True)
    np.savez(os.path.join(M, f"randoms_{t}.npz"), Or=np.array(out[""]), Or3=np.array(out["3"]))
def check():
    """known answer: with LVM1's own seed this path gives back LVM1's own random sums, and the 12 sets scatter as those do"""
    sys.path.insert(0, os.path.join(REPO, C22, "FSK1_crowding_on_fresh_sky")); from fsk1_shear import lib, legacy, randoms, run, patches, DC, KG2SUN; from astropy.io import fits; assert abs(KG2SUN - U[0, 0]) < 1e-9
    L = np.load(os.path.join(REPO, "_external_data", "lvm1", "light.npz")); S = np.load(os.path.join(X, "fsk1", "sky.npz")); h = L["h"]; n = len(h); ra = np.array(fits.open(os.path.join(X, "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data["RA"], float)[h]; P = randoms(S["FRESH"] | S["OLD"], S, patches(ra), L["patch"], np.random.default_rng(2), 5); ch = DC(L["z"]); G_ = legacy(); lb = lib(.2)
    O = sum(run(lb, G_, P[a * n:(a + 1) * n, 0], P[a * n:(a + 1) * n, 1], L["z"], ch, NT=2) for a in range(5)) * U; d = float(np.max(np.abs(O - L["Or"])) / np.max(np.abs(L["Or"]))); red = L["lone"] & L["red"]; sg = lambda o: np.array([o[red][:, 0, 3 * r:3 * r + 3].sum() / o[red][:, 2, 3 * r:3 * r + 3].sum() for r in range(3)]); Q = np.load(os.path.join(M, "randoms_old.npz"))["Or"] * U; v = np.array([sg(q) for q in Q]); own = sg(L["Or"]); ok = d < 1e-9 and bool(np.all(np.abs(own - v.mean(0)) < 4 * v.std(0, ddof=1)))
    T = f"LVM1's own 5 points, seed 2, through this program: largest difference {d:.1e}; red random signal, Msun/pc^2: LVM1's {own.round(2).tolist()}, 12 sets mean {v.mean(0).round(2).tolist()}, scatter {v.std(0, ddof=1).round(2).tolist()} -> {'PASS' if ok else 'FAIL'}"; print(T); open(os.path.join(HERE, "mss1_randoms_check.out"), "w").write(T + "\n"); json.dump(dict(ok=bool(ok), diff=d), open(os.path.join(HERE, "mss1_randoms_check.json"), "w"))
def grade(t):
    """a tree of links in which only LVM1's folder and its light.npz are new; LVM1's own program runs there unedited"""
    r = T2(t); b = RT[t]; d = os.path.join(r, C22, LV); e = os.path.join(r, "_external_data", "lvm1"); os.makedirs(d, exist_ok=True); os.makedirs(e, exist_ok=True); ln = lambda a, c: os.path.lexists(c) or os.symlink(a, c)
    for n in os.listdir(b): n in (C22, "_external_data", ".git") or ln(os.path.join(b, n), os.path.join(r, n))
    for sub, no in ((C22, LV), ("_external_data", "lvm1")):
        for n in os.listdir(os.path.join(b, sub)): n in (no, "mss1") or n.startswith("MSS1") or ln(os.path.join(b, sub, n), os.path.join(r, sub, n))
    for f in glob.glob(os.path.join(b, C22, LV, "*.py")): shutil.copy(f, d)
    L = dict(np.load(os.path.join(b, "_external_data", "lvm1", "light.npz"))); Q = np.load(os.path.join(M, f"randoms_{t}.npz")); assert json.load(open(os.path.join(HERE, "mss1_randoms_check.json")))["ok"]; L.update(Or=Q["Or"].sum(0) * U, Or3=Q["Or3"].sum(0) * U, NR=60); np.savez(os.path.join(e, "light.npz"), **L); shutil.copy(os.path.join(b, "_external_data", "lvm1", "motion.npz"), e)
    for m in ("controls", "real"): subprocess.run([sys.executable, "-W", "ignore", "-B", "lvm1_grade.py", m], cwd=d, check=True, stdout=subprocess.DEVNULL)
    os.makedirs(os.path.join(HERE, "corrected"), exist_ok=True)
    for m in ("controls", "real"):
        for x in ("out", "json"): shutil.copy(os.path.join(d, f"lvm1_{m}.{x}"), os.path.join(HERE, "corrected", f"lvm1_{m}_{t}_60.{x}"))
def sets():
    O = []
    for t in ("old", "new"):
        code = f"import sys, numpy as np; sys.argv = ['x']; sys.path.insert(0, {os.path.join(T2(t), C22, LV)!r}); sys.path.append({HERE!r}); import lvm1_grade as lg; from mss1_randoms import U; Q = np.load({os.path.join(M, f'randoms_{t}.npz')!r}); f = []\nfor r in Q['Or'] * U:\n    lg.LT['Or'] = r; lg.LT['NR'] = 5; o, j = lg.both(lg.Light(), 'canonical'); f.append([j[0], o[0][0], o[1][0]])\nf = np.array(f); print('canonical f from each of the 12 sets of 5 points:', f[:, 0].round(2).tolist(), 'scatter %.3f (red %.3f, blue %.3f)' % tuple(f.std(0, ddof=1)))"
        O.append(f"[masses {'as published' if t == 'old' else 'corrected'}] " + subprocess.run([sys.executable, "-W", "ignore", "-B", "-c", code], check=True, capture_output=True, text=True).stdout.strip()); print(O[-1], flush=True)
    open(os.path.join(HERE, "mss1_randoms_sets.out"), "w").write("\n".join(O) + "\n")
if __name__ == "__main__": globals()[sys.argv[1]](*sys.argv[2:])
