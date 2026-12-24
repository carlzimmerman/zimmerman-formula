#!/usr/bin/env python3
"""WBM11, after the readings, at the second program's request: does the directions test read low when the made-up pairs hold part B's hidden stars?  python3 -B wbm11_bias.py LIST POPULATION"""
import sys, json
from wbm11_slip import *
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_05/DR4RW1_ruwe_model_recalibrated_on_dr4"))
import rw1_comp as RC1
POP = {"central": "C", "more": "HI", "fewer": "LO"}
l, which = sys.argv[1:3]; S = np.load(os.path.join(OUT, "stars.npz")); p = load(l, S); p = cutout(p, p["strong"]); t = Test(p, real_pool()); pool, sl = clean_pool(), track(); c = np.concatenate([p["st"]["ruwe" + n] for n in "12"]); cores = np.minimum(c[np.isfinite(c)], 1.05); g = np.random.default_rng(31); real = json.load(open(os.path.join(HERE, "wbm11_A.json")))["main"]["lists"][l]; K, M, D = [], [], []
for k2 in (1.17, 1.69, 2.5, 3.5):
    x = []
    for _ in range(10): o = make_slip(p, k2 ** .5, pool, g, RC1.pop_of(POP[which]), sl, cores); q = np.isfinite(o["s"]); s = np.where(q, o["s"], 9.); w = t.w(s) * q; x.append(t.k2(float((w * np.cos(2 * o["f"])).sum() / t.nrm)))
    K.append(k2); M.append(np.mean(x)); D.append(np.std(x, ddof=1)); print("%-9s %-8s planted %.2f with hidden stars: found %.2f +- %.2f" % (NAME[l], which, k2, M[-1], D[-1]), flush=True)
b = np.polyfit(K, M, 1); print("%-9s %-8s real reads %.2f +- %.2f, which is what %.2f +- %.2f gives" % (NAME[l], which, real["k2"], real["err"], (real["k2"] - b[1]) / b[0], real["err"] / b[0]))
json.dump(dict(k2=(real["k2"] - b[1]) / b[0], err=real["err"] / b[0], slope=b[0], zero=b[1]), open(os.path.join(HERE, "wbm11_bias_%s_%s.json" % (l, which)), "w"))
