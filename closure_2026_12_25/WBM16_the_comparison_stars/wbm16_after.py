#!/usr/bin/env python3
"""WBM16, AFTER the reading, no vote: why do only 42 of 100 of Gaia's accelerations bend here (gate G3)? Are the others weak bends just under the line, or no bends at all?
python3 -B wbm16_after.py > wbm16_after.out"""
import os, sys, glob; sys.argv = ["x", "none"]; import numpy as np; import wbm16_count as W16
T, L, F, W, X = W16.tables(); D = F["D"] / X["k"][np.searchsorted(X["ed"], X["g"])]; low = F["low"] / X["k"][np.searchsorted(X["ed"], X["g"])]
typ = {}
for f in glob.glob(os.path.join(W16.ROOT, "real_research/data/widebinaries/dr4ea1/nss_cache/NssAccelerationAstro/*.npz")):
    z = np.load(f); typ.update(zip(z["source_id"].tolist(), z["solution_type"].tolist()))
ru = W16.catalogue(F["sid"])["ruwe"] if "ruwe" in W16.catalogue(F["sid"][:2]) else np.full(len(D), np.nan)
def line(lab, i):
    d = D[i]; q = np.quantile(d, (.1, .25, .5, .75, .9)); print("%-46s %6d stars; D at 10, 25, 50, 75, 90 in 100: %s; above 5.99: %.2f; above 13.8: %.2f; above 30: %.2f; middle visits %d" % (lab, len(d), q.round(1).tolist(), (d > 5.99).mean(), (d > 13.8).mean(), (d > 30).mean(), np.median(F["nu"][i])))
un = X["fa"][(W["fk"] == 0) & (X["fa"] >= 0)]; fa = X["fa"][(W["fk"] == 1) & (X["fa"] >= 0)]; t = (X["ca"] >= 0) & W["teach"] & (W["ck"] == 1); ca = X["ca"][t]
line("field, on no list", un); line("field, acceleration", fa); line("teacher controls, acceleration", ca); al = np.r_[fa, ca]
st = np.array([typ.get(int(s), "none") for s in F["sid"][al]])
for s in np.unique(st): line("   both, kind " + s, al[st == s])
for lab, m in (("G below 13", X["g"][al] < 13), ("G 13 to 15.1", (X["g"][al] >= 13) & (X["g"][al] < 15.1)), ("G above 15.1", X["g"][al] >= 15.1)): line("   both, " + lab, al[m])
if np.isfinite(ru).any():
    for a, b in ((0, 1.1), (1.1, 1.25), (1.25, 1.4)): line("   both, RUWE %.2f to %.2f" % (a, b), al[(ru[al] >= a) & (ru[al] < b)])
# if the missed ones were no bends at all they would look like stars on no list
m = al[D[al] <= 13.8]; u = un[D[un] <= 13.8]; print("under the line only: middle D of the accelerations %.1f, of stars on no list %.1f; share above 5.99 is %.2f against %.2f" % (np.median(D[m]), np.median(D[u]), (D[m] > 5.99).mean(), (D[u] > 5.99).mean()))
# share of the accelerations that must be 'no bend at all' at most: counted at the lowest D, where only straight stars lie (D below 1.39 = half of the chance ones)
s = (D[al] < np.median(D[un])).mean() / .5; print("at most %.2f +- %.2f of the accelerations can be straight stars (counted below the middle D of stars on no list)" % (s, 2 * np.sqrt((D[al] < np.median(D[un])).mean() / len(al))))
