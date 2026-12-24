#!/usr/bin/env python3
"""WBM12 part A: is redness mass?  Orbits against pair speeds, by the frozen rules.   python3 -B wbm12_A.py"""
import json
from wbm12_lib import *
tr = track(); S = np.load(os.path.join(EXT, "wbm11/stars.npz")); d = systems(tr); P = {l: pairs(tr, l, S) for l in LISTS}; Y = {l: np.log(P[l]["v"] / P[l]["vc"]) for l in LISTS}; J = {}
rw = lambda p: np.fmax(p["st"]["ruwe1"], p["st"]["ruwe2"]); B = lambda p, lo, hi: (np.minimum(p["MG1"], p["MG2"]) >= lo) & (np.maximum(p["MG1"], p["MG2"]) <= hi)
xs = lambda p: np.maximum(abs(p["st"]["bp_rp1"] - tr(p["MG1"])), abs(p["st"]["bp_rp2"] - tr(p["MG2"])))


def row(nm, ko, kp, lists=LISTS, vote=True):
    o = orbit_fit(d, ko); p = pair_fit({l: P[l] for l in lists}, Y, {l: kp(P[l]) for l in lists}); bo, eo, bp, ep = o["b"][2], o["err"][2], p["b"][0], p["err"][0]; j = np.hypot(eo, ep); w = "REDNESS IS MASS" if bo >= 2.5 * eo and abs(bp - bo) <= 2 * j else "NOT MASS ALONE" if bp - bo >= 2.5 * j else "CANNOT TELL"
    J[nm] = dict(word=w, vote=vote, b_orbit=bo, e_orbit=eo, b_pairs=bp, e_pairs=ep, n_orbit=o["n"], n_pairs=p["n"], level=o["b"][0], e_level=o["err"][0], bright_orbit=o["b"][1], e_bright_orbit=o["err"][1], bright_pairs=p["b"][1], e_bright_pairs=p["err"][1], scatter=o["scatter"]); print("%-26s orbits %+.2f +- %.2f (%d)  pairs %+.2f +- %.2f (%d)  %s%s | brightness per mag: orbits %+.3f +- %.3f, pairs %+.3f +- %.3f; level at MG 6 %+.3f +- %.3f, scatter %.2f" % (nm, bo, eo, o["n"], bp, ep, p["n"], w, "" if vote else " (no vote)", o["b"][1], o["err"][1], p["b"][1], p["err"][1], o["b"][0], o["err"][0], o["scatter"]), flush=True)


m = both(d); A = lambda p: B(p, 4.5, 8.5)
row("MAIN", m, A); row("both beyond MG 5", both(d, 5.), lambda p: B(p, 5., 8.5)); row("excess below 0.2", m & (abs(d["e"]) < .2), lambda p: A(p) & (xs(p) < .2)); row("mass error below 0.15", m & (d["s1"] < .15) & (d["s2"] < .15), A); row("pairs' RUWE below 1.05", m, lambda p: A(p) & (rw(p) < 1.05)); row("old lists", m, A, ("U", "R", "cU", "cR")); row("new lists", m, A, ("N", "cN")); row("down to MG 2", both(d, 2.), lambda p: B(p, 2., 8.5), vote=False)
w = {r["word"] for r in J.values() if r["vote"]}; print("PART A:", J["MAIN"]["word"], "(FRAGILE)" if len(w) > 1 else "(no voting row changes it)")
json.dump(J, open("wbm12_A.json", "w"), indent=1)
