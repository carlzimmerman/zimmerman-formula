#!/usr/bin/env python3
"""DOR1 recomputation 6: ALL17's best hand-set curves on the gate's lenses with the lens masses put right (F10), and on Li et al.'s lenses. ALL17's own curves and library, read only; matrices from dor1_lensfloor.py in scratch.
    DOR1_TMP=<scratch> nice -n 10 python3 -B dor1_all17.py -> dor1_all17.out / .json     Known answers on stored masses: 72.33 / 88.88 / 74.20 (ALL17's review).
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys
sys.dont_write_bytecode = True
H = os.path.dirname(os.path.abspath(__file__)); T = os.environ["DOR1_TMP"]; sys.path.insert(0, os.path.join(H, "..", "ALL17_one_candidate"))
import numpy as np, all17_lib as A
L = A.L; O = []; P = lambda s: (print(s, flush=True), O.append(s)); Li = np.load(os.path.join(H, "..", "..", "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT29_joint_lenses", "cache", "li.npz")); ii = Li["ALL"]; PL = np.linalg.inv(Li["C1"][np.ix_(ii, ii)]) * (64 - len(ii) - 2) / 63
cold = lambda keep, Mb: L.ev(keep, L.lump_gal(Mb), np.maximum(L.RG, 1e-9) * 1e3, "lens") * L.lump(L.lump_gal(Mb), L.RG * 1e3, 0.3)
def on(k, f, keep): R = np.load(os.path.join(T, f"resp_{k}_{f}.npz")); return A.g11a(R["m0"] + np.einsum("aik,ak->i", R["R60"], np.array([np.diff(cold(keep, 10 ** x), prepend=0.0) for x in R["lga"]])))
def li(f, keep):
    m = 0.0
    for w, mm, TT in ((Li["W1_A"], 10 ** Li["u1"], None), (0.013 * Li["W2_A"], 3 * 10 ** Li["u2"], Li["TH"])):
        for j in np.where(w > 0)[0]: m = m + w[j] * ((Li["TL"] if TT is None else TT[j]) @ np.diff(L.base(mm[j], L.RG * 1e3, f, True) + cold(keep, mm[j]), prepend=0.0))
    r = (Li["D1"] - m)[ii]; return float(r @ PL @ r)
SETS = [k for k in ("stored", "gas32", "nb32", "A_own", "B_own", "A_own-0.1", "A_own+0.1") if os.path.exists(os.path.join(T, f"resp_{k}_alt.npz"))]; ok = True; J = {}
for f, n, want in (("canonical", "lens", 72.33), ("canonical", "mw", 88.88), ("alt", "lens", 74.20)):
    form, why, q = A.pick(f, n); keep = A.keep_of(f, q); g = {k: on(k, f, keep) for k in SETS}; c = abs(A.g11a(A.lens_model(f, keep))["chi2"] - want) < 0.05 and abs(g["stored"]["chi2"] - want) < 0.3; ok &= bool(c); l = li(f, keep); J[f"{f}|{n}"] = dict(G11a={k: [v["chi2"], v["worst"]] for k, v in g.items()}, li=l)
    P(f"[{f}] {why} (form {form}): known answer {want}: {'PASS' if c else 'FAIL'} | G11a chi2, line 73.68 (worst radius group, line 2): " + ", ".join(f"{k} {v['chi2']:.1f} ({v['worst']:.1f})" for k, v in g.items()) + f" | Li et al. {l:.1f} (30.58)")
P("Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED."); open(os.path.join(H, "dor1_all17.out"), "w").write("\n".join(O) + "\n"); json.dump(J, open(os.path.join(H, "dor1_all17.json"), "w"), indent=1); sys.exit(0 if ok else 1)
