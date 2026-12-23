#!/usr/bin/env python3
"""LGL1 step 2: shear sums round the loneliest reds and round 60 random points each, in the same right-ascension patches (40). Stores the sums; prints counts, no signal. python3 -W ignore -B lgl1_shear.py main | side -> _external_data/lgl1/sums_<mode>.npz (outside git), lgl1_shear_<mode>.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
from lgl1_core import *; import time; T0 = time.time(); mode = sys.argv[1]; L = lenses(); main = L["lone"] & L["red"]; t = np.flatnonzero(main if mode == "main" else ~main); NS, NR = (12, 5) if mode == "main" else (4, 5); G_ = legacy(); sky = np.load(os.path.join(WF, "sky.npz")); mask = sky["FRESH"] | sky["OLD"]; q = patches(L["ra"][main], NPT); pt = np.clip(np.searchsorted(q, L["ra"][t], side="right") - 1, 0, NPT - 1); ra, de, z = L["ra"][t], L["dec"][t], L["z"][t]; ch = DC(z); n = len(t); LB = {k: lib(k) for k in (("0.2", "0.3") if mode == "main" else ("0.2",))}; out = dict(idx=t, patch=pt, q=q, NR=NS * NR); O = []
def P(s): print(s, flush=True); O.append(s)
u = np.r_[KG2SUN, KG2SUN, 1, 1, 1][:, None]; P(f"{mode}: {n:,} lenses, weighted sources {G_[0].shape[1]:,}, {NS * NR} random points each")
for k, B in LB.items(): out["O" + k] = run(B, G_, ra, de, z, ch) * u; out["R" + k] = np.zeros((NS, n, 5, len(ED) - 1))
for s in range(NS):
    X = randoms(mask, sky, q, pt, np.random.default_rng(7100 + s + (0 if mode == "main" else 50)), NR)
    for k, B in LB.items(): out["R" + k][s] = sum(run(B, G_, X[a * n:(a + 1) * n, 0], X[a * n:(a + 1) * n, 1], z, ch) for a in range(NR)) * u
    print(f"  set {s} {time.time() - T0:.0f} s", flush=True)
np.savez(os.path.join(XG, f"sums_{mode}.npz"), **out); o = out["O0.2"]; lm = L["lm"][t]; P("sources per lens inside 60 to 250 kpc by star mass: " + ", ".join(f"{o[(lm >= a) & (lm < b)][:, 3, :9].sum(1).mean():.0f}" for a, b in zip(EB[:-1], EB[1:]))); open(os.path.join(HG, f"lgl1_shear_{mode}.out"), "w").write("\n".join(O) + "\n")
