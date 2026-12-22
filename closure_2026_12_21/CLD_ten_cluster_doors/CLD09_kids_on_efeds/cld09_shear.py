#!/usr/bin/env python3
"""CLD09 step 1: shear about the eFEDS clusters and about random points. Writes sums only (scratch); grades nothing, prints no amplitude.
    python3 -I cld09_shear.py known                  known answer: KLC1's stored shear and leakage template of the eRASS1 clusters in the field
    python3 -I cld09_shear.py LEGACY|K1000 near      clusters, and the record's random points (1 to 3 degrees away, six accepted each)
    python3 -I cld09_shear.py LEGACY|K1000 wide      40 points per cluster, uniform over the covered field, at the cluster's redshift
    python3 -I cld09_shear.py pack                   gathers the sums and the predictions of cld09_templates.py into cld09_sums.npz (all that cld09.py needs)
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import sys, time; sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else "."); from cld09_lib import *; sys.path.pop(0)
T0 = time.time(); mode = sys.argv[1]; HK = {"rec070": 0, "rec672": 1, "rec686": 2}
if mode == "known":
    L = []
    for cat, st in (("LEGACY", "set_LEGACY"), ("K1000", "set_K1000")):
        S = Sources(cat); X = np.load(os.path.join(KLC, st, "x7_measure_percluster.npz"), allow_pickle=True); Y = np.load(os.path.join(KLC, st, "x7_measure_extras.npz"), allow_pickle=True); w = dict.fromkeys(("shear", "cross", "error", "weight", "leakage"), 0.); I = np.where((X["ra"] > 128) & (X["ra"] < 142) & (np.abs(X["dec"]) < 4) & (X["nrand"] > 0))[0]
        for i in I:
            z = float(X["z"][i]); m = esd(S, float(X["ra"][i]), float(X["dec"][i]), z, tuple(HK)); R = [esd(S, a, b, z, tuple(HK)) for a, b in Y["rpos"][i] if np.isfinite(a)]
            for f, j in HK.items():
                D = lambda c: ds(m[f][c].sum(0), m[f]["den"].sum(0)) - np.mean([ds(r[f][c].sum(0), r[f]["den"].sum(0)) for r in R], 0); u = lambda k, v: w.__setitem__(k, max(w[k], float(np.max(np.abs(v)))))
                u("shear", D("t") - X["D"][i, j]); u("cross", D("x") - X["Dx"][i, j]); u("error", err(m[f]["var"].sum(0), m[f]["den"].sum(0)) / X["E"][i, j] - 1); u("weight", m[f]["den"].sum(0) / np.maximum(X["den"][i, j], 1e-300) - 1 if (X["den"][i, j] > 0).all() else 0)
                if j: u("leakage", D("lk") - X["leakP"][i, j - 1, 0])
        ok = max(w.values()) < 1e-6; L.append(f"{cat}: {len(I)} eRASS1 clusters in the field, three distance frames, stored values returned to (M_sun/pc^2, or relative for error and weight; line 1e-6): " + ", ".join(f"{k} {v:.1e}" for k, v in w.items()) + (": PASS" if ok else ": FAIL")); print(L[-1], f"[{time.time() - T0:.0f} s]", flush=True)
    open(os.path.join(HERE, "cld09_known.out"), "w").write("\n".join(L) + "\n"); sys.exit()
if mode == "pack":
    O = {}; L, W, K = (np.load(os.path.join(SC, f"shear_{n}.npz")) for n in ("LEGACY_near", "LEGACY_wide", "K1000_near")); nm = [str(x) for x in L["name"]]; O["name"] = L["name"]; O["area"], O["area_r"], O["area_w"], O["tries"] = L["area"], L["area_r"], W["area_r"], L["tries"]; assert [str(x) for x in W["name"]] == nm
    for k in ("t", "x", "lk", "den", "var", "varx", "cnt", "dcal"): O["L|" + k] = L["flat|" + k]; O["L|" + k + "|r"] = L["flat|" + k + "|r"]
    for f in ("rec672", "rec686", "rec070"):
        for k in ("t", "lk", "den", "var"): O[f"L_{f}|{k}"] = L[f"{f}|{k}"].sum(1); O[f"L_{f}|{k}|r"] = L[f"{f}|{k}|r"].sum(2)
    for k in ("t", "x", "lk", "den"): O["W|" + k + "|r"] = W["flat|" + k + "|r"]
    O["K|name"], O["K|area"], O["K|area_r"] = K["name"], K["area"], K["area_r"]
    for k in ("t", "x", "lk", "den", "var", "cnt"): O["K|" + k] = K["flat|" + k].sum(1); O["K|" + k + "|r"] = K["flat|" + k + "|r"].sum(2)
    for k in ("t", "lk", "den"): O["K6|" + k] = K["flat|" + k]; O["K6|" + k + "|r"] = K["flat|" + k + "|r"]
    for p, n in (("H", "hsc"), ("B", "formb"), ("S", "lcdm")):
        T = np.load(os.path.join(SC, f"T_{n}.npz")); i = [[str(x) for x in T["name"]].index(a) for a in nm]
        for k in T.files:
            if k != "name": O[f"{p}|{k}"] = T[k][i]
    np.savez_compressed(os.path.join(HERE, "cld09_sums.npz"), **{k: v.astype("f4") if v.dtype.kind == "f" else v for k, v in O.items()}); print(f"cld09_sums.npz: {len(nm)} clusters, {os.path.getsize(os.path.join(HERE, 'cld09_sums.npz')) / 1e6:.1f} MB"); sys.exit()
cat, mode = sys.argv[1], sys.argv[2]; S = Sources(cat); cal = kids_cal() if cat == "LEGACY" else None; CL = [c for c in clusters() if 128.3 < c["ra"] < 142 and -2.2 < c["dec"] < 3.2 and .05 <= c["z"] <= .8]; AR = {c["name"]: area(S, c["ra"], c["dec"], c["z"]) for c in CL}
CL = [c for c in CL if bool(S.covered(c["ra"], c["dec"])) and AR[c["name"]][8] >= .5]; F = ("flat", "rec672", "rec686", "rec070") if mode == "near" else ("flat",); K = ("t", "x", "lk", "den", "var", "varx", "cnt") + (("dcal",) if cal else ()); arr = lambda L_, f, k: np.array([m[f][k] for m in L_])
if mode == "near":
    rng = np.random.default_rng(20261221); O = {}; M, R, A, tries = [], [], [], []
    for c in CL:
        m = esd(S, c["ra"], c["dec"], c["z"], F, cal=cal); n0 = m["flat"]["cnt"].sum(); r, a, t = [], [], 0
        while len(r) < 6 and t < 60:
            t += 1; an, s = rng.uniform(0, 2 * np.pi), rng.uniform(1, 3); p = (c["ra"] + s * np.cos(an) / np.cos(np.radians(c["dec"])), c["dec"] + s * np.sin(an)); q = esd(S, *p, c["z"], F, cal=cal)
            if q is not None and q["flat"]["cnt"].sum() > .5 * n0: r.append(q); a.append(area(S, *p, c["z"]))
        assert len(r) == 6, c["name"]; M.append(m); R.append(r); A.append(a); tries.append(t)
    for f in F:
        for k in K: O[f"{f}|{k}"] = arr(M, f, k); O[f"{f}|{k}|r"] = np.array([arr(r, f, k) for r in R])
    O["area_r"] = np.array(A); O["tries"] = np.array(tries)
else:
    rng = np.random.default_rng(20261222); i, j = np.where(S.cov); O = {}; R, A = [], []; NW = 40
    for c in CL:
        r, a = [], []
        while len(r) < NW:
            q = rng.integers(len(i)); p = (S.gx[i[q]] + S.CELL * rng.random(), S.gy[j[q]] + S.CELL * rng.random()); ar = area(S, *p, c["z"])
            if ar[8] >= .5: r.append(esd(S, *p, c["z"], F)); a.append(ar)
        R.append(r); A.append(a)
    for k in ("t", "x", "lk", "den", "var", "cnt"): O[f"flat|{k}|r"] = np.array([[m["flat"][k].sum(0) for m in r] for r in R])
    O["area_r"] = np.array(A)
O["area"] = np.array([AR[c["name"]] for c in CL]); O["name"] = np.array([c["name"] for c in CL]); np.savez(os.path.join(SC, f"shear_{cat}_{mode}.npz"), **O)
print(f"{cat} {mode}: {len(CL)} clusters with centre covered and half of 3 Mpc covered (z 0.05 to 0.8); sources per cluster, median {np.median(O['flat|cnt'].sum((1, 2))) if mode == 'near' else float('nan'):.0f}; covered field {S.cov.sum() * S.CELL ** 2:.1f} deg2 [{time.time() - T0:.0f} s]")
