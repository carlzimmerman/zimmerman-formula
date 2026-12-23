#!/usr/bin/env python3
"""KMP3, second program (row v10): KMP1's own Map and link on FASHI discs of GSH1's match to the atlas, with the used galaxies out.   python3 -B -W ignore kmp3b.py count|run
Written apart from KMP1B's code. Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math; HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(os.path.dirname(HERE)); sys.dont_write_bytecode = True; mode = sys.argv[1]
sys.path.insert(0, os.path.join(TOP, "closure_2026_12_22", "KMP1_kappa_as_a_gauge")); import kmp1 as K, numpy as np, pandas as pd
A, B2, J, L10 = K.A, K.B2, K.J, np.log10; OUT = []
def say(*a): t = " ".join(map(str, a)); print(t, flush=True); OUT.append(t)
T = dict(np.load(A.B.OUT)); i = B2.tilt(T["sba"]); D = pd.read_pickle(os.path.join(TOP, "_external_data", "kmp3", "discs.pkl")); used = set(np.load(os.path.join(TOP, "_external_data", "kmp3", "used_rows.npy")).tolist()); fresh = ~np.isin(T["sga"], list(used))
def table(k):
    k = k & fresh & np.isfinite(T["msS"]) & np.isfinite(T["mhi"]) & ~np.isin(T["n"], J["used"]) & (T["D"] >= 20) & (T["D"] <= 120) & (T["mhi"] > 7) & (T["snr"] >= 10) & (T["eW"] < .1 * T["W"]) & (T["ebv"] < .15) & (T["comp"] == 0); mb = L10(10 ** T["msS"] + 10 ** (T["mhi"] + A.HE)); k &= (mb >= 9) & (mb < 11.5)
    j = np.flatnonzero(k); j = j[np.argsort((T["eW"] / T["W"])[j], kind="stable")]; j = j[np.unique(T["sga"][j], return_index=True)[1]]; q = lambda n: T[n][j]
    t = dict(ms=q("msS"), mg=q("mhi") + A.HE, D=q("D"), ra=q("ra"), dec=q("dec"), inc=i[j], mb=mb[j]); t["x"] = t["mg"] - t["ms"] - A.mid(np.clip(t["mb"], 8.5, 11.5)); t["r"] = 1.10 * 10 ** (.506 * q("mhi") - 3.293) / 2; t["eg"] = np.hypot(np.clip(np.nan_to_num(q("emhi"), nan=.05), 0, .3), .05)
    t["v"] = math.log10(150) + J["p0"] + J["p1"] * L10(q("W") / 2 / np.sin(np.radians(i[j])) / 150) + J["lean"] * t["x"]; t["n"] = K.unit(t["ra"], t["dec"]); t["pos"] = t["n"] * t["D"][:, None]; t["north"] = t["dec"] > 32.375; return t, T["n"][j]
S = {"T1": table(T["seen"] & (i >= 45) & (i <= 80)), "T2": table(i > 80)}
for n, (t, ids) in S.items(): mine = set(D[(D.table == n) & (D.tel == "F")].id.astype(int)); say(f"{n}: {len(ids)} FASHI discs by this match, {len(mine)} in the first program's, {len(mine & set(ids.tolist()))} the same")
if mode == "run":
    def cube(m, y, rng, side=40.):
        Z = m.a * y; N = np.hstack([m.N, m.S[:, None]]) / m.sd[:, None]; N = N[:, abs(N).sum(0) > 0]; Z = Z - N @ np.linalg.lstsq(N, Z, rcond=None)[0]; o = []
        for h in range(8): c = np.floor((m.t["pos"] + np.array([h & 1, h >> 1 & 1, h >> 2 & 1]) * side / 2) / side).astype(int) + 500; _, c = np.unique(c @ [10 ** 6, 10 ** 3, 1], return_inverse=True); n = c.max() + 1; w = rng.multinomial(n, np.full(n, 1 / n), 1000); o.append((w @ np.bincount(c, Z * m.u) / (w @ np.bincount(c, Z * Z))).std())
        return float(np.median(o))
    R = {}
    for ft in K.A0:
        q, e = [], []
        for n, (t, _) in S.items(): rng = np.random.default_rng(3010); m = K.Map(dict(t), ft); N, x, use, _ = K.crowd(t); y = L10(1 + x); b = float(K.link(m, m.u, y, use)[0]); s = K.link(m, m.shuffles(rng, 1000), y, use); c = cube(m, y, rng); q.append(b - s.mean()); e.append(max(float(s.std()), c)); say(f"[{ft}] second program {n}: slope {b:+.4f}, shuffles {s.mean():+.4f} +- {s.std():.4f}, cubes {c:.4f}")
        w = np.array(e) ** -2.; Q, E = float(w @ q / w.sum()), float(w.sum() ** -.5); R[ft] = dict(q=Q, err=E, each=[q, e]); say(f"[{ft}] v10 second program, FASHI's discs joined: {Q:+.4f} +- {E:.4f}, z {Q / E:+.2f}")
    json.dump(R, open(os.path.join(HERE, "kmp3b.json"), "w"), indent=1)
open(os.path.join(HERE, f"kmp3b_{mode}.out"), "w").write("\n".join(OUT) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
