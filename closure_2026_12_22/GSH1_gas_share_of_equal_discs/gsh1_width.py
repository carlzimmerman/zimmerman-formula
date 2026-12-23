#!/usr/bin/env python3
"""GSH1: from FASHI's line width to outer speed, on galaxies that also have a measured rotation curve (SPARC, Apertif), and whether that rule leans on gas share. No forecast of any model enters.
python3 -B gsh1_width.py   Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, csv, json, math; sys.dont_write_bytecode = True
import gsh1_build as B, apf1 as P, apf1_light as LI, dsc2_build as B2, numpy as np
S = P.Out(); T = dict(np.load(B.OUT)); i1 = B2.tilt(T["sba"]); LN = P.LN; TR = B.cKDTree(B.xyz(T["ra"], T["dec"])); M = P.meta(); key = LI.key; names = {key(n): n for n in M}; C = []
def add(n, ra, dec, V, eV, inc, einc, src, cz=None):
    if not (np.isfinite(ra) and np.isfinite(dec)): return
    s, j = TR.query(B.xyz(np.array([ra]), np.array([dec])))
    if s[0] < 2 * math.sin(math.radians(60 / 3600) / 2) and (cz is None or abs(T["cz"][j[0]] - cz) < 150): C.append(dict(n=n, j=int(j[0]), V=V, eV=eV, inc=inc, einc=einc, src=src))
for x in csv.DictReader(open(LI.SGA)):
    k = key(x["galaxy"]) if x["galaxy"] else ""
    if k in names:
        n = names[k]; m = M[n]; fn = os.path.join(P.DATA, "sparc_data", n + "_rotmod.dat")
        if m["Q"] <= 2 and 40 <= m["inc"] <= 88 and os.path.exists(fn): d = np.loadtxt(fn, ndmin=2); d = d[d[:, 1] > 0]; add(n, LI.f(x["ra"]), LI.f(x["dec"]), d[-1, 1], d[-1, 2], m["inc"], m["einc"], "S")
ga = {q["AWES"]: q for q in P.tsv(os.path.join(P.FR, "galaxies.tsv"))}; kin = {}
for q in P.tsv(os.path.join(P.FR, "kinem.tsv")): kin.setdefault(q["AWES"], []).append(q)
kc = [c for c in next(iter(kin.values()))[0]]; S("columns of the ring table: " + ", ".join(kc))
A = json.load(open(os.path.join(B.REPO, "_external_data", "dsc1_cache", "apertif_1.0000.json")))
for k, n in enumerate(A["n"]): q = ga[n]; add(n, P.num(q["RAJ2000"]), P.num(q["DEJ2000"]), A["V"][k], A["eV"][k], A["inc"][k], 5.0, "P", P.num(q["Vsyskin"]))
j = np.array([c["j"] for c in C]); V, eV, inc, einc = (np.array([c[a] for c in C], float) for a in ("V", "eV", "inc", "einc")); src = np.array([c["src"] for c in C]); il = i1[j]; k = np.isfinite(il) & (il >= 42) & (il <= 82) & (abs(il - inc) < 10) & (T["W"][j] / T["eW"][j] > 8) & np.isfinite(T["msS"][j]) & (T["D"][j] > 3)
x = np.log10(T["W"][j] / 2 / np.sin(np.radians(np.clip(il, 40, 90))) / 150); y = np.log10(V / 150); ph = T["mhi"][j] + math.log10(1.33) - T["msS"][j]; mb = np.log10(10 ** T["msS"][j] + 10 ** (T["mhi"][j] + math.log10(1.33)))
e = np.sqrt((np.maximum(eV, 3.3) / V / LN) ** 2 + (np.radians(np.minimum(einc, 6)) / np.tan(np.radians(inc)) / LN) ** 2 + (T["eW"][j] / T["W"][j] / LN) ** 2 + (np.radians(4) / np.tan(np.radians(np.clip(il, 40, 88))) / LN) ** 2)
ref = dict(np.load(B.OUT)); u = np.isfinite(ref["msS"]) & (ref["snr"] > 15); rm = np.log10(10 ** ref["msS"][u] + 10 ** (ref["mhi"][u] + math.log10(1.33))); rp = ref["mhi"][u] + math.log10(1.33) - ref["msS"][u]; mid = np.poly1d(np.polyfit(rm, rp, 2)); dp = ph - mid(np.clip(mb, 8.5, 11.5))
def fit(k, cols):
    X = np.stack([c[k] for c in cols], 1); best = None
    for s in np.linspace(0, 0.12, 61):
        w = 1 / (e[k] ** 2 + s * s)
        for _ in range(8): N = np.linalg.inv((X.T * w) @ X); p = N @ (X.T * w) @ y[k]; r = y[k] - X @ p; w = 1 / (e[k] ** 2 + s * s) * np.minimum(1, 2.5 / np.maximum(abs(r) / np.sqrt(e[k] ** 2 + s * s), 1e-9))
        q = float((np.minimum((r * r) / (e[k] ** 2 + s * s), 9) + np.log(e[k] ** 2 + s * s)).sum())
        if best is None or q < best[0]: best = (q, p, N, s, r)
    return best
one = np.ones(len(x)); S(f"galaxies with FASHI width and rotation curve: {len(C)} (SPARC {int((src == 'S').sum())}, Apertif {int((src == 'P').sum())}); used {int(k.sum())} (SPARC {int((k & (src == 'S')).sum())}); gas over stars, away from the usual at that mass: spread {np.std(dp[k]):.2f} dex")
for lab, kk in (("all", k), ("SPARC", k & (src == "S")), ("Apertif", k & (src == "P")), ("ordinary mass above 10^10", k & (mb > 10)), ("ordinary mass below 10^10", k & (mb <= 10))):
    if kk.sum() < 8: continue
    b = fit(kk, (one, x)); c = fit(kk, (one, x, dp)); S(f"  {lab:26s} n {int(kk.sum()):3d}: at 150 km/s {b[1][0]:+.3f} +- {b[2][0, 0] ** .5:.3f}, slope {b[1][1]:.3f} +- {b[2][1, 1] ** .5:.3f}, own scatter {b[3]:.3f} | with gas share: slope {c[1][1]:.3f}, lean {c[1][2]:+.3f} +- {c[2][2, 2] ** .5:.3f} dex per factor ten in gas over stars")
    if lab == "all": json.dump(dict(p0=float(b[1][0]), p1=float(b[1][1]), cov=b[2].tolist(), lean=float(c[1][2]), elean=float(c[2][2, 2] ** .5), own=float(b[3]), n=int(kk.sum()), mid=mid.coef.tolist(), used=[int(T["n"][i]) for i in j]), open(os.path.join(B.HERE, "gsh1_width.json"), "w"), indent=1)
open(os.path.join(B.HERE, "gsh1_width.out"), "w").write("\n".join(S.L) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
