#!/usr/bin/env python3
"""DSC2: from line width to outer speed, on galaxies that have BOTH a line width and a measured rotation curve (SPARC, Apertif). No forecast of any model enters.
log10 V_out = p0 + p1 log10(W50 / (2 sin i) / 150). python3 -B dsc2_width.py. Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, csv, json, math; sys.dont_write_bytecode = True
import dsc2_build as B, apf1 as P, apf1_light as LI, numpy as np
S = P.Out(); T = {k: np.array(v) for k, v in json.load(open(B.OUT)).items()}; i1 = B.tilt(T["ba"]); key = LI.key
M = P.meta(); C = []; pos = {}
names = {key(n) for n in M}; agc = {str(n): k for k, n in enumerate(T["n"])}
for x in csv.DictReader(open(LI.SGA)):
    if x["galaxy"] and key(x["galaxy"]) in names: pos[key(x["galaxy"])] = (LI.f(x["ra"]), LI.f(x["dec"]))
def add(n, ra, dec, V, eV, inc, einc, r, src, cz=None):
    s = np.hypot((T["ra"] - ra) * math.cos(math.radians(dec)), T["dec"] - dec) * 3600; j = int(np.argmin(s))
    if s[j] < 40 and T["code"][j] == 1 and T["W"][j] > 0 and (cz is None or abs(T["cz"][j] - cz) < 150): C.append(dict(n=n, j=j, V=V, eV=eV, inc=inc, einc=einc, r=r, src=src))
for n, m in M.items():
    p = pos.get(key(n)); g = [agc[n[3:].lstrip("0")]] if n.startswith("UGC") and n[3:].lstrip("0") in agc else []
    if p is None and g: p = (T["ra"][g[0]], T["dec"][g[0]])
    fn = os.path.join(P.DATA, "sparc_data", n + "_rotmod.dat")
    if p is None or m["Q"] > 2 or not 40 <= m["inc"] <= 88 or not os.path.exists(fn): continue
    d = np.loadtxt(fn, ndmin=2); d = d[d[:, 1] > 0]; add(n, *p, d[-1, 1], d[-1, 2], m["inc"], m["einc"], d[-1, 0], "S")
g = {q["AWES"]: q for q in P.tsv(os.path.join(P.FR, "galaxies.tsv"))}; A = json.load(open(os.path.join(B.REPO, "_external_data", "dsc1_cache", "apertif_1.0000.json"))); io = B.tilt(np.array(A["ba"]))
for k, n in enumerate(A["n"]):
    if abs(io[k] - A["inc"][k]) < 10: q = g[n]; add(n, P.num(q["RAJ2000"]), P.num(q["DEJ2000"]), A["V"][k], A["eV"][k], A["inc"][k], 5.0, A["r"][k], "P", P.num(q["Vsyskin"]))
j = np.array([c["j"] for c in C]); V = np.array([c["V"] for c in C]); src = np.array([c["src"] for c in C]); il = i1[j]; k = np.isfinite(il) & (il >= 40) & (T["W"][j] / T["eW"][j] > 5); x = np.log10(T["W"][j] / 2 / np.sin(np.radians(np.clip(il, 40, 90))) / 150); y = np.log10(V / 150); e = np.sqrt((np.maximum([c["eV"] for c in C], 3.3) / V / P.LN) ** 2 + (np.radians([c["einc"] for c in C]) / np.tan(np.radians([c["inc"] for c in C])) / P.LN) ** 2 + (T["eW"][j] / T["W"][j] / P.LN) ** 2 + (np.radians(4) / np.tan(np.radians(np.clip(il, 40, 88))) / P.LN) ** 2)
def fit(k):
    X = np.stack([np.ones(k.sum()), x[k]], 1); best = None
    for s in np.linspace(0, 0.12, 61):
        w = 1 / (e[k] ** 2 + s * s); N = np.linalg.inv((X.T * w) @ X); p = N @ (X.T * w) @ y[k]; r = y[k] - X @ p; q = float((r * r * w - np.log(w)).sum())
        if best is None or q < best[0]: best = (q, p, N, s, r)
    return best
S(f"galaxies with both: {len(C)} (SPARC {int((src == 'S').sum())}, Apertif {int((src == 'P').sum())}); used {int(k.sum())}")
for lab, kk in (("all", k), ("SPARC", k & (src == "S")), ("Apertif", k & (src == "P")), ("faster than 60 km/s", k & (V > 60)), ("without 3 farthest", k)):
    b = fit(kk)
    if lab == "without 3 farthest": w = np.where(kk)[0]; far = w[np.argsort(-abs(b[4]))[:3]]; kk = kk.copy(); kk[far] = False; b = fit(kk)
    S(f"  {lab:22s} n {int(kk.sum()):3d}: log V = log W/(2 sin i) {b[1][0]:+.3f} +- {b[2][0, 0] ** .5:.3f} at 150 km/s, slope {b[1][1]:.3f} +- {b[2][1, 1] ** .5:.3f}, own scatter {b[3]:.3f}; leftovers by speed " + " ".join(f"{lo}-{hi}: {np.median((y - b[1][0] - b[1][1] * x)[kk & (V >= lo) & (V < hi)]):+.3f} ({int((kk & (V >= lo) & (V < hi)).sum())})" for lo, hi in ((20, 60), (60, 100), (100, 160), (160, 230), (230, 400)) if (kk & (V >= lo) & (V < hi)).any()))
    if lab == "all": json.dump(sorted({str(T["n"][c["j"]]) for c in C}), open(os.path.join(B.HERE, "used_in_width.json"), "w")); json.dump(dict(p0=float(b[1][0]), p1=float(b[1][1]), cov=b[2].tolist(), own=float(b[3]), n=int(kk.sum())), open(os.path.join(B.HERE, "dsc2_width.json"), "w"), indent=1)
# geometry of the outermost ring on SPARC: stars' and gas's V^2 against a point of the same mass; the ring's radius against the hydrogen size by mass (Wang et al. 2016)
Z = P.sparc(); rhi = 10 ** (0.506 * np.log10(Z["Mg"] / 1.33) - 3.293) / 2; S(f"outermost ring on SPARC over hydrogen radius by mass: median {np.median(Z['r'] / rhi):.2f} (16 to 84 per cent {np.percentile(Z['r'] / rhi, 16):.2f} to {np.percentile(Z['r'] / rhi, 84):.2f}); stars' V^2 over a point's {np.median(Z['st'] * Z['r'] / P.G / Z['Ms']):.2f}, gas's {np.median(Z['gs'] * Z['r'] / P.G / Z['Mg']):.2f}"); open(os.path.join(B.HERE, "dsc2_width.out"), "w").write("\n".join(S.L) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
