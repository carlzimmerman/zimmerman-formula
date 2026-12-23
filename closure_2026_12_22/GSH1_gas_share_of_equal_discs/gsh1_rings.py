#!/usr/bin/env python3
"""GSH1: do ring size and the layout of gas and stars lean on gas share? Measured on SPARC and Apertif. No forecast of any model, no speed enters. And the number of fresh discs by cut.
python3 -B gsh1_rings.py   Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json, math; sys.dont_write_bytecode = True
import gsh1_build as B, apf1 as P, dsc2_build as B2, numpy as np
S = P.Out(); J = json.load(open(os.path.join(B.HERE, "gsh1_width.json"))); mid = np.poly1d(J["mid"]); A = json.load(open(os.path.join(B.REPO, "_external_data", "dsc1_cache", "apertif_1.0000.json"))); O = {}
def lean(y, x):
    X = np.stack([np.ones(len(x)), x], 1); w = np.ones(len(x))
    for _ in range(30): p = np.linalg.solve((X.T * w) @ X, (X.T * w) @ y); r = y - X @ p; s = 1.4826 * np.median(abs(r)); w = np.minimum(1, 1.5 * s / np.maximum(abs(r), 1e-9))
    return p, s * np.sqrt(np.linalg.inv((X.T * w) @ X).diagonal()) * 1.05, s
for lab, Z in (("SPARC", P.sparc()), ("Apertif", {k: np.array(A[k]) for k in ("r", "Ms", "Mg", "st", "gs")})):
    mb = np.log10(Z["Ms"] + Z["Mg"]); x = np.log10(Z["Mg"] / Z["Ms"]) - mid(np.clip(mb, 8.5, 11.5)); k = (mb > 9) & (Z["Ms"] > 0) & (Z["Mg"] > 0); rh = 10 ** (0.506 * np.log10(Z["Mg"] / 1.33) - 3.293) / 2
    for what, y in (("outermost ring over hydrogen radius", np.log10(Z["r"] / rh)), ("gas's V^2 over a point's", np.log10(np.maximum(Z["gs"] * Z["r"] / P.G / Z["Mg"], 1e-3))), ("stars' V^2 over a point's", np.log10(np.maximum(Z["st"] * Z["r"] / P.G / Z["Ms"], 1e-3)))): p, e, s = lean(y[k], x[k]); O[lab + "|" + what] = (float(p[0]), float(p[1]), float(e[1]), float(s)); S(f"  {lab:8s} n {int(k.sum()):3d} {what:38s}: middle {10 ** p[0]:.2f}, lean {p[1]:+.3f} +- {e[1]:.3f} dex per factor ten in gas over stars, spread {s:.2f}")
T = dict(np.load(B.OUT)); i = B2.tilt(T["sba"]); used = np.isin(T["n"], J["used"]); mb = np.log10(10 ** T["msS"] + 10 ** (T["mhi"] + math.log10(1.33))); c = {"new, with star mass": ~T["seen"] & np.isfinite(T["msS"]) & ~used}; c["distance beyond 15 Mpc, hydrogen above 10^7"] = (T["D"] > 15) & (T["mhi"] > 7); c["signal to noise at least 15, width error below 10 per cent"] = (T["snr"] >= 15) & (T["eW"] < 0.1 * T["W"]); c["tilt 45 to 80"] = (i >= 45) & (i <= 80); c["dust E(B-V) below 0.15"] = T["ebv"] < 0.15; c["no atlas neighbour within 3 arcmin"] = T["comp"] == 0; c["ordinary mass 10^9 to 10^11.5"] = (mb >= 9) & (mb < 11.5); k = np.ones(len(i), bool)
for a, b in c.items(): k &= b; S(f"  {a:62s} {int(k.sum()):6d}")
S("  by ordinary mass: " + ", ".join(f"{m:.1f}: {int((k & (mb >= m) & (mb < m + .5)).sum())}" for m in np.arange(9, 11.5, .5))); x = T["mhi"] + math.log10(1.33) - T["msS"] - mid(np.clip(mb, 8.5, 11.5)); S(f"  spread of gas over stars at one mass: {1.4826 * np.median(abs(x[k] - np.median(x[k]))):.2f} dex")
json.dump(O, open(os.path.join(B.HERE, "gsh1_rings.json"), "w"), indent=1); open(os.path.join(B.HERE, "gsh1_rings.out"), "w").write("\n".join(S.L) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
