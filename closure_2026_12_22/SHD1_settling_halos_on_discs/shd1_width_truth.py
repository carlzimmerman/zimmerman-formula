#!/usr/bin/env python3
"""SHD1, after both counts: how large is the error of a line width really? The word hangs on it (ceiling 0.04 dex in the frozen page).
Two parts. PHYSICAL, seen by every telescope alike (warps, gas off circles, lopsided discs): scatter of the measured outer speed about the width rule in galaxies with a rotation curve, the curve's own tilt on both sides.
NOISE of the survey: FASHI against ALFALFA widths of the same galaxies, at the signal to noise of the discs asked here. No forecast of any model enters. Changes no word.
  python3 -B shd1_width_truth.py     Information only. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); G = os.path.join(HERE, "..", "GSH1_gas_share_of_equal_discs"); sys.path[:0] = [os.path.join(HERE, "..", "THQ1_three_questions_at_once")]
import thq1 as H, numpy as np
src_ = open(os.path.join(G, "gsh1_width.py")).read().split("\none = np.ones")[0]; ns = {"__name__": "x", "__file__": os.path.join(G, "gsh1_width.py")}; so = sys.stdout; sys.stdout = open(os.devnull, "w"); exec(compile(src_, "gsh1_width", "exec"), ns); sys.stdout = so      # its galaxies and errors; its output is not written again
L = []; say = lambda s: (print(s, flush=True), L.append(s)); T, j, V, eV, inc, einc, k, src = (ns[a] for a in ("T", "j", "V", "eV", "inc", "einc", "k", "src")); LN = np.log(10); mad = lambda r: 1.4826 * np.median(abs(r - np.median(r))); rng = np.random.default_rng(1)
def scatter(x, y, n=2000):
    X = np.stack([np.ones(len(x)), x], 1); w = np.ones(len(x))
    for _ in range(12): p = np.linalg.solve((X.T * w) @ X, (X.T * w) @ y); r = y - X @ p; w = np.minimum(1, 1.5 * mad(r) / np.maximum(abs(r), 1e-9))
    b = [mad(r[rng.integers(0, len(r), len(r))]) for _ in range(n)]; return mad(r) * np.sqrt(len(r) / (len(r) - 2)), np.percentile(b, [2.5, 97.5]), r
y = np.log10(V / 150); W = T["W"][j]; ew = T["eW"][j] / W / LN; ev = np.maximum(eV, 1.0) / V / LN; snr = T["snr"][j]
for lab, q in (("all", k), ("SPARC", k & (src == "S")), ("Apertif", k & (src == "P")), ("above 10^10 in ordinary mass", k & (ns["mb"] > 10)), ("below", k & (ns["mb"] <= 10))):
    s, ci, r = scatter(np.log10(W[q] / 2 / np.sin(np.radians(inc[q])) / 150), y[q]); s = s; own = np.median(ew[q] ** 2 + ev[q] ** 2) ** .5
    say(f"physical, {lab:28s} n {q.sum():3d}: outer speed about the rule scatters by {s:.3f} dex ({ci[0]:.3f} to {ci[1]:.3f}) with nothing taken off; listed errors of speed and width {own:.3f}; left {max(s * s - own * own, 0) ** .5:.3f}; plain standard deviation {np.std(r):.3f}; signal to noise, middle {np.median(snr[q]):.0f}")
    if lab == "all": raw, up, left = s, ci[1], max(s * s - own * own, 0) ** .5
B2 = H.B2; Q = {a: np.array(v) for a, v in json.load(open(B2.OUT)).items()}; ok = (Q["code"] == 1) & (Q["W"] > 0); from scipy.spatial import cKDTree
c = lambda ra, de: np.stack([np.cos(np.radians(de)) * np.cos(np.radians(ra)), np.cos(np.radians(de)) * np.sin(np.radians(ra)), np.sin(np.radians(de))], 1); i = np.flatnonzero(ok & np.isfinite(Q["ra"]) & np.isfinite(Q["dec"])); d, n = cKDTree(c(Q["ra"][i], Q["dec"][i])).query(c(T["ra"], T["dec"])); m = (d < np.radians(40 / 3600)) & (abs(T["cz"] - Q["cz"][i[n]]) < 100) & (T["comp"] == 0) & (T["W"] > 60); a = i[n]
D = np.log10(T["W"] / Q["W"][a]); t = H.discs(); s0 = T["snr"][np.isfinite(T["snr"])]; discs_snr = t["snr"] if "snr" in t else None
E = [15, 20, 30, 50, 100, 1e9]; v = []
for lo, hi in zip(E[:-1], E[1:]):
    q = m & (T["snr"] >= lo) & (T["snr"] < hi) & (T["eW"] < .1 * T["W"]); sd = mad(D[q]); v.append((sd, q.sum())); say(f"noise, FASHI against ALFALFA, signal to noise {lo:g} to {hi:g}: {q.sum()} galaxies, difference scatters by {sd:.3f} dex; listed together {np.median((T['eW'][q] / T['W'][q] / LN) ** 2 + (Q['eW'][a][q] / Q['W'][a][q] / LN) ** 2) ** .5:.3f}")
Tk = T; key = (T["snr"] >= 15) & (T["comp"] == 0) & np.isfinite(T["mhi"]); h = np.histogram(T["snr"][key], E)[0]; h = h / h.sum(); full = float(np.sqrt(sum(p * x[0] ** 2 for p, x in zip(h, v)))); say("signal to noise of the survey's galaxies above 15, shares: " + " ".join("%.2f" % p for p in h) + f"; noise at that mix, all of it laid on FASHI: {full:.3f} dex; half of it (two like telescopes) {full / 2 ** .5:.3f}")
for lab, p, z in (("likely: left-over physical part, noise shared", left, full / 2 ** .5), ("high: left-over physical part, all noise on FASHI", left, full), ("very high: nothing taken off the physical part, all noise on FASHI", raw, full), ("the same at the upper end of 95 per cent", up, full)): say(f"x, {lab}: {np.hypot(p, z):.3f} dex")
# tilt: the programs take 3 degrees for the atlas. Atlas against rotation curve, without the calibration's own cut on their difference (10 degrees)
il = ns["il"]; good = np.isfinite(il) & (il >= 45) & (il <= 80) & (W / T["eW"][j] > 8)
for lab, q in (("SPARC and Apertif", good), ("SPARC", good & (src == "S")), ("Apertif", good & (src == "P"))):
    u = np.log10(np.sin(np.radians(inc[q])) / np.sin(np.radians(il[q]))); three = np.median(np.radians(3) / np.tan(np.radians(il[q])) / LN); cu = np.median(np.radians(np.minimum(einc[q], 6)) / np.tan(np.radians(inc[q])) / LN)
    say(f"tilt, {lab:18s} n {q.sum():3d}: atlas less curve {mad(il[q] - inc[q]):.1f} degrees (robust), in log sin {mad(u):.3f} dex; the programs' 3 degrees are {three:.3f} dex; the curve's own error {cu:.3f}; beyond the programs' value at most {max(mad(u) ** 2 - three ** 2, 0) ** .5:.3f}, with the curve's error taken off {max(mad(u) ** 2 - three ** 2 - cu ** 2, 0) ** .5:.3f}")
    if q is good: tmax, tlik = max(mad(u) ** 2 - three ** 2, 0) ** .5, max(mad(u) ** 2 - three ** 2 - cu ** 2, 0) ** .5
say(f"width and tilt together, as x of the programs: likely {np.sqrt(left ** 2 + full ** 2 / 2 + tlik ** 2):.3f}; high (all noise on FASHI) {np.sqrt(left ** 2 + full ** 2 + tlik ** 2):.3f}; very high (nothing taken off anywhere) {np.sqrt(raw ** 2 + full ** 2 + tmax ** 2):.3f} dex")
open(os.path.join(HERE, "shd1_width_truth.out"), "w").write("\n".join(L) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
