#!/usr/bin/env python3
"""APF1: starlight of the Siena Galaxy Atlas (SGA-2020, on disk) put on SPARC's scale, from the galaxies in both. No fresh galaxy is touched.
  python3 -B apf1_light.py     writes apf1_light.json, apf1_light.out
Flux scale: log10(L_3.6 / D^2) = c0 + log10(flux) + c1 (g - r - 0.6), extinction taken out; star mass = 0.5 L_3.6 as on SPARC. Sizes: disc length = k * semi-major axis holding half the light."""
import csv, json, math, os, re, sys; sys.dont_write_bytecode = True
import numpy as np
import apf1 as A
SGA = os.path.join(A.REPO, "_external_data", "dtf1_desi_tf", "sga.csv"); key = lambda s: re.sub(r"^([A-Z]+)0*", r"\1", s.upper().replace(" ", "").replace("-", "").replace("KK98", "KK98"))
def f(x):
    try: v = float(x); return v if math.isfinite(v) else float("nan")
    except (TypeError, ValueError): return float("nan")
EXT = dict(g=3.214, r=2.165, z=1.211, w1=0.184)      # Legacy Surveys coefficients per E(B-V)
def light(x):
    """extinction-free fluxes in nanomaggies: z and r inside the 26 mag isophote, W1 of the whole source; colour g - r; shape; half-light axis in arcsec"""
    E = f(x["ebv"]); q = {b: f(x[b + "_mag_sb26"]) for b in "grz"}; m = {b: (v if 5 < v < 25 else float("nan")) - EXT[b] * E for b, v in q.items()}; w = f(x["flux_w1"]) * 10 ** (0.4 * EXT["w1"] * E); return dict(fz=10 ** (0.4 * (22.5 - m["z"])), fr=10 ** (0.4 * (22.5 - m["r"])), fw=w if w > 0 else float("nan"), gr=m["g"] - m["r"], ba=f(x["ba"]), a50=f(x["r_sma50"]) if f(x["r_sma50"]) > 0 else float("nan"), ra=f(x["ra"]), dec=f(x["dec"]), z=f(x["z_leda"]), d26=f(x["d26"]), mult=x["group_mult"], prim=x["group_primary"])
def fit(y, x):
    X = np.stack([np.ones_like(x), x], 1); k = np.isfinite(y) & np.isfinite(x)
    for _ in range(8): p = np.linalg.lstsq(X[k], y[k], rcond=None)[0]; r = y - X @ p; s = 1.4826 * np.median(abs(r[k] - np.median(r[k]))); k = np.isfinite(r) & (abs(r) < 3 * max(s, 0.02))
    return p, s, int(k.sum()), int(np.isfinite(r).sum())
if __name__ == "__main__":
    M = A.meta(); names = {key(n): n for n in M}; H = {}
    for x in csv.DictReader(open(SGA)):
        k = key(x["galaxy"])
        if k in names: H[names[k]] = light(x)
    out = []; say = lambda s: (print(s), out.append(s)); say(f"APF1 starlight: {len(H)} of {len(M)} SPARC galaxies found in the atlas by name"); n = list(H); y = np.array([math.log10(max(M[k]["L"], 1) / M[k]["D"] ** 2) for k in n]); g = np.array([H[k]["gr"] for k in n]) - 0.6; R = {}
    for b, lab in (("fw", "W1"), ("fz", "z"), ("fr", "r")):
        fl = np.log10(np.array([H[k][b] for k in n])); p, s, u, t = fit(y - fl, g); R[b] = dict(c0=p[0], c1=p[1], scatter=s, used=u, of=t); say(f"  {lab:2s}: log L3.6/D^2 = {p[0]:.3f} + log flux {p[1]:+.3f} (g - r - 0.6); scatter {s:.3f} dex, {u} of {t} galaxies kept")
        if True: r = y - fl - p[0] - p[1] * g; big = np.array([H[k]["d26"] for k in n]); say("      leftover by apparent size, D26 in arcmin: " + ", ".join(f"{a}-{c}: {np.nanmedian(r[(big >= a) & (big < c)]):+.3f} ({int(((big >= a) & (big < c)).sum())})" for a, c in ((0, 2), (2, 4), (4, 8), (8, 40))))
    a = np.log10(np.array([H[k]["a50"] * M[k]["D"] * 1e3 / 206265 / M[k]["Rd"] for k in n])); s = 1.4826 * np.nanmedian(abs(a - np.nanmedian(a))); R["size"] = dict(k=float(10 ** -np.nanmedian(a)), scatter=float(s)); say(f"  disc length = {10 ** -np.nanmedian(a):.3f} x half-light axis, scatter {s:.3f} dex")
    json.dump(R, open(os.path.join(A.HERE, "apf1_light.json"), "w"), indent=1); open(os.path.join(A.HERE, "apf1_light.out"), "w").write("\n".join(out) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
