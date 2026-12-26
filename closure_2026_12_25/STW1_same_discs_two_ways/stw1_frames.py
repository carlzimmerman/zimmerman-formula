"""STW1, after the words, no vote: in which velocity are FASHI's and ALFALFA's line widths given? WALLABY lists its widths in hertz, so the width at rest, c x width / frequency, needs no reading of anybody's text.
Slope of log(width listed / width at rest) on log(1 + z): 0 = at rest, -1 = radio velocity, +1 = optical velocity. No rotation speed, no mass and no a0 enters.
    nice -n 5 python3 -B -W ignore stw1_frames.py
Information only; adopts nothing."""
import os, sys; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(os.path.dirname(HERE)); EXT = os.path.join(TOP, "_external_data"); sys.path.insert(0, os.path.join(TOP, "closure_2026_12_22", "KMP1B_blind_crowding"))
import numpy as np, pandas as pd, b_samples as B; from scipy.spatial import cKDTree
OUT = []; c = 299792.458; NU = 1420.405751786e6
def say(s=""): print(s, flush=True); OUT.append(s)
def fit(l, r, x, n=300):
    """least absolute misses: r = a + b l + d x; error of b from redraws"""
    A = np.stack([np.ones(len(l)), l, x], 1); g = np.random.default_rng(0)
    def one(i):
        w = np.ones(len(i))
        for _ in range(20): p = np.linalg.lstsq(A[i] * np.sqrt(w)[:, None], r[i] * np.sqrt(w), rcond=None)[0]; w = 1 / np.maximum(abs(r[i] - A[i] @ p), .004)
        return p
    p = one(np.arange(len(l))); return p[0], p[1], np.std([one(g.integers(0, len(l), len(l)))[1] for _ in range(n)])
def line(t, l, r, W, k, cut=.12):
    k = k & np.isfinite(r) & np.isfinite(l); k &= abs(r - np.median(r[k])) < cut
    if k.sum() < 25: say(f"   {t:58s} {k.sum()} sources: too few"); return
    a, b, e = fit(l[k], r[k], np.log10(W[k] / 200)); say(f"   {t:58s} {k.sum():5d} sources, z 10 to 90 per cent {np.percentile(10 ** l[k] - 1, 10):.3f} to {np.percentile(10 ** l[k] - 1, 90):.3f}: at z = 0 {a:+.4f}, slope {b:+.2f} +- {e:.2f}")
f = pd.read_csv(os.path.join(EXT, "fashi_dr2_2026_10_18", "fashi_dr2.csv")); w = pd.concat([pd.read_csv(os.path.join(EXT, "wrb1", n)) for n in ("AS102.wallaby_pilot_dr1_sourcefind_cat_v01.csv", "AS102.wallaby_pdr2_sourcecatalogue_v01.csv")], ignore_index=True).drop_duplicates("name")
say("KNOWN ANSWER: made-up lists in the three velocities, scatter 0.03 dex, z as FASHI's"); g = np.random.default_rng(7); l0 = np.log10(1 + g.choice(f.z_opt.values[f.z_opt.values > .003], 250))
for t, s in (("at rest", 0), ("radio", -1), ("optical", 1)): line("   planted " + t, l0, s * l0 + g.normal(0, .03, len(l0)), np.full(len(l0), 200.), np.ones(len(l0), bool))
say("\nFASHI AGAINST WALLABY"); j = cKDTree(B.unit(f.ra, f.dec)).query(B.unit(w.ra, w.dec)); sep = np.degrees(2 * np.arcsin(np.minimum(j[0] / 2, 1))) * 3600; j = j[1]; nu = f.freq.values[j] * 1e6; z = NU / nu - 1; same = (sep < 90) & (abs(w.dist_h.values * 70 / (c * z) - 1) < .15); l = np.log10(1 + z); snr = f.snr.values[j]
for q, col in (("W50", "w50"), ("W20", "w20")):
    rest = c * w[col].values / nu; F = f["W_50" if q == "W50" else "W_20"].values[j]
    for lo in (5, 10, 20): line(f"{q}, FASHI signal to noise above {lo}", l, np.log10(F / rest), rest, same & (snr > lo) & (rest > 60) & (F > 60))
say("\nALFALFA AGAINST WALLABY"); a = B.tsv("alfalfa_a100_haynes2018.tsv").merge(B.tsv("alfalfa_sdss_durbala2020_t1.tsv")[["AGC", "RAJ2000", "DEJ2000"]], on="AGC"); a = a[a.RAJ2000.notna()].reset_index(drop=True); i = cKDTree(B.unit(a.RAJ2000, a.DEJ2000)).query(B.unit(w.ra, w.dec)); sep = np.degrees(2 * np.arcsin(np.minimum(i[0] / 2, 1))) * 3600; i = i[1]; za = a.Vhel.values[i] / c; rest = w.w50.values * (1 + za) / NU * c; same = (sep < 60) & (abs(w.dist_h.values * 70 / (c * za) - 1) < .15); line("W50", np.log10(1 + za), np.log10(a.W50.values[i] / rest), rest, same & (rest > 60) & (a.W50.values[i] > 60))
say("\nFASHI AGAINST ALFALFA, the sources that both list"); x = pd.read_csv(os.path.join(EXT, "fashi_dr2_2026_10_18", "fashi_alfalfa.csv")).merge(f[["fashi_id", "z_opt", "snr"]], left_on="FASHI_ID", right_on="fashi_id"); l = np.log10(1 + x.z_opt.values)
for lo in (10, 20, 40): line(f"W50, FASHI signal to noise above {lo}", l, np.log10(x.FASHI_W50.values / x.ALFALFA_W50.values), x.ALFALFA_W50.values, (x.snr.values > lo) & (x.ALFALFA_W50.values > 60) & (x.FASHI_W50.values > 60))
open(os.path.join(HERE, "stw1_frames.out"), "w").write("\n".join(OUT) + "\n\nInformation only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n")
