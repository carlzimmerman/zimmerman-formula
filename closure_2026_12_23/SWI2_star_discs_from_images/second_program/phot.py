#!/usr/bin/env python3
"""SWI2, blind second program: photometry of the cutouts. No speeds. Choices: PLAN.md. python3 -B phot.py
Writes phot.npz: ring profiles in g, r, z for sky as measured and sky up by its own error."""
import sys, os, csv, math
sys.dont_write_bytecode = True
import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter, binary_dilation, label
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.join(HERE, "..", "..", ".."); IMG = os.path.join(REPO, "_external_data", "swi2")
C = list(csv.DictReader(open(os.path.join(HERE, "..", "swi2_targets.csv")))); EXT = np.array([3.214, 2.165, 1.211])
Y, X = np.mgrid[0:256, 0:256].astype(float); XC = YC = 127.5
EDGES = np.concatenate([np.arange(0, 12.1, 1.5), np.arange(14.5, 131, 2.5)]); NB = len(EDGES) - 1
mad = lambda q: 1.4826 * np.median(abs(q - np.median(q))) if len(q) else np.nan

def frame(c):
    """distance along the long axis and position angle in the ellipse, in pixels and radians"""
    t = math.radians(float(c["pa"])); E, N = -(X - XC), Y - YC; u = E * math.sin(t) + N * math.cos(t); v = (E * math.cos(t) - N * math.sin(t)) / max(float(c["ba"]), 0.05)
    return np.hypot(u, v), np.arctan2(v, u)

def sky(im, a, a26, ok):
    """middle of the sky pixels and its error"""
    q = ok & (a > 1.5 * a26); far = a > np.median(a[q]); s = np.median(im[q]); sec = (np.floor((TH + math.pi) / (math.pi / 4)).astype(int)) % 8
    m = [np.median(im[q & (sec == k)]) for k in range(8) if (q & (sec == k)).sum() > 50]; g = 0.5 * (np.median(im[q & far]) - np.median(im[q & ~far]))
    return s, math.hypot(np.std(m) / math.sqrt(max(len(m), 1)), g)

def ringed(im, k, ok, fn=np.median):
    """a number for each ring, spread over its pixels"""
    o = np.zeros(NB + 1)
    for b in range(NB):
        q = im[ok & (k == b)]; o[b] = fn(q) if len(q) > 4 else 0.0
    return o

def masks(D, a, k, a26, good):
    """pixels kept: stars and neighbours out"""
    s0 = [np.median(d[good & (a > 1.5 * a26)]) for d in D]; sg = [mad(d[good & (a > 1.5 * a26)]) for d in D]
    W = sum((d - s) / max(g, 1e-12) for d, s, g in zip(D, s0, sg)); W = np.where(good, W, 0.0); W = W - np.median(W[good & (a > 1.5 * a26)])
    out = a > a26; bad = np.zeros(W.shape, bool)
    for _ in range(3):   # outside: whatever stands above the sky
        S = gaussian_filter(np.where(bad & ~out, 0, W), 1.0); q = good & (a > 1.5 * a26) & ~bad; m, z = np.median(S[q]), mad(S[q]); base = np.where(a < 1.5 * a26, ringed(S, k, good & ~bad)[np.minimum(k, NB)], m)
        hit = out & (S - np.maximum(base, m) > 3 * z); lab, n = label(hit); big = np.zeros(W.shape, bool)
        if n:
            size = np.bincount(lab.ravel(), minlength=n + 1); size[0] = 0; big = size[lab] > 60
        bad |= binary_dilation(hit, iterations=2) & out | binary_dilation(big, iterations=6) & out
    F = W[::-1, ::-1]; gF = good[::-1, ::-1]; inn = np.zeros(W.shape, bool)
    for _ in range(3):   # inside: must stand above its ring and above its opposite number
        ok = good & ~bad & ~inn; m, z = ringed(W, k, ok)[k], np.maximum(ringed(W, k, ok, mad)[k], 1.0); d = np.where(gF, W - F, W - m); zd = np.maximum(ringed(d, k, ok, mad)[k], 1.4)
        h = good & (a <= a26) & (np.hypot(X - XC, Y - YC) > 3) & (W - m > 5 * z) & (d > 5 * zd); strong = h & (W - m > 25 * z)
        inn = binary_dilation(h, iterations=1) | binary_dilation(strong, iterations=3); inn &= np.hypot(X - XC, Y - YC) > 3
    return good & ~bad & ~inn

def profile(i):
    global TH
    c = C[i]; D = fits.getdata(os.path.join(IMG, f"{i:03d}.fits")).astype(float); pix = float(c["pixscale"]); a, TH = frame(c); a26 = float(c["d26_arcmin"]) * 30 / pix; k = np.digitize(a, EDGES) - 1; k = np.minimum(k, NB)
    good = np.isfinite(D).all(0) & (D != 0).all(0); miss = 1 - good[a < a26].mean(); o = dict(miss=miss, a26=a26, pix=pix); z = np.full((3, NB), np.nan)
    if miss > 0.3: return dict(o, f=z, e=z, s=np.full(3, np.nan), n=np.zeros(NB), am=np.full(NB, np.nan), cut=0.0)
    ok = masks(D, a, k, a26, good); f, e, se = z.copy(), z.copy(), np.zeros(3); n = np.zeros(NB); am = np.full(NB, np.nan); full = np.zeros(NB)
    for b in range(NB): full[b] = (k == b).sum(); q = ok & (k == b); n[b] = q.sum(); am[b] = a[q].mean() if n[b] else 0.5 * (EDGES[b] + EDGES[b + 1])
    corr = 10 ** (0.4 * EXT * float(c["ebv"]))
    for j in range(3):
        s, se[j] = sky(D[j], a, a26, ok)
        for b in range(NB):
            q = D[j][ok & (k == b)]
            if len(q) < max(3, 0.15 * full[b]): continue
            v = np.mean(q) if EDGES[b + 1] <= a26 else np.median(q); f[j, b] = (v - s) * corr[j]; e[j, b] = max(np.std(q), 1e-12) / math.sqrt(len(q)) * corr[j]
        se[j] *= corr[j]
    return dict(o, f=f, e=e, s=se, n=n, am=am, cut=1 - ok[a < a26].sum() / max(good[a < a26].sum(), 1))

if __name__ == "__main__":
    R = [profile(i) for i in range(len(C))]; out = {k: np.array([r[k] for r in R]) for k in R[0]}
    np.savez(os.path.join(HERE, "phot.npz"), edges=EDGES, name=np.array([c["name"] for c in C]), sample=np.array([c["sample"] for c in C]), ba=np.array([float(c["ba"]) for c in C]), **out)
    print("galaxies", len(R), "out for missing pixels", [C[i]["name"] for i in range(len(C)) if R[i]["miss"] > 0.3], "share of pixels inside a26 left out, 16/50/84/100", np.percentile([r["cut"] for r in R], (16, 50, 84, 100)).round(3))
