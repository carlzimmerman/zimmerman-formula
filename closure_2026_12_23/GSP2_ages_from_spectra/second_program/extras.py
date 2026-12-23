#!/usr/bin/env python3
"""GSP2, blind second program: printed, no word. The same slopes with halos in place of the law; SDSS ages against DESI's.
python3 -B extras.py"""
from common import *

say = Say()
R = {}
S.K.SKY.update(simba=S.K.Sky("simba"))
for si, w in enumerate(("fashi", "alfalfa")):
    t = load(w)
    for mi, m in enumerate(("count", "moster", "lensing", "simba")):
        f, se = false_trend(t, m, None, rng_for(30, si, mi))
        o = judge(t, m, None, f, rng_for(31, si, mi))
        say(f"{w:7s} {m:8s} {line(o).split(' | ')[0]} | T {o['T']:+.2f} ({o['T_lo']:+.2f} to {o['T_hi']:+.2f}); B1 less B2 {o['b'][1] - o['b'][2]:+.3f}; gas share beside size, age, colour {o['b'][7]:+.3f}")
        R[f"{w}|{m}"] = o
E = os.path.join(REPO, "_external_data")
fl = [os.path.join(E, "fjd1_fastspec", a) for a in ("bright400_v4.0.npy", "extra300_v4.0.npy", "bright100_v4.0.npy")] + [os.path.join(E, "desi_dr1_fastspecfit_iron", a) for a in ("lens_files_S_v4.0.npy", "control_files_v4.0.npy")]
c = ("TARGETID", "RA", "DEC", "Z", "DN4000", "DN4000_IVAR", "DN4000_MODEL", "ZWARN")
Q = {k: np.concatenate([np.load(f)[k] for f in fl]) for k in c}
_, i = np.unique(Q["TARGETID"], return_index=True)
Q = {k: v[i] for k, v in Q.items()}
tr = cKDTree(unit(Q["RA"].astype(float), Q["DEC"].astype(float)))
C = np.load(CACHE)
for w, p in (("fashi", "f_"), ("alfalfa", "a_")):
    t = load(w)
    f = t["fib"]
    q = np.flatnonzero(t["use"])
    F = fibres()
    d, j = tr.query(unit(F.ra.values[f[q]], F.dec.values[f[q]]))
    k = (d * 206264.8 < 3) & (abs(Q["Z"][j] - F.z.values[f[q]]) < 0.002) & (Q["DN4000_IVAR"][j] > 0)
    a, b, e = t["d"][q][k], Q["DN4000"][j][k].astype(float), np.hypot(t["ed"][q][k], np.maximum(Q["DN4000_IVAR"][j][k].astype(float), 1e-9) ** -0.5)
    g = (b > 0.8) & (b < 2.5)
    a, b, e = a[g], b[g], e[g]
    if len(a) > 4:
        r = b - a
        s = 1.4826 * np.median(abs(r - np.median(r)))
        say(f"{w}: {len(a)} kept discs also have DESI's Dn4000: DESI less SDSS middle {np.median(r):+.3f}, robust spread {s:.3f}, listed errors together {np.median(e):.3f}; like-with-like {np.corrcoef(a, b)[0, 1]:+.2f}")
    else:
        say(f"{w}: {len(a)} kept discs also have DESI's Dn4000")
G = fibres()
tw = cKDTree(unit(G.ra.values, G.dec.values))
pr = np.array(sorted(tw.query_pairs(math.radians(0.3 / 3600))))
a, b = G.iloc[pr[:, 0]], G.iloc[pr[:, 1]]
ok = (abs(a.z.values - b.z.values) < 0.001) & (a.d4000_n_err.values < 0.05) & (b.d4000_n_err.values < 0.05) & (a.sn_median.values != b.sn_median.values)
r = (a.d4000_n.values - b.d4000_n.values)[ok]
say(f"SDSS twice at one place: {int(ok.sum())} pairs; difference spreads by {1.4826 * np.median(abs(r)):.3f}, listed {np.median(np.hypot(a.d4000_n_err.values, b.d4000_n_err.values)[ok]):.3f}")
say.save("extras", R)
