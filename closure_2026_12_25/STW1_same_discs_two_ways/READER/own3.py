"""STW1, the reader's own check: the halo column of STW1's table of samples; SPARC's 1,609 points with halos of light through the old and the mended map of star masses. Writes nothing."""
import os; import numpy as np, math, pandas as pd, own1 as W, one_scale as O
e = lambda a: 10 ** (a + 10); A0, A1 = math.log10(9.3603e-11), math.log10(1.1312e-10); OLD, NEW = W.halos("same"), W.halos("all")
print("wide samples on 67.4, FASHI from 74 (DESI's own masses from 70): halos three / frozen, middle disc less law canonical, alt, less halos three, frozen")
for name, H, t in (("same", OLD, "old list, old line of light"), ("all", OLD, "mended list, old line of light"), ("all", NEW, "mended list, mended line of light")):
    l = W.L(name, H, 67.4); s = [np.flatnonzero(l.rad), np.flatnonzero(~l.rad)]; m = lambda z: np.mean([W.wmed(z[j], l.w[j]) for j in s])
    print(f"   {t:36s} {e(l.a0('three', s)):.3f} / {e(l.a0('frozen', s)):.3f}  radio {e(l.a0('three', s[:1])):.3f}  DESI {e(l.a0('three', s[1:])):.3f}  " + ", ".join(f"{m(l.y['measured'] - O.law(l.gn, a)):+.3f}" for a in (A0, A1)) + "; " + ", ".join(f"{m(l.y['measured'] - (l.y[k, 'bare'] + l.y[k, 'squ']) / 2):+.3f}" for k in ("three", "frozen")))
def amap(name, move):
    """own star mass (scale 70) to DESI's, by rows as one_scale does it; move: FASHI's masses from 74 to 70"""
    S = pd.read_pickle(W.ST + f"list_{name}.pkl"); r = (S.kind == "radio").values; ms = S.lms.values.astype(float) + (np.where(r & (S.tel == "F").values, 2 * math.log10(74 / 70), 0.) if move else 0.); md = S.lmd.values.astype(float); k = ms > 9.3; u = (~S.duplicated(["kind", "k"])).values
    rows = np.mean([np.polyfit(ms[k & q] - 10.4, md[k & q], 1) for q in (r, ~r)], 0); once = np.mean([np.polyfit(ms[k & q & u] - 10.4, md[k & q & u], 1) for q in (r, ~r)], 0); return rows, once
print("SPARC and the 63 on 67.4, middle disc: a0 with halos of light three / frozen. Measured 0.824 and 0.762")
for name in ("same", "all"):
    rows, once = amap(name, True)
    for t, p in (("map by rows", rows), ("map, each disc once", once)):
        for hn, H in (("old line", OLD), ("mended line", NEW)):
            o = []
            for D in (O.SP, O.OT):
                c = O.Curves(D, 67.4)
                for n in ("three", "frozen"): A, B = H[n]; lm = A + B * (np.polyval(p, c.x + 2 * math.log10(1) - 10.4) - 10.4); c.y[n] = c.mean(O.cold_pull(lm[c.i], c.r, c.own)); o.append((e(c.a0(n)), c.a0(n) - c.a0("measured")))
            print(f"   {name:5s} {t:20s} {p[1]:.3f} + {p[0]:.3f}; {hn:12s} SPARC " + " ".join(f"{a:.3f} ({b:+.3f})" for a, b in o[:2]) + "; the 63 " + " ".join(f"{a:.3f} ({b:+.3f})" for a, b in o[2:]))
print("SPARC's points at the catalogue's distances: rms miss in log pull, best law fitted 0.111")
r = np.concatenate([q["r"] for q in O.SP]); own = np.concatenate([q["own"] for q in O.SP]); V = np.concatenate([q["V"] for q in O.SP]); i = np.repeat(np.arange(len(O.SP)), [len(q["r"]) for q in O.SP]); x = np.array([q["x"] for q in O.SP]); y = 2 * np.log10(V) - np.log10(r); G_ = np.arange(-10.6, -9.4, .002)
rms = lambda z: math.sqrt(np.mean(z ** 2)); fit = lambda t: min((rms(t - O.law(own / r, a)), a) for a in G_); b = fit(y); print(f"   {len(r)} points; law fitted {b[0]:.4f} at {e(b[1]):.3f}; canonical {rms(y - O.law(own / r, A0)):.4f}, alt {rms(y - O.law(own / r, A1)):.4f}")
for name in ("same", "all"):
    for mv in (False, True):
        rows, once = amap(name, mv)
        for hn, H in (("old line", OLD), ("mended line", NEW)):
            o = []
            for n in ("three", "frozen"): A, B = H[n]; f = O.cold_pull((A + B * (np.polyval(once, x - 10.4) - 10.4))[i], r, own); o.append(f"{n}: miss {rms(y - f):.4f}, mean {np.mean(y - f):+.3f}, its own a0 {e(fit(f)[1]):.3f}")
            print(f"   {name:5s} map {'FASHI from 74' if mv else 'as listed    '} {hn:12s} " + "; ".join(o))
