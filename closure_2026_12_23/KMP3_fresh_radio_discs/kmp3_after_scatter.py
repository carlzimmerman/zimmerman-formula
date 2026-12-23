"""KMP3W, AFTER THE FACT: which way of setting distances is closest to the truth? Wrong distances add scatter to the misses; the best one scatters least. Same discs in each column, crowding is not used. python3 -B -W ignore kmp3_after_scatter.py"""
from kmp3_after_dist2 import *; OUT.clear()
for s in SETS[:2]:
    d = F[s]; cz = cmb(d.ra, d.dec, d.cz); gz, hit = gmean(B.unit(d.ra, d.dec), cz); o = {}
    for lab, D in (("listed", d.D.values), ("cz / 70", cz / 70), ("group", gz / 70), ("mean of listed and group", .5 * (d.D.values + gz / 70))):
        x = d.copy(); D = np.maximum(D, 5.); dl = 2 * np.log10(D / d.D.values); x["D"] = D; x["lms"] += dl; x["lmhi"] += dl; x["mb"], x["x"] = L.mbx(x.lms, x.lmhi); P = prep(x, s, cut=1e9); o[lab] = P.u_ * P.s
    ok = np.all([np.isfinite(v) for v in o.values()], 0)
    for a, b in ((15, 60), (60, 120)): k = ok & (d.D.values >= a) & (d.D.values < b); rng = np.random.default_rng(1); m = {l: 1.4826 * np.median(abs(v[k] - np.median(v[k]))) for l, v in o.items()}; bt = np.array([[1.4826 * np.median(abs(o[l][q] - np.median(o[l][q]))) for l in o] for q in (np.flatnonzero(k)[rng.integers(0, k.sum(), k.sum())] for _ in range(300))]); say(f"{s}, {a} to {b} Mpc, {k.sum()} discs, scatter of log speed: " + "; ".join(f"{l} {v:.4f}" for l, v in m.items()) + f"; listed less group {m['listed'] - m['group']:+.4f} +- {(bt[:, 0] - bt[:, 2]).std():.4f}")
open(HERE + "/kmp3_after_scatter.out", "w").write("\n".join(OUT) + "\n")
