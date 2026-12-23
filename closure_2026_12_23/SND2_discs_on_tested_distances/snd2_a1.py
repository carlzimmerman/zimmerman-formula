"""SND2 A1: old radio discs on the map, alone and joined with the fresh ones. python3 -B -W ignore snd2_a1.py canonical|alt -> snd2_a1_<footing>.out"""
from snd2_lib import *; ft = sys.argv[1]; F, O = fresh(), old(); sets = {**{s: (d, s) for s, d in F.items()}, "old F": (O["F"].reset_index(drop=True), "F"), "old A": (O["A"].reset_index(drop=True), "A")}; el = json.load(open(HERE + "/snd2_read_sn.json"))["left"][1]; PX = {}
for k, (d, s) in sets.items():
    D0 = np.asarray(cmb(d.ra, d.dec, d.cz)) / 70; Y = crowd(d.ra, d.dec, D0, d.cz.values, arcmin=1., dv=300.)
    for m in ("map", "cz"):
        D = np.maximum(D0 * 10 ** (mapratio(d.ra, d.dec, D0 * 70) if m == "map" else 0.), 5.); dl = 2 * np.log10(D / d.D.values); x = d.copy(); x["D"] = D; x["lms"] += dl; x["lmhi"] += dl; x["mb"], x["x"] = L.mbx(x.lms, x.lmhi); q = np.asarray((D0 >= 20) & (D0 <= 120) & (x.mb >= 9) & (x.mb <= 11.5)); x = x[q].reset_index(drop=True); PX[k, m] = (prep(x, s, ft), prep(x, s, ft, extra=("shape", "size")), Y[q])
for m in ("map", "cz"):
    for lab, ks in (("old alone", ["old F", "old A"]), ("old and fresh", list(sets))):
        P, Q, Y = [PX[k, m][0] for k in ks], [PX[k, m][1] for k in ks], [PX[k, m][2] for k in ks]
        for l2, r, f in (("all", many(P, ys=Y), 1.9), ("lone", many(P, [p.use & lone(p) for p in P], Y), 2.0), ("shape, size out", many(Q, ys=Y), 1.7)):
            a = r[-1]; q, e = a["q"], a["err"]; e3 = np.hypot(e, f * el); w = "HOLDS" + (", STRICT" if q <= -3 * e3 else "") if q <= -3 * e else "GONE" if abs(q) <= 2 * e and q + .1 >= 3 * e else "CANNOT TELL"; say(f"{ft} {m:4s} {lab:14s} {l2:16s} " + "  ".join(f"{z['q']:+.3f} +- {z['err']:.3f}" for z in r[:-1]) + f"   TOGETHER {q:+.4f} +- {e:.4f} ({a['z']:+.1f}), leftover added {e3:.4f} ({q / e3:+.1f})  n {a['n']}  {w}")
save(f"snd2_a1_{ft}.out")
