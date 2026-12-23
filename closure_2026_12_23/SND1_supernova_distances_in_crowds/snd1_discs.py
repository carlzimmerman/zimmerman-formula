"""SND1: the fresh discs' slopes as a function of the distances put in. Uses discs already read (KMP3W); no supernova is touched. Crowding always in redshift space (discs and big galaxies at cz / 70), only the masses move.
(t) distance = cz / 70 x 10^(t y); (b) distance = cz / 70 x 10^(b x listed ratio). python3 -B -W ignore snd1_discs.py canonical|alt -> snd1_discs_<footing>.out/.json"""
from snd1_lib import *; ft = sys.argv[1]; F = fresh(); o = {}; Y, R = {}, {}
for s, d in F.items():
    D0 = cmb(d.ra, d.dec, d.cz) / 70; Y[s] = crowd(d.ra, d.dec, D0, d.cz.values, arcmin=1., dv=300.); R[s] = np.log10(d.D.values / D0) if s != "cf4" else streams(d.ra, d.dec, D0)
say("cf4 discs with a listed say near them:", int(np.isfinite(R["cf4"]).sum()), "of", len(R["cf4"]))
def at(f):
    P, PB, ys, yb = [], [], [], []
    for s, d in F.items():
        D0 = cmb(d.ra, d.dec, d.cz) / 70; q = f(s); D = np.maximum(D0 * 10 ** q, 5.); dl = 2 * np.log10(D / d.D.values); x = d.copy(); x["D"] = D; x["lms"] += dl; x["lmhi"] += dl; x["mb"], x["x"] = L.mbx(x.lms, x.lmhi); k = (D0 >= 20) & (D0 <= 120) & np.isfinite(q) & (x.mb >= 9) & (x.mb <= 11.5); x = x[k].reset_index(drop=True); P.append(prep(x, s, ft)); PB.append(prep(x, s, ft, extra=("shape", "size"))); ys.append(Y[s][k])
    a = many(P, ys=ys)[-1]; l = many(P, [p.use & lone(p) for p in P], ys)[-1]; b = many(PB, ys=ys)[-1]; return {k: (float(v["q"]), float(v["err"]), int(v["n"])) for k, v in (("all", a), ("lone", l), ("bare", b))}
for t in (-.06, -.03, 0., .03): o[f"t{t:+.2f}"] = r = at(lambda s: t * Y[s]); say(f"t {t:+.2f}: " + "  ".join(f"{k} {v[0]:+.4f} +- {v[1]:.4f} (n {v[2]})" for k, v in r.items()))
for b in (0., .5, 1., 1.5): o[f"b{b:.1f}"] = r = at(lambda s: b * R[s]); say(f"b {b:.1f}: " + "  ".join(f"{k} {v[0]:+.4f} +- {v[1]:.4f} (n {v[2]})" for k, v in r.items()))
for k in ("all", "lone", "bare"):
    ts = np.array([-.06, -.03, 0., .03]); v = np.array([o[f"t{t:+.2f}"][k][0] for t in ts]); p = np.polyfit(ts, v, 1); o["line_" + k] = [float(p[0]), float(p[1])]; o["zero_" + k] = float(-p[1] / p[0]); say(f"{k}: slope moves by {p[0]:+.2f} per unit of t; it is wiped out at t = {-p[1] / p[0]:+.4f} dex per unit of y")
json.dump(o, open(HERE + f"/snd1_discs_{ft}.json", "w"), indent=0); save(f"snd1_discs_{ft}.out")
