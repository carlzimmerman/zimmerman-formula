"""SND2: THE READING, once: first the supernovae on the map (the gate), then the discs. Refuses to run twice or if anything is not committed. python3 -B -W ignore snd2_read.py sn|canonical|alt"""
from snd2_lib import *; import subprocess; MODE = sys.argv[1]; g = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip()
if os.path.exists(HERE + f"/snd2_read_{MODE}.json"): sys.exit("already read")
for f in ("FROZEN_CRITERIA.md", "snd2_read.py", "snd2_lib.py", "snd2_map.py"):
    if g("status", "--porcelain", "--", f) or not g("log", "-1", "--format=%h", "--", f): sys.exit("not committed: " + f)
if MODE == "sn":
    s = table(); s["y"] = crowd(s.ra, s.dec, s.D, s.cz); s["r"] = rhub(s.m, s.zcmb, s.zhel); s["rm"] = mapratio(s.ra, s.dec, C0 * s.zcmb); s["rl"] = streams(s.ra, s.dec, s.D); s["r36"] = mapratio(s.ra, s.dec, C0 * s.zcmb, beta=.36); s["r2"] = np.log10(np.interp(s.zhd, zz, DC) / np.interp(s.zcmb, zz, DC)); sg = s.err.values / 5; pos = B.unit(s.ra, s.dec) * s.D.values[:, None]; o = {}
    def go(lab, cols, k=None, nb=2000): k = np.ones(len(s), bool) if k is None else k; k = k & np.all([np.isfinite(s[c]) for c in cols], 0); a = slope(s.r.values[k], s[cols].values[k], sg[k], s.D.values[k], pos[k], nb=nb); say(f"{lab:40s} " + "   ".join(f"{c} {b:+.4f} +- {e:.4f}" for c, b, e in zip(cols, a["b"], a["err"])) + f"   n {a['n']}"); o[lab] = [list(map(float, a["b"])), list(map(float, a["err"]))]; return a
    a = go("map alone", ["rm"]); b, e = a["b"][0], a["err"][0]; j = go("map and leftover with crowding", ["rm", "y"]); tl, el = j["b"][1], j["err"][1]; ok = abs(b - 1) <= 2 * e and b >= 3 * e and abs(tl) <= 2 * el; say("GATE:", "THE MAP STANDS" if ok else "THE MAP DOES NOT STAND"); o["gate"] = bool(ok); o["left"] = [float(tl), float(el)]
    go("beyond 40 Mpc", ["rm"], (s.D > 40).values, 600); go("no Cepheid hosts", ["rm"], (s.cal == 0).values, 600); go("map beside the listed", ["rm", "rl"], None, 600); go("map beside Pantheon's own 2M++", ["rm", "r2"], None, 600); go("strength 0.36", ["r36"], None, 600); say("map ratio and Pantheon's 2M++ ratio go together:", round(float(np.corrcoef(s.rm, s.r2)[0, 1]), 2), "; spreads", round(float(s.rm.std()), 4), round(float(s.r2.std()), 4))
else:
    ft = MODE; F = fresh(); o = {}; D0 = {s: cmb(d.ra, d.dec, d.cz) / 70 for s, d in F.items()}; Y = {s: crowd(d.ra, d.dec, D0[s], d.cz.values, arcmin=1., dv=300.) for s, d in F.items()}; q = {s: mapratio(d.ra, d.dec, D0[s] * 70) for s, d in F.items()}
    say("trend of the map's ratio with y, distance terms out:", [round(float(np.linalg.lstsq(np.c_[Y[s], terms(D0[s])], q[s], rcond=None)[0][0]), 4) for s in F], "; listed:", [round(float(np.linalg.lstsq(np.c_[Y[s], terms(D0[s])], np.log10(F[s].D.values / D0[s]), rcond=None)[0][0]), 4) for s in F])
    def at(r, sel=None, how="W20", extra=(), only=("one", "edge", "cf4"), w=None, ys_=None):
        P, ys = [], []
        for s in only:
            d = F[s]; D = np.maximum(D0[s] * 10 ** r[s], 5.); dl = 2 * np.log10(D / d.D.values); x = d.copy(); x["D"] = D; x["lms"] += dl; x["lmhi"] += dl; x["mb"], x["x"] = L.mbx(x.lms, x.lmhi); k = (D0[s] >= 20) & (D0[s] <= 120) & (x.mb >= 9) & (x.mb <= 11.5) & (True if sel is None else sel(d, D0[s], Y[s])); k = np.asarray(k); P.append(prep(x[k].reset_index(drop=True), s, ft, how=how, extra=extra)); ys.append((Y if ys_ is None else ys_)[s][k])
        at.ys = ys; return P, many(P, None if w is None else [p.use & w(p) for p in P], ys)
    def put(lab, r): say(f"{lab:44s} " + "  ".join(f"{a['q']:+.3f} +- {a['err']:.3f}" for a in r[:-1]) + f"   TOGETHER {r[-1]['q']:+.4f} +- {r[-1]['err']:.4f} ({r[-1]['z']:+.1f})  n {r[-1]['n']}"); o[lab] = [float(r[-1]["q"]), float(r[-1]["err"]), int(r[-1]["n"])]; return r[-1]
    P, r = at(q); A = put("all", r); Lo = put("lone", at(q, w=lone)[1]); Ba = put("line shape and size out", at(q, extra=("shape", "size"))[1]); sn = json.load(open(HERE + "/snd2_read_sn.json"))
    word = lambda a: "HOLDS" if a["q"] <= -3 * a["err"] else "GONE" if abs(a["q"]) <= 2 * a["err"] and a["q"] + .10 >= 3 * a["err"] else "CANNOT TELL"
    R = {"W50": at(q, how="W50")[1], "without one": at(q, only=("edge", "cf4"))[1], "without edge": at(q, only=("one", "cf4"))[1], "without cf4": at(q, only=("one", "edge"))[1], "signal to noise 15 up": at(q, lambda d, D, y: d.snr.values >= 15)[1], "beyond 60 Mpc": at(q, lambda d, D, y: D > 60)[1], "most crowded tenth out": at(q, lambda d, D, y: y < np.quantile(y, .9))[1], "stream strength 0.36": at({s: mapratio(d.ra, d.dec, D0[s] * 70, beta=.36) for s, d in F.items()})[1], "map spread 150 km/s": at({s: mapratio(d.ra, d.dec, D0[s] * 70, sig=150.) for s, d in F.items()})[1]}
    fr = [k for k, v in R.items() if put("   " + k, v)["q"] > -2 * v[-1]["err"]]
    P, _ = at(q); say("split, all:", show(split(P, ys=at.ys)))
    el = sn["left"][1]
    for lab, a, f in (("all", A, 1.9), ("lone", Lo, 2.0), ("line shape and size out", Ba, 1.7)): e3 = np.hypot(a["err"], f * el); w = word(a) if sn["gate"] else "CANNOT TELL (map does not stand)"; say(f"WORD [{ft}] {lab}: {w}" + (", STRICT" if w == "HOLDS" and a["q"] <= -3 * e3 else "") + f"   (with the supernovae's leftover error {e3:.4f}: {a['q'] / e3:+.1f})"); o["word " + lab] = w
    say("FRAGILE in:", fr if fr else "none"); o["fragile"] = fr
json.dump(o, open(HERE + f"/snd2_read_{MODE}.json", "w"), indent=0); save(f"snd2_read_{MODE}.out")
