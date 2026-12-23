"""SND1: THE READING, once. Refuses to run twice, or while the rules or this program are not committed. python3 -B -W ignore snd1_read.py -> snd1_read.out/.json"""
from snd1_lib import *; import subprocess
g = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip()
if os.path.exists(HERE + "/snd1_read.json"): sys.exit("already read")
for f in ("FROZEN_CRITERIA.md", "snd1_read.py", "snd1_lib.py", "snd1_discs_canonical.json", "snd1_discs_alt.json"):
    if g("status", "--porcelain", "--", f) or not g("log", "-1", "--format=%h", "--", f): sys.exit("not committed: " + f)
s = table(); s["y"] = crowd(s.ra, s.dec, s.D, s.cz); s["rl"] = streams(s.ra, s.dec, s.D); s["r"] = rhub(s.m, s.zcmb, s.zhel); s["r2"] = np.log10(np.interp(s.zhd, zz, DC) / np.interp(s.zcmb, zz, DC)); raw = pd.read_csv(DATA, sep=r"\s+"); raw["key"] = raw.CID.astype(str).str.lower(); s["day"] = s.key.map(raw.groupby("key").PKMJD.median()); s["mass"] = s.mass.where(s.mass > 5, s.mass[s.mass > 5].median()); sg = s.err.values / 5; pos = B.unit(s.ra, s.dec) * s.D.values[:, None]; say_ = s.rl.notna().values; al = np.ones(len(s), bool)
def go(cols, k, more=None, cut=3., seed=7): k = k & np.all([np.isfinite(s[c].values) for c in cols], 0); return slope(s.r.values[k], s[list(cols)].values[k], sg[k], s.D.values[k], pos[k], more=() if more is None else (s[more].values[k],), cut=cut, nb=2000 if more is None and cut == 3. and k.sum() > 200 else 600, rng=np.random.default_rng(seed))
def put(lab, a, name=("",)): say(f"{lab:46s} " + "   ".join(f"{q} {b:+.4f} +- {e:.4f}" for q, b, e in zip(name, a["b"], a["err"])) + f"   n {a['n']}")
o = {}; be = go(["rl"], al); t = go(["y"], al); bo = go(["rl", "y"], al); put("beta", be, ("beta",)); put("t", t, ("t",)); put("together", bo, ("beta", "t'"))
b, eb, tt, et, tl, el = be["b"][0], be["err"][0], t["b"][0], t["err"][0], bo["b"][1], bo["err"][1]
w1 = "STREAMS RIGHT" if abs(b - 1) <= 2 * eb and b >= 3 * eb else "PLAIN REDSHIFT RIGHT" if abs(b) <= 2 * eb and 1 - b >= 3 * eb else "IN BETWEEN" if b >= 3 * eb and 1 - b >= 3 * eb else "CANNOT TELL"
w2 = "DISTANCES DO NOT MAKE THE SLOPE" if tt + .0445 >= 3 * et else "DISTANCES CAN MAKE THE SLOPE" if abs(tt + .0445) <= 2 * et and tt <= -3 * et else "CANNOT TELL"; say("WORD 1:", w1); say("WORD 2:", w2, f"({(tt + .0445) / et:+.1f} errors above -0.0445)")
say("voting rows of beta"); R = {"beyond 40 Mpc": (s.D.values > 40, None, 3.), "no Cepheid hosts": (s.cal.values == 0, None, 3.), "20 degrees off the plane": (abs(s.b.values) > 20, None, 3.), "host mass as a term": (al, "mass", 3.), "nothing pulled in": (al, None, 1e9), "seen after mid 2015": (s.day.values > 57204, None, 3.)}; fr = []
for k, (u, m, c) in R.items():
    a = go(["rl"], u, m, c); put("   " + k, a, ("beta",)); q, e = a["b"][0], a["err"][0]
    if w1 == "STREAMS RIGHT" and (q < 2 * e or abs(q - 1) > 3 * e) or w1 == "PLAIN REDSHIFT RIGHT" and (1 - q < 2 * e or abs(q) > 3 * e): fr.append(k)
    o["beta " + k] = [q, e, a["n"]]; a = go(["y"], u, m, c); put("   " + k, a, ("t",)); o["t " + k] = [a["b"][0], a["err"][0], a["n"]]
say("FRAGILE in:", fr if fr else "none")
for ft in ("canonical", "alt"):
    d = json.load(open(HERE + f"/snd1_discs_{ft}.json")); bs = [0., .5, 1., 1.5]
    for k, f in (("all", 1.9), ("lone", 2.0), ("bare", 1.7)):
        v = np.interp(b, bs, [d[f"b{x:.1f}"][k][0] for x in bs]); e = np.interp(b, bs, [d[f"b{x:.1f}"][k][1] for x in bs]); sl = (d["b1.0"][k][0] - d["b0.0"][k][0]); e2 = np.hypot(e, sl * eb); e3 = np.hypot(e2, f * el); ok = v <= -3 * e2 and abs(tl) <= 2 * el; say(f"{ft} {k}: slope {v:+.4f} +- {e2:.4f} ({v / e2:+.1f}); with the error of t' {e3:.4f} ({v / e3:+.1f}): " + ("HOLDS" + (", STRICT" if v <= -3 * e3 else "") if ok else "not shown")); o[f"{ft} {k}"] = [float(v), float(e2), float(e3)]
say("information"); a = go(["r2"], al); put("   2M++ streams alone, all", a, ("beta2",)); a = go(["r2"], say_); put("   2M++ streams alone, same supernovae", a, ("beta2",)); a = go(["rl", "r2"], al); put("   both", a, ("beta", "beta2")); a = go(["y"], say_); put("   t, supernovae with a listed say", a, ("t",)); a = go(["r2", "y"], al); put("   2M++ and leftover", a, ("beta2", "t'"))
for lab, v in (("r", s.r.values), ("r less r_L", (s.r - s.rl).values)):
    k = np.isfinite(v); e = np.quantile(s.y[k], [1 / 3, 2 / 3]); j = np.digitize(s.y[k], e); w = sg[k] ** -2.; v = v[k] - np.average(v[k], weights=w); say(f"   {lab} by thirds of y: " + "  ".join(f"y {s.y[k][j == i].mean():.2f}: {np.average(v[j == i], weights=w[j == i]):+.4f} +- {np.sqrt(np.average(v[j == i] ** 2, weights=w[j == i]) / (j == i).sum()):.4f}" for i in range(3)))
o.update(beta=[b, eb], t=[tt, et], both=[list(map(float, bo["b"])), list(map(float, bo["err"]))], words=[w1, w2], fragile=fr); json.dump(o, open(HERE + "/snd1_read.json", "w"), indent=0, default=float); save("snd1_read.out")
