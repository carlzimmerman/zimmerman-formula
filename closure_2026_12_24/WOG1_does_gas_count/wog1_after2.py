"""WOG1, after the fact (no word): how much of the whole trend one weight takes away; 10 km/s of turbulence; the ends of the run. python3 -W ignore -B wog1_after2.py
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wog1_run import *; import wog1 as W
t = widths(); k9 = t["mb"] >= 9; a0 = P.A0["canonical"]; f = {w: fore(t, a0, w) for w in (0., .2, .37, .5, 1.)}; rg = np.random.default_rng(1)
say("FASHI, all discs above 10^9 at once, slope left at one weight: " + "; ".join("w %.2f: %+.3f" % (w, beta(t, t["v"] - q, k9)) for w, q in f.items()))
say("the same by step: "); K = steps(t)
for w, q in f.items(): say("   w %.2f: " % w + " ".join("%+.3f" % beta(t, t["v"] - q, k) for k in K))
say("half ordinary mass above and below the knee, thirds of x, w = 1: middle miss gas-poor / middle / gas-rich")
for k in K: th = np.percentile(t["x"][k], [0, 33.3, 66.7, 100]); y = (t["v"] - f[1.])[k]; say("   n %5d  " % k.sum() + " ".join("%+.3f" % np.median(y[(t["x"][k] >= a) & (t["x"][k] <= b)]) for a, b in zip(th[:-1], th[1:])))
F = json.load(open(os.path.join(HERE, "wog1_forecast.json")))["FASHI|canonical"]
for lab, kw in (("10 km/s of turbulence out", dict(turb=10.)), ("20 km/s width instead (W20)", dict(w20=True)), ("other flux", dict(other=True))):
    u = Q.sample(mmin=8.0, dmin=15, **kw); u["kind"] = "w"; u["sl"] = Q.slopes(u["ms"], u["mg"]); W._c.clear(); o = read(u, "canonical", u["v"], n=50); r = o["r"]; R = rivals(o, F); say("%-28s beta " % lab + " ".join("%+.3f" % a for a in o["b"]) + " | w=1 %.0f const %.2f %.1f run %.1f w1 %+.2f -> %s | " % (r["one"], r["w0"], r["const"], r["run"], r["w1"], o["word"]) + "; ".join("%s %.0f" % (k[:26], a["priced"]) for k, a in sorted(R.items(), key=lambda a: a[1]["priced"])[:4]))
say(END); open(os.path.join(HERE, "wog1_after2.out"), "w").write("\n".join(LG) + "\n")
