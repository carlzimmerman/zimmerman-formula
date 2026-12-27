"""SMD3, after the fact, no word: where the new discs sit beside the older ones, who is slow, and the odds from the new discs alone.
nice python3 -W ignore -B smd3_after.py DIR      DIR holds the readings (json)      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import sys; sys.dont_write_bytecode = True; OUT = sys.argv[1]; sys.argv = sys.argv[:1]
import json, os, math, smd3 as T; S, np, L10 = T.S, T.np, T.L10
for f in S.FOOT:
    N, D = T.new(), T.first(); E = T.sample("K", N, D); y = L10(np.maximum(E["V"], 1.)) - S.base(E, f); n = E["set"] == "N"; m = json.load(open(os.path.join(OUT, "smd3_N_%s.json" % f)))["main"]
    print("[%s] odds of the lag against the law from the new discs alone: %.2f" % (f, math.exp((m["law"] ** 2 - m["lag"] ** 2) / 2)))
    print("   middle miss: new discs %+.3f (%d); older ones of 10^9.8 suns and more %+.3f (%d); lighter ones %+.3f (%d)" % (np.median(y[n]), n.sum(), np.median(y[~n & (E["log_m"] >= 9.8)]), (~n & (E["log_m"] >= 9.8)).sum(), np.median(y[~n & (E["log_m"] < 9.8)]), (~n & (E["log_m"] < 9.8)).sum()))
    r = E["x"] - np.polyval(np.polyfit(E["log_m"][n], E["x"][n], 1), E["log_m"]); q = np.digitize(r[n], np.percentile(r[n], (25, 50, 75))); print("   new discs by quarter of gas share at like mass, poor to rich:", " ".join("%+.3f (%d)" % (np.median(y[n][q == k]), (q == k).sum()) for k in range(4)))
    x = E["x"][n]; print("   new discs with more gas than stars: %+.3f (%d); with less: %+.3f (%d)" % (np.median(y[n][x > 0]), (x > 0).sum(), np.median(y[n][x <= 0]), (x <= 0).sum()))
    k = np.where(n)[0]; k = k[np.argsort(y[k])]; print("   slowest:", "; ".join("%s %+.3f (gas share %+.2f, tilt %.0f, %.1f beams)" % (E["name"][i][8:], y[i], E["x"][i], E["inc"][i], E["r_last"][i] / E["beam"][i]) for i in k[:6])); print("   fastest:", "; ".join("%s %+.3f (gas share %+.2f, tilt %.0f, %.1f beams)" % (E["name"][i][8:], y[i], E["x"][i], E["inc"][i], E["r_last"][i] / E["beam"][i]) for i in k[-6:]))
    print("   scatter of the new discs about their middle: %.3f; how the miss goes with tilt (rank) %+.2f, with beams across %+.2f, with distance %+.2f" % (1.4826 * np.median(abs(y[n] - np.median(y[n]))), *[np.corrcoef(np.argsort(np.argsort(y[n])), np.argsort(np.argsort(E[c][n] if c != "b" else (E["r_last"] / E["beam"])[n])))[0, 1] for c in ("inc", "b", "D")]))
