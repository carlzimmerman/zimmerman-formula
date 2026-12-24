"""checks on made-up skies only. No real speed is opened."""
from lib2 import *
import pickle, time
t0 = time.time(); R = Read()
print("SETS  zone foot pool: n | miss mix all near | effective mix all near (raw) | distance to the first neighbour, most uses, weight of the heaviest 1 per cent in near")
for (z, f, nm), a in R.info.items():
    print("%s %-9s %-6s %5d | %s | %s | %.2f %d %.2f" % (z, f, nm, a["n"], " ".join("%s %.1e" % x for x in a["miss"].items()), " ".join("%.0f" % x for x in a["eff"].values()), a["dist"], a["most"], a["top"]))
print("weak pairs", {k: len(g["weak"]["i"]) for k, g in R.S.items()})
# order of the stored skies: the law's extra speed must follow the pull of the same column, the spread its error of motion
for s in ("U", "R", "cU", "cR"):
    d = np.log(np.median(R.L.sky("main", s, "B_canonical"), 0)) - R.m["main", s]; y = np.log(R.P[s]["gN"]); k = R.P[s]
    X = R.L.sky("main", s, "N"); hi = np.log(np.percentile(X, 84, 0) / np.percentile(X, 16, 0)); rel = k["lnerr"] + np.log(k["dist"]) + .5 * np.log(k["sep"] / k["M"]); rk = lambda x: np.argsort(np.argsort(x))
    print("order %s: rank corr law-extra/pull %.3f (moved by one place %.3f); spread/noise %.3f (moved %.3f)" % (s, np.corrcoef(rk(d), rk(y))[0, 1], np.corrcoef(rk(d), rk(np.roll(y, 1)))[0, 1], np.corrcoef(rk(hi), rk(rel))[0, 1], np.corrcoef(rk(hi), rk(np.roll(rel, 1)))[0, 1]))
MM = {"N": R.middles(R.logs("main", "N")), "K": R.middles(R.logs("known", "N"))}
for f in FOOTS:
    MM["B_" + f] = R.middles(R.logs("main", "B_" + f), f_only=(f,)); MM["KB_" + f] = R.middles(R.logs("known", "B_" + f), f_only=(f,))
fake = {s: x[:1] for s, x in R.logs("known", "N").items()}; bt = R.middles(fake, boot=300)
pickle.dump(MM, open(os.path.join(OUT, "middles.pkl"), "wb")); print("time %.0f" % (time.time() - t0))
near = {s: {} for s in L9.SAM}
def kinds(f):
    """five functions of kind (scaled later): zone's strong pairs give centre and spread, weak pairs the bump's middle."""
    F = {n: {} for n in ("bright2", "colxbright", "distxerr", "ruwe2", "bump")}
    for z in "UR":
        G = R.S[z, f]; p = R.P[z]; st, wk = G["strong"]["i"], G["weak"]["i"]
        for s in (z, "c" + z):
            q = R.P[s]; x = {k: (q[k] - p[k][st].mean()) / p[k][st].std() for k in PROP}
            F["bright2"][s] = x["MGf"] ** 2; F["colxbright"][s] = x["colf"] * x["MGf"]; F["distxerr"][s] = x["dist"] * x["lnerr"]; F["ruwe2"][s] = x["ruwe"] ** 2
            F["bump"][s] = np.exp(-.5 * sum(((q[k] - np.median(p[k][wk])) / p[k][wk].std()) ** 2 for k in PROP) / 1.5 ** 2)
    return F
KN = R.logs("known", "N")
for f in FOOTS:
    src = dict(N=MM["N"], K=MM["K"], boot=bt, real=MM["K"]); t, w, D = table(src, f, MM["B_" + f])
    print("\n%s  weights near %.3f far %.3f, law's effect near %.4f far %.4f" % (f, w["U"], w["R"], D["U"], D["R"]))
    for c in CON:
        for q in ("T", "I", "mid", "close", "T-I"):
            r = t[c][q]; a = r["arr"]["K"]; mu, em = a.mean() - r["n0"], np.hypot(a.std(ddof=1) / 8, r["by"][0] / 16)
            print("C1 %-6s %-5s known mean %+.3f (%+.1f errors of the mean) scatter main/known/resampled %.3f %.3f %.3f beyond 2 errors %.0f%% | in the law's skies %+.3f" % (c, q, a.mean(), mu / em, *r["by"], 100 * np.mean(abs(a) > 2 * r["err"]), np.mean(table(dict(src, real=MM["B_" + f]), f, MM["B_" + f])[0][c][q]["arr"]["real"])))
    F = kinds(f)
    for n, g in F.items():
        sg = np.concatenate([g[z][R.S[z, f]["strong"]["i"]] - g[z][R.S[z, f]["strong"]["i"]].mean() for z in "UR"]).std()
        for sign in (1, -1):
            X = {s: KN[s] + sign * .10 / sg * g[s] for s in L9.SAM}; M = R.middles(X, f_only=(f,)); u = table(dict(src, real=M), f, MM["B_" + f])[0]
            ch = {c: [u[c][q]["val"] - t[c][q]["val"] for q in ("T", "I", "mid", "close")] for c in CON}
            print("C2' %-10s %+d  " % (n, sign) + "  ".join("%s T %+.3f I %+.3f (mid %+.3f close %+.3f)%s" % (c, *v, " MISS" if abs(v[0] - v[1]) > .11 else "") for c, v in ch.items()))
    X = {s: KN[s] - .15 * F["bump"][s] for s in L9.SAM}; M = R.middles(X, f_only=(f,)); u = table(dict(src, real=M), f, MM["B_" + f])[0]
    print("planted: pairs like the weak ones 15%% slow at the middle: whole T %+.3f I %+.3f; zone by zone" % tuple(u["whole"][q]["val"] - t["whole"][q]["val"] for q in "TI"), {"%s %s" % k: round(u["whole"][k]["val"] - t["whole"][k]["val"], 3) for k in u["whole"] if isinstance(k, tuple)})
    err = {(z, p): max(np.std(contrasts(src[k], f)[z, p, "whole"], ddof=1) for k in ("N", "K", "boot")) for z in "UR" for p in POOLS}
    N, B, b, KNr, KB = (pooled(M, f, err)[0] for M in (MM["N"], MM["B_" + f], bt, MM["K"], MM["KB_" + f]))
    for nm, x in (("Newton", KNr), ("law", KB)):
        a = reading(x, N, B, b, f); print("C4 joined on known skies of %s: %.3f +- %.3f (mean, error of it)" % (nm, a["A"].mean(), np.hypot(a["A"].std(ddof=1) / 8, a["stat"] / 16)))
print("time %.0f" % (time.time() - t0))
