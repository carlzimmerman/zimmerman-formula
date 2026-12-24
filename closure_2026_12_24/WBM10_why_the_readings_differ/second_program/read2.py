"""the reading. Opens the real speeds. The main result, the rows, the joined reading."""
from lib2 import *
import pickle, json, time
t0 = time.time(); R = Read(); MM = pickle.load(open(os.path.join(OUT, "middles.pkl"), "rb")); lab = {"T": "T strong", "I": "I others", "T-I": "T - I"}; res = {}
V = {s: np.log(R.L.real(s, "all"))[None] for s in L9.SAM}; print("pairs without a speed:", {s: int((~np.isfinite(v)).sum()) for s, v in V.items()})
base = dict(N=MM["N"], K=MM["K"], real=R.middles(V), boot=R.middles(V, boot=300)); MB = {f: MM["B_" + f] for f in FOOTS}
def show(t, f, all_=False):
    for c in CON:
        print("  %-9s %-6s " % (f, c) + "  ".join("%s %+.3f +- %.3f" % (lab.get(q, q), t[c][q]["val"], t[c][q]["err"]) for q in t[c] if not isinstance(q, tuple)) + "  " + word1(t[c]))
        if all_:
            print("            " + "  ".join("%s %s %+.3f +- %.3f" % ({"U": "near", "R": "far"}[q[0]], q[1], t[c][q]["val"], t[c][q]["err"]) for q in t[c] if isinstance(q, tuple)))
def row(name, srcs, MBs, all_=False, **k):
    print("\n" + name); t = {f: table(srcs[f], f, MBs[f], **k) for f in FOOTS}; w = {}
    for f in FOOTS:
        show(t[f][0], f, all_)
    for c in CON:
        w[c] = both(*[word1(t[f][0][c]) for f in FOOTS])
    print("  words, both footings: first %s | second %s | whole %s" % (w["first"], w["second"], w["whole"])); res[name] = dict(words=w, **{f: {c: {str(q): [round(r["val"], 4), round(r["err"], 4)] for q, r in t[f][0][c].items()} for c in CON} for f in FOOTS}); return t
S0 = {f: base for f in FOOTS}; t = row("MAIN", S0, MB, True)
for f in FOOTS:
    print("  by source (main, known, resampled), whole:", f, {q: np.round(t[f][0]["whole"][q]["by"], 3).tolist() for q in ("T", "I", "T-I")}, "weights near", round(t[f][1]["U"], 3))
row("near alone", S0, MB, zones="U"); row("far alone", S0, MB, zones="R"); row("middle pairs alone", S0, MB, others=("mid",)); row("close pairs alone", S0, MB, others=("close",))
for case in ("published", "nohidden"):
    N = R.middles(R.logs(case, "N"), ref=case); B = {f: R.middles(R.logs(case, "B_" + f), ref=case, f_only=(f,)) for f in FOOTS}
    s = dict(N=N, K=base["K"], real=R.middles(V, ref=case), boot=R.middles(V, ref=case, boot=300)); row("skies: " + case, {f: s for f in FOOTS}, B)
raw = dict(N=R.middles(R.logs("main", "N"), near="raw"), K=R.middles(R.logs("known", "N"), near="raw"), real=R.middles(V, near="raw"), boot=R.middles(V, near="raw", boot=300))
row("partners not balanced (limit 3 units, as WBM5)", {f: raw for f in FOOTS}, {f: R.middles(R.logs("main", "B_" + f), near="raw", f_only=(f,)) for f in FOOTS})
# masses corrected for colour and brightness: three numbers, fitted on strong pairs, every sky with its own fit; mean of the Newton skies' fit taken off
cs, cb = {}, {}
for f in FOOTS:
    Q = R.L.design(f, third=True); bet = lambda X: np.array([R.L.beta(Q, {s: np.exp(X[s][i]) for s in "UR"}) for i in range(len(X["U"]))])
    X = {"N": R.logs("main", "N"), "K": R.logs("known", "N"), "real": V}; b = {k: bet(x) for k, x in X.items()}; n0 = b["N"].mean(0)
    XB = R.logs("main", "B_" + f); bB = bet(XB)
    cor = lambda x, be: {s: np.stack([x[s][i] - R.L.delta(s, be[i] - n0) / 2 for i in range(len(be))]) for s in L9.SAM}
    M = {k: R.middles(cor(x, b[k]), f_only=(f,)) for k, x in X.items()}; M["boot"] = R.middles(cor(V, b["real"]), f_only=(f,), boot=300); cs[f] = M; cb[f] = R.middles(cor(XB, bB), f_only=(f,)); print("correction %s: %s +- %s" % (f, np.round(b["real"][0] - n0, 3), np.round(b["N"].std(0), 3)))
row("masses corrected for colour and brightness", cs, cb)
main = res["MAIN"]["words"]["whole"]; print("\nLANE WORD:", main, "| rows with another word:", [k for k, v in res.items() if v["words"]["whole"] != main])
# readings: matched, against all strong pairs, joined
print("\nREADINGS (share of the boost, errors with registered systematic ones)"); Zw = {}
for f in FOOTS:
    c = {k: contrasts(base[k], f) for k in ("N", "K", "boot")}; err = {(z, p): max(c[k][z, p, "whole"].std(ddof=1) for k in c) for z in "UR" for p in POOLS}; sig = lambda M: {z: M[z, f, "weak", "r"] - M[z, f, "strong", "mix"] for z in "UR"}
    chi = pooled(base["real"], f, err)[1]; print(f, "chi2 of the three pools (2 degrees):", {z: round(float(v[0]), 2) for z, v in chi.items()})
    eo = {k: (9e9 if k[1] == "strong" else v) for k, v in err.items()}; es = {k: (9e9 if k[1] != "strong" else v) for k, v in err.items()}
    for nm, g in (("matched", lambda M: matched(M, f)), ("against all strong", sig), ("against strong balanced to weak", lambda M: {z: M[z, f, "weak", "r"] - M[z, f, "strong", "all"] for z in "UR"}), ("JOINED", lambda M: pooled(M, f, err)[0]), ("joined, other pools only", lambda M: pooled(M, f, eo)[0])):
        for tag, zs in (("together", "UR"), ("near", "U"), ("far", "R")):
            a = reading(g(base["real"]), g(base["N"]), g(MB[f]), g(base["boot"]), f, zs); a = {k: float(np.ravel(v)[0]) for k, v in a.items()}; Zw.setdefault((nm, tag), {})[f] = a
            print("  %-9s %-32s %-8s share %+.3f +- %.3f (counting errors only %.3f)  from Newton %+.2f  from the law %+.2f" % (f, nm, tag, a["A"], a["err"], a["stat"], a["zN"], a["zB"]))
for k, v in Zw.items():
    print("  word %-32s %-8s %s" % (*k, word5(v)))
res["readings"] = {" ".join(k): v for k, v in Zw.items()}; json.dump(res, open(os.path.join(HERE, "read2.json"), "w"), indent=1); pickle.dump(base, open(os.path.join(OUT, "real_middles.pkl"), "wb")); print("time %.0f" % (time.time() - t0))
