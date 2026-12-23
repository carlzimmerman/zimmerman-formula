"""KTP1 after the fact, no vote (2026-12-23): the frozen grade again, with the simulated sky mended as OPR12 and LHL1 mend it (galaxies whose halo the simulation lost).
Nothing is moved again. Three ways: (A) mended speeds in the comparison, P as planted; (B) the same, P changed ring by ring as LHL1's replay of the same pairs changes it; (C) pairs with such a galaxy left out of the comparison AND out of the planted worlds (first kick, three mock skies).
WGH1_TREE=... python3 -B ktp1_mended.py. Reads _external_data/{lhl1,opr12,ktp1}. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; from ktp1_lib import *; import ktp1_grade as G; from scipy.interpolate import CubicSpline; from concurrent.futures import ProcessPoolExecutor
E = os.path.join(REPO, "_external_data"); O = X + "/out"; TT = (0., .5, 1., 1.5, 2.); RW = ("R1", "R2", "R3", "R4", "R5", "kick10"); BASE = G.DD.copy(); S0 = np.load(E + "/opr12/sky.npz")["w"][:, :, 0]; J = lambda p: json.load(open(p)); NS = 3
SK = {(i, k): J(f"{E}/lhl1/sky_{i}_{k}.json") for i in range(5) for k in range(13)}
def at(d, q, t): return np.exp(CubicSpline(TT, np.log(np.array([d[f"{q}|{x:g}"] for x in TT])))(np.clip(t, -.25, 2.)))                      # LHL1's curve through its five speeds
def setsky(q, t): D = BASE.copy(); s = np.array([[at(SK[i, k], q, t) for k in range(13)] for i in range(5)]); D[:, :, 0] += np.log(S0) - np.log(s); G.DD = D
def rp(f, m, q, t): d = J(f"{E}/lhl1/mv/{f}_back-first_{'none_0' if m is None else f'one_{m:g}'}_1.json"); return at(d, q, t).mean(0)
def change(f, m, q, t): p = lambda a, b: rp(f, m, a, b) / rp("canonical", None, a, b); return p(q, t) / p("one", 0.)
def tag(r, f, m): return f"{O}/{r}_{f}_{'none' if m is None else m}.npz"
def left_out(j):
    """speeds per ring of one saved world, all pairs and without the pairs that hold a lost galaxy; share of those pairs"""
    r, f, m = j; z = np.load(tag(r, f, m)); D = dict(np.load(X + "/desi.npz")); D["W"] = 1000.; orp = np.load(E + "/opr12/prep.npz")["orp"]; B = np.zeros((len(z["x"]), 12)); B[:, :6] = z["x"]; B[:, 10] = z["alive"]; al = np.flatnonzero(z["alive"]); assert len(orp) == len(z["x"]); out = []
    for k in range(1, NS + 1):
        q = sky(B, float(z["a"]), seed=k); o = orp[al[q["a"]]] | orp[al[q["b"]]]; row = []
        for s in (o | ~o, ~o): T = dict({x: q[x][s] for x in ("R", "dv", "l1", "l2")}, W=1000.); row.append(ML.widths(T, ML.weights(T, D))[0][0])
        b = np.digitize(q["R"], ML.RG[1:-1]); out.append(row + [[o[b == i].mean() for i in range(4)]])
    return np.array(out).mean(0)
twin = lambda r: "main" if r in ("R1", "R2", "main") else r
if __name__ == "__main__":
    L = []; say = lambda s: (print(s, flush=True), L.append(s)); w = lambda x: "stands" if min(x) >= 5 else "gone" if x[0] < 5 else "lowered"
    jobs = sorted({(r, f, m) for f in FT for m in (0, WIN[f], 2) for r in ("main",) + RW} | {(twin(r), "canonical", None) for r in ("main",) + RW}, key=str)
    with ProcessPoolExecutor(4) as ex: V = dict(zip(jobs, ex.map(left_out, jobs)))
    n = V["main", "canonical", None]; say("share of simulated pairs with a lost galaxy, near to far: " + G.fm(n[2]) + "; speeds without slow fall, all pairs " + " ".join(f"{x:.0f}" for x in n[0]) + ", without them " + " ".join(f"{x:.0f}" for x in n[1]) + " km/s")
    for f in FT: say(f"{f}: P with those pairs / without: " + "; ".join(f"mu_K {m} {G.fm(V['main', f, m][0] / n[0])} / {G.fm(V['main', f, m][1] / n[1])}" for m in (0, WIN[f], 2)))
    ROWS = [("sky as it is", "one", 0.), ("mended with the gas simulation (t 1.56)", "main", 1.56), ("t less its error", "main", 1.29), ("t and its error", "main", 1.83), ("all lost galaxies kept", "one", 1.44), ("half of the count", "half", 1.88), ("speed of all satellites (0.65)", "main", .65), ("speed from DESI's faint companions (-0.11)", "main", -.11), ("pairs with one left out", "none", 0.)]
    for al, er, nm in ((.876, .127, "WGH1's weight 0.876 +- 0.127, as frozen"), (.8784, .1114, "joined weight 0.878 +- 0.111 (WGH2)")):
        for f in FT:
            U = (0, WIN[f], 2); say(f"\n{f}, {nm}: main row and [weakest row] at mu_K {U[0]}, {U[1]}, {U[2]}")
            for n_, q, t in ROWS:
                setsky(q, t); a_ = al / .9909 if q == "none" else al; one = lambda fn: [G.rep(lambda r: fn(r, m), f, a_, er, rows=RW) for m in U]; put = lambda c, g: f"{c} " + " ".join(f"{x['main']:.2f}" for x in g) + " [" + " ".join(f"{x['use']:.2f}" for x in g) + "] " + w([x["use"] for x in g]) + f" ({g[2]['row']})"
                s = [put("A", one(lambda r, m: G.P(r, f, m)[0]))]
                if (q, t) != ("one", 0.): s.append(put("B", one(lambda r, m: G.P(r, f, m)[0] * change(f, m, q, t))))
                if q == "none": s.append(put("C", one(lambda r, m: V[r, f, m][1] / V[twin(r), "canonical", None][1])))
                if (q, t) == ("one", 0.): s.append(put("C's worlds with all pairs", one(lambda r, m: V[r, f, m][0] / V[twin(r), "canonical", None][0])))
                say(f"  {n_:44s} " + " | ".join(s))
    G.DD = BASE; k = [G.rep(lambda r: G.P(r, f, m)[0], f, rows=RW)["use"] for f in FT for m in (0, WIN[f], 2)]; o = [J(HERE + "/ktp1_grade.json")[f"{f}|{m}"]["use"] for f in FT for m in (0, WIN[f], 2)]; say(f"\nknown answer: the frozen grade comes back to {max(abs(a - b) for a, b in zip(k, o)):.4f}"); say("change of P in the replay, t 1.56: " + "; ".join(f"{f} mu_K {m} {G.fm(change(f, m, 'main', 1.56))}" for f in FT for m in (0, WIN[f], 2)))
    say("KTP1; after the fact, no vote; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/ktp1_mended.out", "w").write("\n".join(L) + "\n")
