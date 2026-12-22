#!/usr/bin/env python3
"""KND1 step 2: known answers and twins on mocks, before any real split. nice -n 10 python3 -W ignore -B knd1_checks.py ka4 | mocks <CARRIED|HALF|KEPT|SHUFFLE> | join. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from knd1_core import *; SH = os.path.join(X_, "chk"); os.makedirs(SH, exist_ok=True)
def setup():
    c, p = load(), table(); S = take(c, p, PR["S"]); M = draws(S, 100, np.random.default_rng(3)); CW = np.array([cells(S, m) for m in M]); S0 = zero(S, CW[0]); T = tables(S, CW[0]); return S, CW, S0, T
if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "ka4":
        c, p = load(), table(); S = sample(c, p, R=(30., 450.)); S["rg"] = ED; S["S"] = np.zeros(len(S["ok"])); w = cells(S, draws(S, 0, None)[0]); W = widths(S, w[None], 0., eg=np.array([0.])); T = tables(S, w); N = {q: [float(np.exp(lnN(W[q][1][0, 0], T[q][f]))) for f in (0, 1)] for q in W}; ok = abs(N["red"][0] - 3.08) < .05 and abs(N["blue"][0] - 1.28) < .05; json.dump(dict(N=N, ok=bool(ok)), open(os.path.join(SH, "ka4.json"), "w")); print("KA4 all of LVM1's hosts, e = 0: N", N, "PASS" if ok else "FAIL")
    if mode == "mocks":
        tr = sys.argv[2]; S, CW, S0, T = setup(); rng = np.random.default_rng({"CARRIED": 1, "HALF": 2, "KEPT": 3, "SHUFFLE": 4, "SHUFFLE2": 5}[tr]); i, red = S["i"], S["red"][S["i"]]; V = Vh(S["lm"][i], "canonical"); dS = meanS(S, CW[0], True) - S0; y = lambda q, N: float(np.interp(np.log(N), np.log(NS_), T[q][0])); full, none = y("red", 3.08), y("red", 1.28); fr = dict(CARRIED=0., HALF=.5, KEPT=1., SHUFFLE=0., SHUFFLE2=0.)[tr]; yr = none + fr * (full - none); e = (full - yr) / (dS * LN10); yb = y("blue", 1.28); lX = [float(lnN(yr, T["red"][f]) - lnN(yb, T["blue"][f])) for f in (0, 1)]; sc = np.where(S["red"], *PR["sc"]); res = []
        fl = {}; W0 = widths(S, CW[:1], S0, eg=np.array([0.])); rk = np.clip(np.searchsorted(ED, S["R"], side="right") - 1, 0, 9)
        for q, cc in (("red", True), ("blue", False)):         # floor share per ring as in the real sample, no split by S
            k = red == cc; ff = [fit(S["dv"][k & (rk == t)] / V[k & (rk == t)], V[k & (rk == t)], 2000., np.ones((1, (k & (rk == t)).sum())), np.zeros((k & (rk == t)).sum(), int), 1)[1][0, 0] for t in range(10)]; fl[cc] = np.array(ff)
        F = np.where(red, fl[True][rk], fl[False][rk]); nm = 40 if tr[:4] == "SHUF" else 100; nb = 3
        for m in range(nm):
            St = S["S"] + rng.normal(0, 1, len(sc)) * sc; wd = V * np.exp(np.where(red, yr, yb) + e * LN10 * (St[i] - S0)); dv = rng.normal(0, 1, len(i)) * wd; bad = np.abs(dv) > 2000
            while bad.any(): dv[bad] = rng.normal(0, 1, bad.sum()) * wd[bad]; bad = np.abs(dv) > 2000
            dv = np.where(rng.random(len(i)) < F, rng.uniform(-2000, 2000, len(i)), dv); s = S
            if tr[:4] == "SHUF":
                s = dict(S, S=S["S"].copy()); ce = np.clip(((S["lm"] - 10.6) / .1 + 1e-9).astype(int), 0, 9) + 10 * S["red"]
                for x in np.unique(ce): g = np.flatnonzero((ce == x) & np.isfinite(S["S"]) & (CW[0] > 0)); s["S"][g] = S["S"][rng.permutation(g)]
                if m == 0:                           # the slope that the cells' own means must leave behind (D1)
                    u = CW[0] > 0; mu = np.array([np.average(S["S"][u & (ce == x)], weights=CW[0][u & (ce == x)]) if (u & (ce == x)).any() else 0. for x in range(20)])[ce]; pq = [np.cov(mu[u & (S["red"] == q)], aweights=CW[0][u & (S["red"] == q)]) / np.cov(S["S"][u & (S["red"] == q)], aweights=CW[0][u & (S["red"] == q)]) for q in (True, False)]; print(f"{tr}: share of the variance of S between mass cells red {pq[0]:.3f}, blue {pq[1]:.3f}; slope expected from it {e * pq[0]:.3f} to {e * pq[1]:.3f}"); np.savez(os.path.join(SH, "between.npz"), pq=pq, e=e)
                if tr == "SHUFFLE2": s["S"] = s["S"] - mu + np.where(S["red"], meanS(S, CW[0], True), S0)
            L = widths(s, CW if m < nb else CW[:1], S0, dv=dv); ee = peak(L["red"][0] + L["blue"][0]); z0 = np.zeros(len(ee)); r = [ee]
            for f in (0, 1): r += [lnN(at(L["red"][1], v), T["red"][f]) - lnN(at(L["blue"][1], v), T["blue"][f]) for v in (z0, ee)]
            r = np.array(r); res.append(np.r_[r[:, 0], r[:, 1:].std(1) if m < nb else np.zeros(5), [(r[1] - r[2])[1:].std(), (r[3] - r[4])[1:].std()] if m < nb else [0, 0]])
        np.savez(os.path.join(SH, tr + ".npz"), r=np.array(res), nb=nb, e=e, lX=lX, dS=dS, S0=S0); print(tr, "planted e %.2f, ln X_S %.2f / %.2f; dS %.3f" % (e, *lX, dS), "back e %.2f +- %.2f" % (np.array(res)[:, 0].mean(), np.array(res)[:, 0].std()))
    if mode == "join":
        O = []; P = lambda s: (print(s), O.append(s)); k4 = json.load(open(os.path.join(SH, "ka4.json"))); C = dict(KA4=k4["ok"]); P(f"KND1 checks before any real split. kappa = 1/2, 5.41 and L* FITTED; footings never pooled\nKA4 all of LVM1's hosts, e = 0: N red {k4['N']['red'][0]:.2f}, blue {k4['N']['blue'][0]:.2f} (3.08, 1.28): {'PASS' if k4['ok'] else 'FAIL'}"); good = True; PW = {}
        for tr, nm in (("CARRIED", "CENTRAL SPEED CARRIES IT"), ("HALF", "SHARED"), ("KEPT", "COLOUR KEEPS IT")):
            z = np.load(os.path.join(SH, tr + ".npz")); r, nb = z["r"], int(z["nb"]); sg = r[:nb, 5:].mean(0); be, bx = r[:, 0].mean() - z["e"], r[:, 2].mean() - z["lX"][0]; ce, cx = np.mean(np.abs(r[:, 0] - z["e"]) < sg[0]), np.mean(np.abs(r[:, 2] - z["lX"][0]) < sg[2]); ok = abs(be) < .05 and abs(bx) < .10 and .55 <= ce <= .8 and .55 <= cx <= .8; good &= ok; P(f"KA1 truth {tr}: e planted {z['e']:.2f}, back {be:+.3f} off, error {sg[0]:.2f}, scatter {r[:, 0].std():.2f}, covers {ce:.2f}; ln X_S planted {z['lX'][0]:.2f}, back {bx:+.3f} off, error {sg[2]:.2f}, scatter {r[:, 2].std():.2f}, covers {cx:.2f}: {'PASS' if ok else 'FAIL'}")
            for f, ft in enumerate(FEET): ws = [words(np.array([x[1 + 2 * f]]), np.array([x[2 + 2 * f]]), (sg[2 + 2 * f], sg[5 + f])) for x in r]; u = {w: ws.count(w) / len(ws) for w in set(ws)}; PW[f"{tr}|{ft}"] = u; P(f"   twin [{ft}]: {u}{'' if u.get(nm, 0) >= .7 else '   WEAK TEST for ' + nm}")
        z = np.load(os.path.join(SH, "SHUFFLE.npz"))["r"][:, 0]; k2 = abs(z.mean()) < 3 * z.std() / len(z) ** .5; P(f"KA2 S shuffled within colour and mass: e {z.mean():+.3f} +- {z.std() / len(z) ** .5:.3f}: {'PASS' if k2 else 'FAIL'}"); z2 = np.load(os.path.join(SH, "SHUFFLE2.npz"))["r"][:, 0]; bt = np.load(os.path.join(SH, "between.npz")); k3 = abs(z2.mean()) < 3 * z2.std() / len(z2) ** .5; P(f"KA2 as worded is at fault (DEPARTURES D1): the cells keep their own mean S, which leaves {bt['e'] * bt['pq'].min():.3f} to {bt['e'] * bt['pq'].max():.3f}. With the cells' means taken off: e {z2.mean():+.3f} +- {z2.std() / len(z2) ** .5:.3f}: {'PASS' if k3 else 'FAIL'}"); C.update(KA1=bool(good), KA2_as_worded=bool(k2), KA2_corrected=bool(k3)); json.dump(dict(checks=C, power=PW), open(os.path.join(HERE_, "knd1_checks.json"), "w"), indent=1); open(os.path.join(HERE_, "knd1_checks.out"), "w").write("\n".join(O) + "\n")
