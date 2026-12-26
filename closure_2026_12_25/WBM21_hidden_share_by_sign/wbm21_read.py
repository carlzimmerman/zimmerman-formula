"""WBM21 step 3: the reading, WBM20's with the hidden share told by the stars' own signs. argv: read FOOT | dry FOOT TRUTH SEED | word [TAG]
Runs on real weak pairs only when FROZEN_CRITERIA.md is committed. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm21_known import *
HOW = ("signs+distance", "full", "full+brightness")


def committed21():
    g = lambda *a: subprocess.run(["git", "-C", str(HERE), *a, "--", "ADDENDUM_A1_RULES.md" if ANG else "FROZEN_CRITERIA.md"], capture_output=True, text=True).stdout.strip(); return bool(g("log", "--oneline", "-1")) and not g("status", "--porcelain")


def strong_thirds(z, q, J, Ds, r, pull):
    st = pull[q] > 6; f = lambda k: float(z[k].mean() * np.sqrt(k.sum())); o = {}
    for nm, v in (("RUWE", r), ("brightness", np.concatenate([bright(D) for D in Ds.values()])), ("distance", J["d"]), ("mass", J["M"])): c = np.quantile(v[q][st], [0, 1 / 3, 2 / 3, 1]); o[nm] = [round(f(st & (v[q] >= c[i]) & (v[q] <= c[i + 1])), 2) for i in range(3)]
    return o


def reading21(foot, V):
    N = counts(); Ds, J, T, B, NL = together(SETS, foot, "main"); Zk = kinds(Ds, J); yu = lambda k2=1.17: [np.concatenate(x) for x in zip(*[y_of(D, V[k], N, k2) for k, D in Ds.items()])]; y, u = yu(); pull = J["gN"] / W.A0[foot]; r = np.concatenate([R18.ruwes(k, D) for k, D in Ds.items()]); g = grades(Ds); out = {}

    def go(tag, y=y, B=B, NL=NL, T=T, Zk=Zk, **kw): p, e = fit21(J, Zk, y, u, B, T, NL, **kw); out[tag] = dict(beta=float(p[0]), stated=float(e[0]), p=np.round(p, 4).tolist(), e=np.round(e, 4).tolist())
    go("main"); cat = lambda f: [np.concatenate(x) for x in zip(*[f(D) for D in Ds.values()])]
    for h in ("set", "signs") + HOW[:2]: go("kinds: " + h, Zk=kinds(Ds, J, h))
    for v in MIX: t = [tables(k, v, foot) for k in SETS]; go("hidden stars " + v, T={k: np.concatenate([x[k] for x in t], -1) for k in t[0]})
    for s in ("published", "round", "long"): b, l = cat(lambda D: boost(D, foot, shape=s)); go("shapes " + s, B=b, NL=l)
    for s in ("wbm3", "steep", "flat"): b, l = cat(lambda D: boost(D, foot, size=s)); go("sizes " + s, B=b, NL=l)
    for k in (1., 1.68, 2.71): go("errors squared times %.2f" % k, y=yu(k)[0])
    for uc in (1.5, 2.0): go("cut at %.1f" % uc, uc=uc)
    far, med = J["d"] > 250, np.median(J["M"][pull < 1])
    for t, q in {"RUWE under 1.05": r < 1.05, "RUWE under 1.02": r < 1.02, "RUWE 1.02 and over": r >= 1.02, "no sign of a companion on either star": g == 0, "no strong or confirmed sign": g < 2, "near pairs only": ~far, "far pairs only": far, "error under 0.05": J["err"] < .05, "heavy half": J["M"] > med, "light half": J["M"] <= med, "without the middle (1 to 6 a0)": (pull < 1) | (pull > 6), "separation under 15 kAU": J["s"] < 15, "close pairs over 1 kAU only": J["s"] > 1, "old set only": J["grp"] < 2, "solved set only": J["grp"] == 2, "new set only": J["grp"] == 3, "without the old set": J["grp"] > 1}.items(): go(t, use=q)
    go("no slope with mass", free_m=False); go("run with separation held to 0.25 only", sigc=.25)
    p, e, inf, q, z = fit21(J, Zk, y, u, B, T, NL, full=True); z = z / z.std(); b = np.digitize(pull[q], R18.EDGE) - 1; h = J["grp"][q]; X = [(int(a), i, int(k.sum()), float(z[k].mean() * np.sqrt(k.sum()))) for a in np.unique(h) for i in range(7) for k in [(h == a) & (b == i)] if k.sum() > 30]; c2 = sum(x[3] ** 2 for x in X); dof = max(1, len(X) - 2 - 2 * len(np.unique(h)))
    st = pull[q] > 6; er = J["err"][q]; lo, hi = np.quantile(er[st], [1 / 3, 2 / 3]); a, c = z[st & (er < lo)], z[st & (er > hi)]; S_ = share(inf["phi"], np.clip(mix(T["F"], p[0]), 1e-4, .9)); wk = pull < 1
    out["_"] = dict(foot=foot, pairs=int(q.sum()), weak=int((q & wk).sum()), bins=X, chi2=float(c2), dof=dof, prob=float(chi2.sf(c2, dof)), strong_large_minus_small_error=float((c.mean() - a.mean()) / np.sqrt(1 / len(a) + 1 / len(c))), thirds=strong_thirds(z, q, J, Ds, r, pull), hidden_share={"RUWE %.2f to %.2f" % (REDGE[i], REDGE[i + 1]): [round(float(S_[(r >= REDGE[i]) & (r < REDGE[i + 1]) & w].mean()), 3) for w in (wk, ~wk)] for i in range(4) if ((r >= REDGE[i]) & (r < REDGE[i + 1]) & q).any()}, hidden_all=[round(float(S_[w].mean()), 3) for w in (wk, ~wk)], fast=dict(seen=[float(x) for x in inf["n"]], told=[round(float(x), 1) for x in inf["mu"]])); return out


def known21(foot):
    Q = [np.concatenate([np.load(f)["Q"][:, 0] for f in sorted(OUT21.glob("known_%s_main_main_%d_*.npz" % (foot, t))) if int(f.stem.split("_")[-1]) < 400]) for t in (0, 1)]; return dict(scatter=float(np.sqrt(.5 * (Q[0].var(ddof=1) + Q[1].var(ddof=1)))), bias=float(max(abs(Q[0].mean()), abs(Q[1].mean() - 1))), n=len(Q[0]), mean=[float(x.mean()) for x in Q])


def errors21(R, C):
    b = lambda k: R[k]["beta"]; h = lambda x, y: abs(b(x) - b(y)) / 2; s = {k: h("hidden stars " + x, "hidden stars " + y) for k, (x, y) in PIECES.items()}; s.update(kinds=float(np.ptp([b("main")] + [b("kinds: " + x) for x in HOW[:2]])) / 2, sizes=h("sizes steep", "sizes flat"), errors=h("errors squared times 1.68", "errors squared times 1.00"), cut=h("cut at 1.5", "cut at 2.0"), shapes=float(np.ptp([b("main"), b("shapes published"), b("shapes round"), b("shapes long")])) / 2, known=C["bias"], floor=.05); return dict(stat=C["scatter"], **s, total=float(np.sqrt(C["scatter"] ** 2 + sum(x * x for x in s.values()))))


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] in ("read", "dry"):
        foot = a[1]
        if a[0] == "read": assert committed21(), "rules not committed"; V = {k: R18.motions(k) for k in SETS}; f = HERE / ("wbm21_%sread_%s.json" % ("a1_" * bool(ANG), foot))
        else:
            tr, sd = float(a[2]), int(a[3]); Ds = {k: indexed(k) for k in SETS}; J_ = together(SETS, foot, "main")[1]; fs = shares(foot, J_, None); V = {}; i0 = 0
            for k, D in Ds.items(): m = len(D["s"]); q = Pop(D, k, "main"); q.F = share(fs[i0:i0 + m], q.F); i0 += m; V[k] = sky20(D, foot, tr, np.random.default_rng([21, 99, sd, len(k)]), q)[0]
            f = OUT21 / ("dry%g-%d_%s.json" % (tr, sd, foot))
        R = reading21(foot, V); f.write_text(json.dumps(R, indent=1)); print(a, "done", len(R), "rows")
    if a[0] == "word":
        tag = a[1] if len(a) > 1 else ""; R = {f: json.loads((OUT21 / ("%s_%s.json" % (tag, f)) if tag else HERE / ("wbm21_%sread_%s.json" % ("a1_" * bool(ANG), f))).read_text()) for f in FEET}; K = {f: known21(f) for f in FEET}; E = {f: errors21(R[f], K[f]) for f in FEET}; t = {f: E[f]["total"] for f in FEET}; side = R18.side; w = side({f: R[f]["main"]["beta"] for f in FEET}, t); bad = []
        ALL = set(FEWER) | {"RUWE under 1.05", "RUWE under 1.02", "RUWE 1.02 and over"}
        for f in FEET:
            m, g, e = R[f]["main"], R[f]["_"], E[f]; print("%-3s share of the boost %.2f +- %.2f: %.1f errors from Newton, %.1f from the law | pieces" % (f, m["beta"], e["total"], m["beta"] / e["total"], (m["beta"] - 1) / e["total"]), {k: round(v, 3) for k, v in e.items()}); n = R[f]; q = lambda k: (n[k]["beta"], n[k]["stated"])
            print("    pairs %d, weak %d | mass scale of %s" % (g["pairs"], g["weak"], ", ".join(GRP)), np.round(m["p"][3:7], 3), "| log odds: sets", np.round(m["p"][7:11], 2), "kinds", np.round(m["p"][11:-4], 2), "| slope with mass %.3f, extra run with separation %.2f" % (m["p"][1], m["p"][2])); print("    share of pairs with a hidden star (weak, others):", g["hidden_share"], "all", g["hidden_all"], "| strong pairs by thirds, in errors:", g["thirds"])
            S = [q("old set only"), q("solved set only"), q("new set only")]; wt = np.array([x[1] ** -2 for x in S]); b = np.array([x[0] for x in S]); c = float((wt * (b - (wt * b).sum() / wt.sum()) ** 2).sum()); x, d = q("near pairs only"), q("far pairs only"); nf = (x[0] - d[0]) / np.hypot(x[1], d[1]); th = max(abs(v) for h in g["thirds"].values() for v in h)
            for nm, ok, tx in (("G1 known answers", e["known"] < .12, "%.3f" % e["known"]), ("G2 the fit describes the pairs", g["prob"] > .003, "chi2 %.1f for %d" % (g["chi2"], g["dof"])), ("G3 strong pairs do not care about their errors", abs(g["strong_large_minus_small_error"]) < 2.5, "%.1f errors" % g["strong_large_minus_small_error"]), ("G4 near and far agree", abs(nf) < 2.5, "%.1f errors" % nf), ("G5 the three sets agree", chi2.sf(c, 2) > .003, "chi2 %.1f for 2" % c), ("G6 strong pairs alike whatever sign, light, distance, mass", th < 3, "largest %.1f errors" % th)): print("    %-58s %-4s %s" % (nm, "pass" if ok else "FAIL", tx)); bad += [] if ok else [nm]
        rows = [(k, side({f: R[f][k]["beta"] for f in FEET}, t if k not in ALL else {f: float(np.hypot(t[f], np.sqrt(max(R[f][k]["stated"] ** 2 - R[f]["main"]["stated"] ** 2, 0)))) for f in FEET})) for k in R["can"] if k not in ("main", "_")]
        for k, x in rows: print("    %-52s %-18s %s" % (k, x, " / ".join("%.2f" % R[f][k]["beta"] for f in FEET)))
        wild = [k for k, x in rows if ANG and any(not .6 < v < 1.6 for f in FEET for v in R[f][k]["p"][3:3 + (4 if k.startswith("kinds") else (len(R[f][k]["p"]) - len(R[f]["main"]["p"]) + 12) // 3)])]; print("rows with an impossible mass scale, no vote:", wild) if ANG else None; other = [k for k, x in rows if k not in wild and x != w and "2.71" not in k and k not in ("kinds: set", "kinds: signs")]; print("WORD by distance: %s; with the checks: %s; rows that say otherwise (%d): %s" % (w, "CANNOT TELL (%s)" % ", ".join(sorted(set(bad))) if bad else w + (", FRAGILE" if other else ""), len(other), other))
