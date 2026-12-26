"""WBM20 step 11: the reading. WBM18's sum over all three sets at once, hidden stars from the census.
argv: read FOOT  every row on the real pairs -> wbm20_read_FOOT.json (refuses unless FROZEN_CRITERIA.md is committed and unchanged)
      dry FOOT TRUTH SEED  the same on one made-up sky | word [TAG]  both footings, errors, checks, word
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm20_pop import *
import wbm18_read as R18, subprocess
from scipy.stats import chi2
HERE = Path(__file__).resolve().parent                              # WBM18's tools bring their own folder's name along
MIX = ("few", "many", "short", "long", "heavy", "light", "loose", "firm", "record"); PIECES = dict(tight=("few", "many"), orbits=("short", "long"), ratios=("heavy", "light"), stability=("loose", "firm")); GRP = ("old near", "old far", "solved", "new")
FEWER = ("no sign of a companion on either star", "no strong or confirmed sign", "near pairs only", "far pairs only", "error under 0.05", "RUWE under 1.1", "heavy half", "light half", "without the middle (1 to 6 a0)", "separation under 15 kAU", "close pairs over 1 kAU only", "old set only", "solved set only", "new set only", "without the old set")   # section 6: rows with fewer pairs, error widened by what the fit states


def committed():
    g = lambda *a: subprocess.run(["git", "-C", str(HERE), *a, "--", "FROZEN_CRITERIA.md"], capture_output=True, text=True).stdout.strip(); return (HERE / "FROZEN_CRITERIA.md").exists() and bool(g("log", "--oneline", "-1")) and not g("status", "--porcelain")


def grades(Ds):
    """worst grade of the two stars; 9 where a star is not in the graded table (none of the reading's pairs)"""
    T = np.load(O20 / "graded_stars.npz"); ids, g = T["id"], T["grade"]; look = lambda x: np.where(np.isin(x, ids), g[np.clip(np.searchsorted(ids, x), 0, len(ids) - 1)], 9); return np.concatenate([np.maximum(look(D["id1"]), look(D["id2"])) for D in Ds.values()])


def reading(foot, V, names=SETS, rows=True):
    N = counts(); Ds, J, T, B, NL = together(names, foot, "main"); yu = lambda k2=1.17: [np.concatenate(x) for x in zip(*[y_of(D, V[k], N, k2) for k, D in Ds.items()])]; y, u = yu(); pull = J["gN"] / W.A0[foot]; out = {}

    def go(tag, y=y, B=B, NL=NL, T=T, **kw): p, e = fit20(J, y, u, B, T, NL, **kw); out[tag] = dict(beta=float(p[0]), stated=float(e[0]), p=np.round(p, 4).tolist(), e=np.round(e, 4).tolist()); return p
    go("main")
    if rows:
        cat = lambda f: [np.concatenate(x) for x in zip(*[f(D) for D in Ds.values()])]
        for v in MIX: t = [tables(k, v, foot) for k in names]; go("hidden stars " + v, T={k: np.concatenate([x[k] for x in t], -1) for k in t[0]})
        for s in ("published", "round", "long"): b, l = cat(lambda D: boost(D, foot, shape=s)); go("shapes " + s, B=b, NL=l)
        for s in ("wbm3", "steep", "flat"): b, l = cat(lambda D: boost(D, foot, size=s)); go("sizes " + s, B=b, NL=l)
        for k in (1., 1.68, 2.71): go("errors squared times %.2f" % k, y=yu(k)[0])
        for uc in (1.5, 2.0): go("cut at %.1f" % uc, uc=uc)
        far, r, g = J["d"] > 250, np.concatenate([R18.ruwes(k, D) for k, D in Ds.items()]), grades(Ds); med = np.median(J["M"][pull < 1])
        for t, q in {"no sign of a companion on either star": g == 0, "no strong or confirmed sign": g < 2, "near pairs only": ~far, "far pairs only": far, "error under 0.05": J["err"] < .05, "RUWE under 1.1": r < 1.1, "heavy half": J["M"] > med, "light half": J["M"] <= med, "without the middle (1 to 6 a0)": (pull < 1) | (pull > 6), "separation under 15 kAU": J["s"] < 15, "close pairs over 1 kAU only": J["s"] > 1, "old set only": J["grp"] < 2, "solved set only": J["grp"] == 2, "new set only": J["grp"] == 3, "without the old set": J["grp"] > 1}.items(): go(t, use=q)
        go("no slope with mass", free_m=False); go("run with separation held to 0.25 only", sigc=.25); go("size of the hidden share from the sum alone", sigf=5.)
        H = [[kicks(k, D, N, x, foot) for k, D in Ds.items()] for x in ("published", "slow")]; b = []
        for K in H: h = tuple(np.concatenate([k[0][i] for k in K], -1) for i in (0, 1)); t = np.concatenate([k[1] for k in K], -1); b.append(fit(J, y, u, B, h, NL, t)[0][0])
        out["WBM18's hidden stars (no census)"] = dict(beta=float(np.mean(b)), stated=0., p=[], e=[])
    p, e, inf, q, z = fit20(J, y, u, B, T, NL, full=True); z = z / z.std(); b = np.digitize(pull[q], R18.EDGE) - 1; g = J["grp"][q]; X = [(int(h), i, int(k.sum()), float(z[k].mean() * np.sqrt(k.sum()))) for h in np.unique(g) for i in range(7) for k in [(g == h) & (b == i)] if k.sum() > 30]; ng = len(np.unique(g)); c2 = sum(x[3] ** 2 for x in X); dof = max(1, len(X) - 2 - 2 * ng)
    st = pull[q] > 6; er = J["err"][q]; lo, hi = np.quantile(er[st], [1 / 3, 2 / 3]); a, h = z[st & (er < lo)], z[st & (er > hi)]
    out["_"] = dict(foot=foot, pairs=int(np.isfinite(y).sum()), weak=int((pull < 1).sum()), bins=X, chi2=float(c2), dof=dof, prob=float(chi2.sf(c2, dof)), strong_large_minus_small_error=float((h.mean() - a.mean()) / np.sqrt(1 / len(a) + 1 / len(h))), run=[float(inf["c0"]), float(inf["ec"])], hidden_over_census=np.round(inf["f0"], 3).tolist(), hidden_over_census_err=np.round(inf["ef"], 3).tolist(), fast_seen=inf["seen"].tolist()); return out


def known_main(foot):
    Q = [np.concatenate([np.load(f)["Q"][:, 0] for f in sorted(O20.glob("known_old-solved-new_%s_main_main_%d_*.npz" % (foot, t))) if int(f.stem.split("_")[-1]) < 400]) for t in (0, 1)]; return dict(scatter=float(np.sqrt(.5 * (Q[0].var(ddof=1) + Q[1].var(ddof=1)))), bias=float(max(abs(Q[0].mean()), abs(Q[1].mean() - 1))), n=len(Q[0]))


def errors(R, C):
    b = lambda k: R[k]["beta"]; h = lambda x, y: abs(b(x) - b(y)) / 2; s = {k: h("hidden stars " + x, "hidden stars " + y) for k, (x, y) in PIECES.items()}; s.update(sizes=h("sizes steep", "sizes flat"), errors=h("errors squared times 1.68", "errors squared times 1.00"), cut=h("cut at 1.5", "cut at 2.0"), shapes=float(np.ptp([b("main"), b("shapes published"), b("shapes round"), b("shapes long")])) / 2, known=C["bias"], floor=.05); return dict(stat=C["scatter"], **s, total=float(np.sqrt(C["scatter"] ** 2 + sum(x * x for x in s.values()))))


if __name__ == "__main__":
    if sys.argv[1] in ("read", "dry"):
        foot = sys.argv[2]
        if sys.argv[1] == "read": assert committed(), "rules not committed"; V = {k: R18.motions(k) for k in SETS}; f = HERE / ("wbm20_read_%s.json" % foot)
        else: tr, sd = float(sys.argv[3]), int(sys.argv[4]); V = {k: sky20(D, foot, tr, np.random.default_rng([20, 99, sd, len(k)]), Pop(D, k, "main"))[0] for k in SETS for D in [indexed(k)]}; f = O20 / ("read_dry%g-%d_%s.json" % (tr, sd, foot))
        R = reading(foot, V); f.write_text(json.dumps(R, indent=1)); print(sys.argv[1:], "done", len(R), "rows")
    if sys.argv[1] == "word":
        tag = sys.argv[2] if len(sys.argv) > 2 else ""; R = {f: json.loads(((O20 / ("read_%s_%s.json" % (tag, f))) if tag else (HERE / ("wbm20_read_%s.json" % f))).read_text()) for f in FEET}; K = {f: known_main(f) for f in FEET}; E = {f: errors(R[f], K[f]) for f in FEET}; t = {f: E[f]["total"] for f in FEET}; side = R18.side; w = side({f: R[f]["main"]["beta"] for f in FEET}, t); bad = []
        for f in FEET:
            m, g, e = R[f]["main"], R[f]["_"], E[f]; print("%-3s share of the boost %.2f +- %.2f: %.1f errors from Newton, %.1f from the law | pieces" % (f, m["beta"], e["total"], m["beta"] / e["total"], (m["beta"] - 1) / e["total"]), {k: round(v, 3) for k, v in e.items()}); n = R[f]; q = lambda k: (n[k]["beta"], n[k]["stated"]); print("    pairs %d, weak %d | mass scale of %s" % (g["pairs"], g["weak"], ", ".join(GRP)), np.round(m["p"][3:7], 3), "| hidden share over the census's", np.round(m["p"][7:], 2), "+-", np.round(m["e"][7:], 2), "| from fast pairs alone", g["hidden_over_census"], "+-", g["hidden_over_census_err"], "fast pairs seen", g["fast_seen"], "| extra run with separation %.2f +- %.2f" % tuple(g["run"]))
            S = [q("old set only"), q("solved set only"), q("new set only")]; wt = np.array([x[1] ** -2 for x in S]); b = np.array([x[0] for x in S]); c = float((wt * (b - (wt * b).sum() / wt.sum()) ** 2).sum()); a, d = q("near pairs only"), q("far pairs only"); nf = (a[0] - d[0]) / np.hypot(a[1], d[1])
            for nm, ok, tx in (("G1 known answers", e["known"] < .12, "%.3f" % e["known"]), ("G2 the fit describes the pairs", g["prob"] > .003, "chi2 %.1f for %d" % (g["chi2"], g["dof"])), ("G3 strong pairs do not care about their errors", abs(g["strong_large_minus_small_error"]) < 2.5, "%.1f errors" % g["strong_large_minus_small_error"]), ("G4 near and far agree", abs(nf) < 2.5, "%.1f errors" % nf), ("G5 the three sets agree", chi2.sf(c, 2) > .003, "chi2 %.1f for 2" % c)): print("    %-46s %-4s %s" % (nm, "pass" if ok else "FAIL", tx)); bad += [] if ok else [nm]
        rows = [(k, side({f: R[f][k]["beta"] for f in FEET}, t if k not in FEWER else {f: float(np.hypot(t[f], np.sqrt(max(R[f][k]["stated"] ** 2 - R[f]["main"]["stated"] ** 2, 0)))) for f in FEET})) for k in R["can"] if k not in ("main", "_")]
        for k, x in rows: print("    %-52s %-18s %s" % (k, x, " / ".join("%.2f" % R[f][k]["beta"] for f in FEET)))
        other = [k for k, x in rows if x != w and "2.71" not in k]; print("WORD by distance: %s; with the checks: %s; rows that say otherwise (%d): %s" % (w, "CANNOT TELL (%s)" % ", ".join(sorted(set(bad))) if bad else w + (", FRAGILE" if other else ""), len(other), other))
