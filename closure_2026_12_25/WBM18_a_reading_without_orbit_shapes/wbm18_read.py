"""WBM18: the reading. argv: `read SET FOOT` fits the real pairs of one set, all rows and gates -> read_SET_FOOT.json; `dry SET FOOT TRUTH SEED` the same on one made-up sky; `word` puts both footings and all sets together.
Runs on real pairs only when FROZEN_CRITERIA.md is committed. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm18_known import *
import subprocess
from scipy.stats import chi2
EDGE = np.array([0, .4, 1, 2.5, 6, 20, 100, 1e9]); NAMES = {"old": "the old pairs (20,472 wide, 24,956 close)", "solved": "pairs with a solved star (WBM17)", "new": "pairs no other lane reads (WBM7)"}


def motions(name):
    """real motions, km/s, in the order of sample(name)"""
    if name == "old": return np.concatenate([load(k)["dv"] for k in ("U", "R", "cU", "cR")])
    if name == "new": return np.concatenate([load(k)["dv"] for k in ("N", "cN")])
    z = np.load(REPO / "_external_data/wbm17/locked_motion.npz"); D = load("17"); pos = {k: i for i, k in enumerate(zip(z["id1"].tolist(), z["id2"].tolist()))}; return z["dv"][[pos[k] for k in zip(D["id1"].tolist(), D["id2"].tolist())]]


def ruwes(name, D):
    f = OUT / ("ruwe_%s.npy" % name)
    if not f.exists(): import wbm8_data as B; A = np.load(B.SIDE / "stage_A.npz"); ids = A["source_id"]; o = np.argsort(ids); r = A["ruwe"]; np.save(f, np.maximum(*[np.nan_to_num(r[o[np.searchsorted(ids, D[k], sorter=o)]], nan=1.) for k in ("id1", "id2")]))
    return np.load(f)


def reading(name, foot, D, v, quiet=False):
    N = counts(); y, u = y_of(D, v, N); B, NL = boost(D, foot); (Hp, tp), (Hs, ts) = [kicks(name, D, N, x, foot) for x in ("published", "slow")]; pull = D["gN"] / W.A0[foot]; out = {}
    def go(tag, y=y, u=u, B=B, NL=NL, H=(Hp, Hs), T=(tp, ts), **kw):
        r = [fit(D, y, u, B, h, NL, t, **kw) for h, t in zip(H, T)]; b = [q[0][0] for q in r]; out[tag] = dict(beta=float(np.mean(b)), pub=float(b[0]), slow=float(b[1]), stated=float(np.mean([q[1][0] for q in r])), p=[np.round(q[0], 4).tolist() for q in r]); return r
    go("main")
    for s in ("published", "round", "long"): b, n = boost(D, foot, shape=s); go("shapes " + s, B=b, NL=n)
    for s in ("wbm3", "steep", "flat"): b, n = boost(D, foot, size=s); go("sizes " + s, B=b, NL=n)
    for k in (1., 1.68, 2.71): go("errors squared times %.2f" % k, y=y_of(D, v, N, k)[0])
    for uc in (1.5, 2.0): (a, ta), (b, tb) = [kicks(name, D, N, x, foot, uc) for x in ("published", "slow")]; go("cut at %.1f" % uc, H=(a, b), T=(ta, tb), uc=uc)
    far = D["far"] if "far" in D else D["d"] > (250 if name == "old" else np.median(D["d"][pull < 1])); r = ruwes(name, D)
    rows = {"near pairs only": ~far, "far pairs only": far, "error under 0.05": D["err"] < .05, "RUWE under 1.1": r < 1.1, "heavy half": D["M"] > np.median(D["M"][pull < 1]), "light half": D["M"] <= np.median(D["M"][pull < 1]), "close pairs over 1 kAU only": D["s"] > 1, "without the middle (1 to 6 a0)": (pull < 1) | (pull > 6), "separation under 15 kAU": D["s"] < 15}
    for t, q in rows.items(): go(t, use=q)
    go("no slope with mass", free_m=False); go("one hidden share at every separation", free_c=False)
    # how good is the fit, and what do the strong pairs say
    G = {}; fits = [fit(D, y, u, B, h, NL, t, full=True) for h, t in ((Hp, tp), (Hs, ts))]
    for nm, (p, e, (c0, ec, nt), q, z, sd) in zip(("published", "slow"), fits):
        z = z / z.std(); b = np.digitize(pull[q], EDGE) - 1; g = D["grp"][q]; X = [(int(h), int(i), int(((g == h) & (b == i)).sum()), float(z[(g == h) & (b == i)].mean() * np.sqrt(((g == h) & (b == i)).sum()))) for h in np.unique(g) for i in range(7) if ((g == h) & (b == i)).sum() > 30]; free = 2 + 2 * len(np.unique(g)); c2 = sum(x[3] ** 2 for x in X); dof = max(1, len(X) - free)
        st = pull[q] > 6; er = D["err"][q]; lo, hi = np.quantile(er[st], [1 / 3, 2 / 3]); a, h_ = z[st & (er < lo)], z[st & (er > hi)]; ng = len(np.unique(g)); T = np.maximum(mix(tp if nm == "published" else ts, p[0]), 0); A = p[3:3 + ng][np.searchsorted(np.unique(D["grp"]), D["grp"])]; uu = u / np.sqrt(A); f = p[3 + ng:][np.searchsorted(np.unique(D["grp"]), D["grp"])]
        ex = [float(np.sum((f * T * np.exp(np.clip(p[2], -1.5, 1.5) * np.log(D["s"] / 2)))[(D["grp"] == h) & np.isfinite(u)])) for h in np.unique(D["grp"])]; ob = [int(((uu >= UL) & (uu < UT) & (D["grp"] == h)).sum()) for h in np.unique(D["grp"])]
        G[nm] = dict(bins=X, chi2=float(c2), dof=dof, prob=float(chi2.sf(c2, dof)), strong_large_minus_small_error=float((h_.mean() - a.mean()) / np.sqrt(1 / len(a) + 1 / len(h_))), trend=[float(c0), float(ec)], tail_seen=ob, tail_expected=ex)
    y0 = pull < 1; out["_"] = dict(name=name, foot=foot, pairs=int(np.isfinite(y).sum()), weak=int(y0.sum()), gates=G, level_weak=float(np.nanmean(y[y0 & (u < UC)])), level_strong=float(np.nanmean(y[(pull > 6) & (u < UC)]))); return out


def errors(R, C):
    """statistical error from the made-up skies C (scatter, mean of both truths) and the systematic pieces"""
    b = lambda k: R[k]["beta"]; s = dict(kind=abs(R["main"]["pub"] - R["main"]["slow"]) / 2, sizes=abs(b("sizes steep") - b("sizes flat")) / 2, errors=abs(b("errors squared times 1.68") - b("errors squared times 1.00")) / 2, cut=abs(b("cut at 1.5") - b("cut at 2.0")) / 2, shapes=float(np.ptp([b("main"), b("shapes published"), b("shapes round"), b("shapes long")])) / 2, known=C["bias"], floor=.05); return dict(stat=C["scatter"], **s, total=float(np.sqrt(C["scatter"] ** 2 + sum(x * x for x in s.values()))))


def known(name, foot):
    """scatter and bias of the made-up skies of the main case, both kinds of hidden star's H averaged as in the reading"""
    N_, L_ = [], []
    for f in sorted(OUT.glob("known_%s_%s_main_*.npz" % (name, foot))): z = np.load(f); N_.append(z["N"][:, 0]); L_.append(z["L"][:, 0])
    n, l = np.concatenate(N_), np.concatenate(L_); return dict(scatter=float(np.sqrt(.5 * (n.var(ddof=1) + l.var(ddof=1)))), bias=float(max(abs(n.mean()), abs(l.mean() - 1))), n=len(n))


def side(b, t):
    """distance from Newton and from the law, per footing in a dict; WBM1's words"""
    zN, zL = {f: b[f] / t[f] for f in b}, {f: (b[f] - 1) / t[f] for f in b}
    for need, w in ((3, "FAVOURS "), (2, "LEANS ")):
        if all(abs(zN[f]) < 2 and zL[f] <= -need for f in b): return w + ("NEWTON")
        if all(abs(zL[f]) < 2 and zN[f] >= need for f in b): return w + ("THE BOOST" if need == 3 else "TO THE BOOST")
    return "CANNOT TELL"


if __name__ == "__main__":
    if sys.argv[1] in ("read", "dry"):
        name, foot = sys.argv[2:4]; D = sample(name)
        if sys.argv[1] == "read":
            f = HERE / "FROZEN_CRITERIA.md"; assert f.exists() and subprocess.run(["git", "-C", str(HERE), "log", "--oneline", "-1", "--", "FROZEN_CRITERIA.md"], capture_output=True, text=True).stdout.strip() and not subprocess.run(["git", "-C", str(HERE), "status", "--porcelain", "--", "FROZEN_CRITERIA.md"], capture_output=True, text=True).stdout.strip(), "rules not committed"
            v = motions(name); tag = "read"
        else: tr, sd = float(sys.argv[4]), int(sys.argv[5]); v = sky(D, foot, tr, np.random.default_rng([18, 99, sd])); tag = "dry%g_%d" % (tr, sd)
        R = reading(name, foot, D, v); (OUT if tag != "read" else HERE).joinpath("wbm18_%s_%s_%s.json" % (tag, name, foot)).write_text(json.dumps(R, indent=1)); m = R["main"]; print(tag, name, foot, "beta %.3f (published kicks %.3f, slow ones %.3f), stated %.3f" % (m["beta"], m["pub"], m["slow"], m["stated"]), "p", m["p"])
    if sys.argv[1] == "mass":                                             # mass scale of the old pairs, for WBM19
        o = {f: float(np.mean([p[3:3 + (len(p) - 3) // 2] for p in json.loads((HERE / ("wbm18_read_old_%s.json" % f)).read_text())["main"]["p"]])) for f in FEET}; (HERE / "mass_scale.json").write_text(json.dumps(o)); print("mass scale of the old pairs", o)
    if sys.argv[1] == "word":
        tag = sys.argv[2] if len(sys.argv) > 2 else "read"; base = HERE if tag == "read" else OUT; ALL = {}
        for name in ("old", "solved", "new"):
            F = {f: base / ("wbm18_%s_%s_%s.json" % (tag, name, f)) for f in FEET}
            if not all(x.exists() for x in F.values()): continue
            R = {f: json.loads(F[f].read_text()) for f in FEET}; E = {f: errors(R[f], known(name, f)) for f in FEET}; t = {f: E[f]["total"] for f in FEET}; w = side({f: R[f]["main"]["beta"] for f in FEET}, t); print("\n== %s" % NAMES[name]); bad = []
            for f in FEET:
                m = R[f]["main"]; e = E[f]; print("%-3s share of the boost %.2f +- %.2f: %.1f errors from Newton, %.1f from the law | pieces" % (f, m["beta"], e["total"], m["beta"] / e["total"], (m["beta"] - 1) / e["total"]), {k: round(v, 3) for k, v in e.items()})
                for k, g in R[f]["_"]["gates"].items():
                    print("    %-9s fit chi2 %.1f for %d (prob %.3f); strong pairs, large less small errors %.1f; hidden share's trend %.2f +- %.2f; tail seen %s expected %s" % (k, g["chi2"], g["dof"], g["prob"], g["strong_large_minus_small_error"], *g["trend"], g["tail_seen"], np.round(g["tail_expected"], 1)), "A, f", np.round(m["p"][0 if k == "published" else 1][1:], 2))
                pr = max(g["prob"] for g in R[f]["_"]["gates"].values()); se = min(abs(g["strong_large_minus_small_error"]) for g in R[f]["_"]["gates"].values()); nf = (R[f]["near pairs only"]["beta"] - R[f]["far pairs only"]["beta"]) / np.hypot(R[f]["near pairs only"]["stated"], R[f]["far pairs only"]["stated"])
                for nm, x in (("G1 known answers", e["known"] < .12), ("G2 the fit describes the pairs", pr > .003), ("G3 strong pairs do not care about their errors", se < 2.5), ("G4 near and far agree", abs(nf) < 2.5)): print("    %-46s %s" % (nm, "pass" if x else "FAIL")); bad += [] if x else [nm]
                print("    near less far: %.1f errors" % nf)
            rows = [(k, side({f: R[f][k]["beta"] for f in FEET}, t)) for k in R["can"] if k not in ("main", "_")]; rows += [("published kicks only", side({f: R[f]["main"]["pub"] for f in FEET}, t)), ("slow kicks only", side({f: R[f]["main"]["slow"] for f in FEET}, t))]
            for k, x in rows: print("    %-40s %s  %s" % (k, x, "" if k.endswith("only") and "kicks" in k else " / ".join("%.2f" % R[f][k]["beta"] for f in FEET)))
            other = [k for k, x in rows if x != w and "2.71" not in k]; final = "CANNOT TELL (gates: %s)" % ", ".join(sorted(set(bad))) if bad else w + (", FRAGILE" if other else ""); print("WORD by distance: %s; with the gates: %s; rows that say otherwise: %s" % (w, final, other)); ALL[name] = (R, E, final)
        if len(ALL) > 1:
            print("\n== together (independent errors of each set, the systematic pieces shared)")
            jb, jt = {}, {}
            for f in FEET: sy = np.mean([np.sqrt(E[f]["total"] ** 2 - E[f]["stat"] ** 2) for _, E, _ in ALL.values()]); wt = np.array([E[f]["stat"] ** -2 for _, E, _ in ALL.values()]); b = np.array([R[f]["main"]["beta"] for R, _, _ in ALL.values()]); jb[f] = float((wt * b).sum() / wt.sum()); jt[f] = float(np.hypot(wt.sum() ** -.5, sy)); print("%-3s %.2f +- %.2f; sets apart: chi2 %.1f for %d" % (f, jb[f], jt[f], (wt * (b - jb[f]) ** 2).sum(), len(b) - 1))
            print("by distance:", side(jb, jt))
