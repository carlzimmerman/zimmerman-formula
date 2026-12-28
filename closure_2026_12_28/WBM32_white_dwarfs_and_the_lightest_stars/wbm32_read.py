"""WBM32 part 2: Newton or the law, from pairs never used before (part 1 is wbm32_fast.py).
argv: known FOOT            made-up skies with known answers (made by wbm32_lib.py skies)
      dry FOOT TRUTH SKY    a whole rehearsal on one made-up sky
      read                  the real motions; refuses unless FROZEN_CRITERIA.md is committed and unchanged
      word [dry TRUTH SKY]  errors, checks and the word of part 2
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm32_lib import *
import subprocess
from scipy.stats import chi2, poisson as Po
MIX = ("few", "many", "short", "long", "heavy", "light", "loose", "firm", "record"); PIECES = dict(tight=("few", "many"), orbits=("short", "long"), ratios=("heavy", "light"), stability=("loose", "firm")); EDGE = np.array([0, .4, 1, 2.5, 6, 20, 1e9])
D2 = [sample(0), sample(1)]; ST = [np.load(BASE / ("g%d" % g) / "static.npz") for g in (0, 1)]; n0 = len(D2[0]["s"]); cat = lambda f: np.concatenate([f(g) for g in (0, 1)], -1)
J = {k: cat(lambda g: D2[g][k]) for k in ("M", "s", "d", "gN", "err", "r", "Gh", "grp")}; ZK = np.concatenate([kindsZ(D) for D in D2]); CL = (np.digitize(J["r"], (0, 1.02, 1.05, 1.10)) - 1) * 3 + np.digitize(J["d"], (180, 300)); WW = np.concatenate([D["wd"].all(1) for D in D2])


def stat(foot, sh="measured", sz="main"): return cat(lambda g: ST[g]["B|%s|%s|%s" % (foot, sh, sz)]), cat(lambda g: ST[g]["L|%s|%s|%s" % (foot, sh, sz)])


def tab(var, foot, seed=1):
    Z = [[np.load(BASE / ("g%d" % g) / ("kick_%s_%s%d_%d.npz" % (var, foot, tr, seed if g == 0 else 1))) for tr in (0, 1)] for g in (0, 1)]; T = {k: cat(lambda g: np.array([z[k] for z in Z[g]])) for k in ("h", "st", "t", "F")}
    if seed == 1: T["F"] = np.where(WW, 1e-6, T["F"])                      # two white dwarfs hide none
    return T


class _K:                                                                    # what y_of asks of the counts
    def __init__(self, g): self.k = lambda s: ST[g]["ks"]; self.C = lambda s: ST[g]["Cs"]
def yu(v, k2=1.17): q = [y_of(D2[g], v[g], _K(g), k2) for g in (0, 1)]; return [np.concatenate(x) for x in zip(*q)]


def fit32(y, u, B, T, NL, use=None, uc=UC, beta=None, slope=.15, zk=1., za=0., sigf=.35, full=False):
    """WBM21's fit: mean y = A_g (1 + m_g ln(M/1.4)) L (1 + beta B) + hidden stars, odds = census x exp(a_g + Z z); fast pairs counted by group, sign and distance.
    Told from outside: z as A1 found it (errors times zk; za = 1 drops it), a_g = -0.95 +- 0.6, m_g = 0 +- slope, run with separation 0 +- 0.08. p = beta, c, m (2), A (2), a (2), z (6), common error of the count (2)"""
    j = UCS.index(uc); lm, ls = np.log(J["M"] / 1.4), np.log(J["s"] / 2); o = np.isfinite(y) & np.isfinite(u); o = o if use is None else o & use; g1 = np.eye(2)[J["grp"]]; X = np.c_[g1, ZK * (za == 0)]; key = J["grp"] * 100 + CL; KN, kk = np.unique(key, return_inverse=True); nq = len(KN); kg = KN // 100
    pr = np.r_[0., 0., 0., 0., 1., 1., A_ALL, A_ALL, Z1, 0., 0.]; S0 = np.r_[np.inf, .08, slope, slope, np.inf, np.inf, A_ERR, A_ERR, E1 * zk, sigf, sigf]; p = pr.copy(); p[0] = .4 if beta is None else beta; on = np.ones(16, bool); on[0] = beta is None; on[8:14] = za == 0; ing = np.array([(J["grp"][o] == g).any() for g in (0, 1)]); on[[2, 3]] &= ing & (slope > 0); on[[4, 5]] &= ing; on[[6, 7]] &= ing; on[[14, 15]] &= ing; S0 = np.where(S0 > 0, S0, 1.)
    for it in range(18):
        A, m, F = np.clip(p[4:6], .6, 1.7)[J["grp"]], p[2:4][J["grp"]], np.clip(np.clip(mix(T["F"], p[0]), 1e-6, .9) * np.exp(np.clip(p[1], -.6, .6) * ls), 0, .95); phi = np.exp(np.clip(X @ p[6:14], -5, 4)); S_ = phi * F / (1 - F + phi * F); dS = S_ * (1 - S_); dc = dS * ls / (1 - F)
        q = o & (u < uc * np.sqrt(A)); lam = A[q] * (1 + m[q] * lm[q]); base = NL[q] * (1 + p[0] * B[q]); st = np.clip(mix(T["st"][:, j], p[0]), .3, 1)[q]; dn = 1 - S_[q] * (1 - st); hs = mix(T["h"][:, j], p[0])[q] * st; hh = hs * S_[q] / dn; dh = hs / dn ** 2; sd = np.sqrt((lam * base) ** 2 * .95 + 1.6 * np.abs(hh) + 6 * J["err"][q] ** 2 * lam + 1e-6)
        Jc = np.concatenate([np.stack([lam * NL[q] * B[q], dh * dc[q]], 1), g1[q] * (A[q] * lm[q] * base)[:, None], g1[q] * ((1 + m[q] * lm[q]) * base)[:, None], X[q] * (dh * dS[q])[:, None], np.zeros((q.sum(), 2))], 1); r = y[q] - lam * base - hh; w = Jc / sd[:, None]; K = w.T @ w; g = w.T @ (r / sd)
        x = u / np.sqrt(A); t = o & (x >= UL) & (x < UT); tt = np.maximum(mix(T["t"], p[0]), 1e-9) * o; add = lambda w: np.bincount(kk[o], w[o], nq); n = add(t * 1.); eh = np.exp(p[14:16])[kg]; mu = add(tt * S_) * eh + 1e-9; H = np.zeros((nq, 16)); H[:, 1] = add(tt * dc) * eh
        for l in range(8): H[:, 6 + l] = add(tt * dS * X[:, l]) * eh
        H[:, 14:16] = np.eye(2)[kg] * mu[:, None]; K += (H / mu[:, None]).T @ H; g += H.T @ ((n - mu) / mu); K[np.diag_indices(16)] += S0 ** -2; g += np.where(np.isfinite(S0), (pr - p) * S0 ** -2, 0); C = np.linalg.pinv(K[np.ix_(on, on)]); d = np.zeros(16); d[on] = C @ g[on]; p = p + (np.clip(d, -.7, .7) if it < 8 else d)
    e = np.zeros(16); e[on] = np.sqrt(np.diag(C)); return (p, e, dict(seen=n, told=mu, keys=KN, S=S_), q, r / sd) if full else (p, e)


def rows(v, foot):
    y, u = yu(v); B, NL = stat(foot); T = tab("main", foot); R = {}; pull = J["gN"] / W.A0[foot]; W_ = J["grp"] == 0; med = np.median(J["M"][pull < 1])
    def go(tag, y=y, B=B, NL=NL, T=T, **kw): p, e = fit32(y, u, B, T, NL, **kw); R[tag] = dict(beta=float(p[0]), stated=float(e[0]), p=np.round(p, 4).tolist(), e=np.round(e, 4).tolist())
    go("main")
    for x in MIX: go("hidden stars " + x, T=tab(x, foot))
    for x in ("published", "round", "long"): b, l = stat(foot, x); go("shapes " + x, B=b, NL=l)
    for x in ("steep", "flat", "ordinary"): b, l = stat(foot, "measured", x); go("sizes " + x, B=b, NL=l)
    for k in (1., 1.68, 2.71): go("errors squared times %.2f" % k, y=yu(v, k)[0])
    for uc in (1.5, 2.0): go("cut at %.1f" % uc, uc=uc)
    go("one factor a group", za=1.); go("signs held loosely", zk=4.); go("no slope with mass", slope=0.); go("white dwarfs hide stars too", T=tab("main", foot, 2)) if foot == "can" else R.__setitem__("white dwarfs hide stars too", None)
    for t, q in {"white-dwarf pairs only": W_, "very light pairs only": ~W_, "error under 0.10": J["err"] < .10, "RUWE under 1.05": J["r"] < 1.05, "RUWE under 1.02": J["r"] < 1.02, "nearer than 150 pc": J["d"] < 150, "farther than 150 pc": J["d"] >= 150, "heavy half": J["M"] > med, "light half": J["M"] <= med, "without the middle (1 to 6 a0)": (pull < 1) | (pull > 6), "separation under 15 kAU": J["s"] < 15, "close pairs over 1 kAU only": J["s"] > 1}.items(): go(t, use=q)
    p, e, inf, q, z = fit32(y, u, B, T, NL, full=True); z = z / z.std(); b = np.digitize(pull[q], EDGE) - 1; h = J["grp"][q]; X = [(int(g), i, int(k.sum()), round(float(z[k].mean() * np.sqrt(k.sum())), 2)) for g in (0, 1) for i in range(6) for k in [(h == g) & (b == i)] if k.sum() > 15]; c2 = sum(x[3] ** 2 for x in X); dof = max(1, len(X) - 5); st = pull[q] > 6; f = lambda k: float(z[k].mean() * np.sqrt(k.sum())); er = J["err"][q]; lo, hi = np.quantile(er[st], [1 / 3, 2 / 3]); a, c = z[st & (er < lo)], z[st & (er > hi)]; th = {}
    for nm, x in (("RUWE", J["r"]), ("brightness", J["Gh"]), ("distance", J["d"]), ("mass", J["M"])): k = np.quantile(x[q][st], [0, 1 / 3, 2 / 3, 1]); th[nm] = [round(f(st & (x[q] >= k[i]) & (x[q] <= k[i + 1])), 2) for i in range(3)]
    R["_"] = dict(pairs=int(q.sum()), weak=int((q & (pull < 1)).sum()), bins=X, chi2=float(c2), dof=dof, prob=float(chi2.sf(c2, dof)), g3=float((c.mean() - a.mean()) / np.sqrt(1 / len(a) + 1 / len(c))), thirds=th, seen=inf["seen"].tolist(), told=np.round(inf["told"], 1).tolist(), hidden={nm: round(float(inf["S"][k].mean()), 3) for nm, k in (("W", W_), ("L", ~W_), ("W weak", W_ & (pull < 1)), ("L weak", ~W_ & (pull < 1)))}); return R


def skies(foot, tr, s0s=(0, 20, 40), sd=1):
    A = [np.concatenate([np.load(BASE / ("g%d" % g) / ("skies_%s_%g_main_%d_%d.npz" % (foot, tr, sd if g == 0 else 1, s)))["v"] for s in s0s]) for g in (0, 1)]; return [[A[0][i].astype(float), A[1][i].astype(float)] for i in range(len(A[0]))]


def committed(): g = lambda *a: subprocess.run(["git", "-C", str(HERE), *a, "--", "FROZEN_CRITERIA.md"], capture_output=True, text=True).stdout.strip(); return (HERE / "FROZEN_CRITERIA.md").exists() and bool(g("log", "--oneline", "-1")) and not g("status", "--porcelain")


def known(foot):
    B, NL = stat(foot); T = tab("main", foot); o = {}
    for tr in (0, 1): Q = np.array([np.r_[fit32(*yu(v), B, T, NL)] for v in skies(foot, tr)]); o[str(tr)] = Q; print("%-3s truth %d, %d skies: beta %.3f +- %.3f, scatter %.3f, stated %.3f | c %.2f m" % (foot, tr, len(Q), Q[:, 0].mean(), Q[:, 0].std(ddof=1) / len(Q) ** .5, Q[:, 0].std(ddof=1), Q[:, 16].mean(), Q[:, 1].mean()), Q[:, 2:4].mean(0).round(3), "A", Q[:, 4:6].mean(0).round(3), "a", Q[:, 6:8].mean(0).round(2), flush=True)
    np.savez(BASE / ("known_%s.npz" % foot), **o)


def side(b, t, cap):
    zN, zL = {f: b[f] / t[f] for f in b}, {f: (b[f] - 1) / t[f] for f in b}
    for need, w in ((3, "FAVOURS "), (2, "LEANS ")):
        w = "LEANS " if cap else w
        if all(abs(zN[f]) < 2 and zL[f] <= -need for f in b): return w + "NEWTON"
        if all(abs(zL[f]) < 2 and zN[f] >= need for f in b): return w + ("THE BOOST" if w == "FAVOURS " else "TO THE BOOST")
    return "CANNOT TELL"


def errors(R, foot):
    b = lambda k: R[k]["beta"]; h = lambda x, y: abs(b(x) - b(y)) / 2; Q = np.load(BASE / ("known_%s.npz" % foot)); n, l = Q["0"][:, 0], Q["1"][:, 0]; s = {k: h("hidden stars " + x, "hidden stars " + y) for k, (x, y) in PIECES.items()}
    s.update(signs=float(np.ptp([b("main"), b("one factor a group"), b("signs held loosely")])) / 2, sizes=h("sizes steep", "sizes flat"), errors=h("errors squared times 1.68", "errors squared times 1.00"), cut=h("cut at 1.5", "cut at 2.0"), shapes=float(np.ptp([b("main")] + [b("shapes " + x) for x in ("published", "round", "long")])) / 2, known=max(abs(n.mean()), abs(l.mean() - 1)), floor=.05); st = max(np.sqrt(.5 * (n.var(ddof=1) + l.var(ddof=1))), R["main"]["stated"]); return dict(stat=float(st), **s, total=float(np.sqrt(st ** 2 + sum(x * x for x in s.values()))))


def word(tag):
    R = {f: json.loads((BASE / ("%s_%s.json" % (tag, f)) if tag != "read" else HERE / ("wbm32_read_%s.json" % f)).read_text()) for f in FEET}; E = {f: errors(R[f], f) for f in FEET}; t = {f: E[f]["total"] for f in FEET}; b = {f: R[f]["main"]["beta"] for f in FEET}; cap = max(t.values()) > 1 / 3.5; w = side(b, t, cap); bad = []
    for f in FEET:
        r, g, e = R[f], R[f]["_"], E[f]; q = lambda k: (r[k]["beta"], r[k]["stated"]); dif = lambda x, y: (q(x)[0] - q(y)[0]) / np.hypot(q(x)[1], q(y)[1]); print("%-3s %d pairs, %d under a0: share of the boost %.2f +- %.2f: %.1f errors from Newton, %.1f from the law; the two lie %.1f apart | pieces" % (f, g["pairs"], g["weak"], b[f], t[f], b[f] / t[f], (b[f] - 1) / t[f], 1 / t[f]), {k: round(v, 3) for k, v in e.items()}); p = r["main"]["p"]; print("    white dwarfs / very light: mass scale %.3f / %.3f, slope with mass %.2f / %.2f, log odds over the census %.2f / %.2f | share with a hidden star" % (*p[4:6], *p[2:4], *p[6:8]), g["hidden"], "| fast pairs seen %d, told %.0f" % (sum(g["seen"]), sum(g["told"]))); print("    residuals (group, bin of pull, pairs, errors):", g["bins"], "| strong pairs by thirds:", g["thirds"]); th = max(abs(x) for y in g["thirds"].values() for x in y)
        for nm, ok, tx in (("G1 known answers", e["known"] < .15, "%.3f" % e["known"]), ("G2 the fit describes the pairs", g["prob"] > .003, "chi2 %.1f for %d" % (g["chi2"], g["dof"])), ("G3 strong pairs do not care about their errors", abs(g["g3"]) < 2.5, "%.1f errors" % g["g3"]), ("G4 near and far agree", abs(dif("nearer than 150 pc", "farther than 150 pc")) < 2.5, "%.1f errors" % dif("nearer than 150 pc", "farther than 150 pc")), ("G5 the two groups agree", abs(dif("white-dwarf pairs only", "very light pairs only")) < 2.5, "%.1f errors" % dif("white-dwarf pairs only", "very light pairs only")), ("G6 strong pairs alike by sign, light, distance, mass", th < 3, "largest %.1f errors" % th), ("G7 mass scales within 0.75 to 1.3", all(.75 < x < 1.3 for x in p[4:6]), "%.2f, %.2f" % tuple(p[4:6]))): print("    %-54s %-4s %s" % (nm, "pass" if ok else "FAIL", tx)); bad += [] if ok else [nm]
    SUB = [k for k in R["can"] if k in ("white-dwarf pairs only", "very light pairs only", "error under 0.10", "RUWE under 1.05", "RUWE under 1.02", "nearer than 150 pc", "farther than 150 pc", "heavy half", "light half", "without the middle (1 to 6 a0)", "separation under 15 kAU", "close pairs over 1 kAU only")]; other = []
    for k in R["can"]:
        if k in ("main", "_"): continue
        if R["alt"][k] is None: print("    %-34s canonical only: %.2f" % (k, R["can"][k]["beta"])); continue
        tt = {f: float(np.hypot(t[f], np.sqrt(max(R[f][k]["stated"] ** 2 - R[f]["main"]["stated"] ** 2, 0)))) if k in SUB else t[f] for f in FEET}; x = side({f: R[f][k]["beta"] for f in FEET}, tt, cap); wild = any(not .6 < z < 1.6 for f in FEET for z in R[f][k]["p"][4:6]); print("    %-34s %-16s %s%s" % (k, x, " / ".join("%.2f +- %.2f" % (R[f][k]["beta"], R[f][k]["stated"]) for f in FEET), "  impossible mass scale, no vote" if wild else "")); other += [k] if x != w and not wild and "2.71" not in k else []
    print("WORD of part 2 by distance: %s%s; with the checks: %s; rows that say otherwise: %s" % (w, " (capped at LEANS)" if cap else "", "CANNOT TELL (%s)" % ", ".join(sorted(set(bad))) if bad else w + (", FRAGILE" if other and w != "CANNOT TELL" else ""), other))


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "known": known(a[1])
    if a[0] == "dry": v = skies(a[1], int(a[2]))[int(a[3])]; (BASE / ("dry%s-%s_%s.json" % (a[2], a[3], a[1]))).write_text(json.dumps(rows(v, a[1])))
    if a[0] == "word": word(a[1] if len(a) > 1 else "read")
    if a[0] == "read":
        assert committed(), "rules not committed"; v = [motion(0), motion(1)]
        for f in FEET: (HERE / ("wbm32_read_%s.json" % f)).write_text(json.dumps(rows(v, f), indent=1))
