"""WBM33: Newton or the law, from the widest pairs. MAIN: how speeds and directions of motion are spread over 33 cells. SUM: WBM18's sum, which knows no orbit shapes, with the number of pairs over 1.7 times circular telling the hidden stars.
Told from outside: stretch of the orbits alpha 1.0 +- 0.35 (0 even, 1 thermal); odds of a hidden star = census x exp(a + z signs), a = -0.95 +- 0.6 and z as WBM21 A1 found them; strangers 1 +- 2 pairs, not under 0; in SUM the mass scale 1 +- 0.03, its run with mass 0 +- 0.15.
argv: known FOOT TRUTH | bias FOOT TRUTH | dry TRUTH SKY | read | word [dry TRUTH SKY]
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm33_lib import *
import json, subprocess; from scipy.stats import chi2
D = sample(); N_ = len(D["s"]); Z_ = kindsZ(D); LM = np.log(D["M"] / 1.4); NU = len(EDGE) - 1; NC = NU * NA; JU = {1.5: 0, 1.7: 1, 1.9: 2}; MIX = ("few", "many", "short", "long", "heavy", "light", "loose", "firm", "record"); SZ = ("steep", "flat", "short", "far")
PRI = np.r_[0., A_ALL, 1., 1., 0., 1., Z1]; SIG = np.r_[np.inf, A_ERR, 2., .03, .15, .35, E1]; NP = 12     # beta, a, strangers, mass scale, its run, alpha, signs (6)
_t = {}
def tab(foot, var="main", size="main"):
    """tables at three stretches; a variant is made at alpha 1 and moves the other two alike"""
    if foot not in _t: _t[foot] = {a: parts("main", foot, "a%d" % round(10 * a)) for a in ALPHA}
    m = _t[foot]; v = m[1.] if var == size == "main" else parts(var, foot, "a10", size); return dict(F=v["F"], H=np.stack([m[a]["H"] + v["H"] - m[1.]["H"] for a in ALPHA]), Y=np.stack([m[a]["Y"] + v["Y"] - m[1.]["Y"] for a in ALPHA]))


def model(p, T, uc=1.7):
    """for each pair: chance of each cell among those kept, and mean sum under uc"""
    x = (np.clip(p[5], -.2, 2.2) - .4) / .6; g = np.array([1 - x, x, 0]) if x < 1 else np.array([0, 2 - x, x - 1]); H_, Y_ = np.maximum(np.tensordot(g, T["H"], 1), 1e-7), np.tensordot(g, T["Y"], 1); F = np.clip(T["F"], 1e-6, .95); o = F / (1 - F) * np.exp(np.clip(p[1] + Z_ @ p[6:12], -6, 4)); h = o / (1 + o); c = max(p[2], 0) / N_; b = p[0]; w = np.stack([(1 - h) * (1 - b), (1 - h) * b, h * (1 - b), h * b])
    st = H_[4]; s0 = st.sum(1).mean(); H = np.maximum(np.einsum("ci,cik->ik", w, H_[:4]) * (1 - c) + c * st / s0, 1e-8); j = JU[uc]; lo = H[:, :int(np.searchsorted(EDGE, uc)) * NA].sum(1); Y = p[3] * (1 + p[4] * LM) * (np.einsum("ci,ci->i", w, Y_[:4, :, j]) * (1 - c) + c * Y_[4, :, j] / s0) / lo; return H / H.sum(1)[:, None], Y, h * H_[2].sum(1) / np.maximum(H_[0].sum(1), .1)


def fit(d, T, read="main", uc=1.7, use=None, fix={}, zk=1., full=False, sal=.35, sa=A_ERR):
    y, u, wa = d; q = np.isfinite(y) & (u < EDGE[-1]); q = q if use is None else q & use; k_ = np.clip(np.digitize(u, EDGE) - 1, 0, NU - 1); cell = k_ * NA + wa; S = SIG.copy(); S[6:] *= zk; S[5] = sal; S[1] = sa; p = PRI.copy(); p[0] = .4; on = np.ones(NP, bool); on[[3, 4] if read == "main" else [5]] = False
    for k, v in fix.items(): p[k] = v; on[k] = False
    pr = np.isfinite(S) & on; iq = np.flatnonzero(q); lo = np.flatnonzero(q & (u < uc)); nlo = int(np.searchsorted(EDGE, uc)); cl = np.digitize(D["r"], (0, 1.02, 1.05, 1.10)) - 1; grp = [(np.flatnonzero(q & (cl == g)), slice(a * NA, b * NA)) for g in range(3) for a, b in ((nlo, nlo + 1), (nlo + 1, NU))]; cnt = np.array([np.isin(cell[i], np.arange(NC)[s]).sum() for i, s in grp])
    def parts_(p): B_, Y, h = model(p, T, uc); return (np.log(B_[iq, cell[iq]]) if read == "main" else np.concatenate([Y[lo], [B_[i][:, s].sum() + 1e-6 for i, s in grp]])), B_, Y, h
    for it in range(25):
        f0, B_, Y, h = parts_(p); J = np.zeros((len(f0), NP))
        for k in np.flatnonzero(on): e = np.zeros(NP); e[k] = .02; J[:, k] = (parts_(p + e)[0] - parts_(p - e)[0]) / .04
        if read == "main": g, K = J.sum(0), J.T @ J
        else: V_ = np.r_[1.2 * Y[lo] ** 2 + 6 * D["err"][lo] ** 2, f0[len(lo):]]; r = np.r_[y[lo], cnt] - f0; g, K = J.T @ (r / V_), (J / V_[:, None]).T @ J
        g[pr] -= (p[pr] - PRI[pr]) / S[pr] ** 2; K[pr, pr] += S[pr] ** -2; C = np.linalg.pinv(K[np.ix_(on, on)]); s = np.zeros(NP); s[on] = np.clip(C @ g[on], -.4, .4) * (1 if it < 12 else .6); p = p + s; p[0], p[2], p[5] = np.clip(p[0], -2, 3), max(p[2], 0), np.clip(p[5], -.2, 2.2)
        if abs(s[0]) < 2e-3 and np.abs(s).max() < .02: break
    e = np.zeros(NP); e[on] = np.sqrt(np.diag(C)); return (p, e, B_, cell, iq, h) if full else (p, e)


def sky(foot, truth, seed, a=A_ALL, z=Z1, ns=1., var="main", shape="a10", size="main", k2=K2, mass=1.):
    """a made-up list of motions; pairs the finder refuses are drawn anew"""
    rng = np.random.default_rng([33, 77, seed, int(truth * 10)]); T = tab(foot)["F"]; pop = _t.setdefault(("pop", var), None) or W20.Pop(D, "x", var, 1); _t[("pop", var)] = pop; F = np.clip(pop.F, 1e-6, .95); o = F / (1 - F) * np.exp(a + Z_ @ z); ph = o / (1 + o); out = np.full((N_, 2), np.nan); todo = np.arange(N_)
    for _ in range(80):
        if not len(todo): break
        m = len(todo); ch = rng.random(m) < ns / N_ / .467; hd = ~ch & (rng.random(m) < ph[todo]); lw = rng.random(m) < truth; ok = np.zeros(m, bool)
        for g, comp in ((ch, "c"), (~ch & ~hd & ~lw, "newton"), (~ch & ~hd & lw, foot), (hd & ~lw, ("newton", "h")), (hd & lw, (foot, "h"))):
            g = np.flatnonzero(g)
            if len(g): v, k = moved(D, todo[g], foot, comp, rng, pop, shape, size, k2); out[todo[g][k]] = v[k] * (1 if comp == "c" else np.sqrt(mass)); ok[g[k]] = True
        todo = todo[~ok]
    return out


def rows(v, foot):
    kc = kC(); d = y_of(D, v, kc); T = tab(foot); R = {}; near = D["d"] < np.median(D["d"]); cal = D["r"] < 1.05; med = np.median(D["M"])
    def go(tag, d=d, T=T, **kw): p, e = fit(d, T, **kw); R[tag] = dict(beta=float(p[0]), stated=float(e[0]), p=np.round(p, 3).tolist(), e=np.round(e, 3).tolist())
    go("main"); go("the sum, no orbit shapes", read="sum")
    for x in MIX: go("hidden stars " + x, T=tab(foot, x))
    for x in SZ: go("sizes " + x, T=tab(foot, "main", x))
    for x, n in (("k100", "1.00"), ("k134", "1.34")): go("errors squared times " + n, T=tab(foot, x))
    for x in (.94, 1.06): go("masses times %.2f" % x, d=(d[0], d[1] / np.sqrt(x), d[2]))
    go("orbits as measured before (0.84)", fix={5: .84}); go("orbits as published (1.17)", fix={5: 1.17}); go("orbit shapes free", sal=3.); go("one factor for all signs", fix={i: 0. for i in range(6, 12)}); go("signs held loosely", zk=3.); go("number of hidden stars free", sa=3.); go("no strangers", fix={2: 0.}); go("ten strangers", fix={2: 10.})
    for t, q in {"nearer half": near, "farther half": ~near, "RUWE under 1.05": cal, "RUWE 1.05 to 1.10": ~cal, "heavy half": D["M"] > med, "light half": D["M"] <= med, "error under 0.08": D["err"] < .08, "under 40 kAU": D["s"] < 40, "over 40 kAU": D["s"] >= 40}.items(): go(t, use=q)
    p, e, B_, cell, iq, h = fit(d, T, full=True); n = np.bincount(cell[iq], minlength=NC).astype(float); m = B_[iq].sum(0); keep = m >= 5; n2, m2 = np.r_[n[keep], n[~keep].sum()], np.r_[m[keep], m[~keep].sum()]; x2 = float(((n2 - m2) ** 2 / m2).sum()); dof = int(keep.sum() + 1 - 5)
    R["_"] = dict(pairs=len(iq), chi2=x2, dof=dof, prob=float(chi2.sf(x2, dof)), seen=n.reshape(NU, NA).sum(1).astype(int).tolist(), told=np.round(m.reshape(NU, NA).sum(1), 1).tolist(), seen_dir=n.reshape(NU, NA).sum(0).astype(int).tolist(), told_dir=np.round(m.reshape(NU, NA).sum(0), 1).tolist(), hidden=float(h[iq].mean())); return R


def known(foot, tr, n=50):
    T = tab(foot); kc = kC(); Q = np.array([np.r_[fit(d, T)[0], fit(d, T)[1], fit(d, T, "sum")[0], fit(d, T, "sum")[1]] for i in range(n) for d in [y_of(D, sky(foot, tr, i), kc)]]); np.save(OUT / ("known_%s_%d.npy" % (foot, tr)), Q); q = Q[:, [0, 24]]; print("%s truth %d, %d skies: MAIN %.3f, scatter %.3f, stated %.3f | SUM %.3f, scatter %.3f, stated %.3f | their difference scatters by %.3f | alpha %.2f +- %.2f a %.2f +- %.2f" % (foot, tr, n, q[:, 0].mean(), q[:, 0].std(ddof=1), Q[:, 12].mean(), q[:, 1].mean(), q[:, 1].std(ddof=1), Q[:, 36].mean(), (q[:, 0] - q[:, 1]).std(ddof=1), Q[:, 5].mean(), Q[:, 5].std(), Q[:, 1].mean(), Q[:, 1].std()))


def bias(foot, tr, n=16):
    """skies made with something else than the fit assumes"""
    T = tab(foot); kc = kC(); f = lambda **k: np.mean([fit(y_of(D, sky(foot, tr, i, **k), kc), T)[0][0] for i in range(n)]); b = f(); print(foot, "truth", tr, "as told %.2f |" % b, " ".join("%s %+.2f" % (nm, f(**k) - b) for nm, k in dict(heavy=dict(var="heavy"), light=dict(var="light"), twice_as_many=dict(a=A_ALL + .7), half=dict(a=A_ALL - .7), rounder=dict(shape="a4"), longer=dict(shape="a16"), steep=dict(size="steep"), mass_plus6=dict(mass=1.06), strangers8=dict(ns=8.)).items()))


def side(b, t, cap):
    zN, zL = {f: b[f] / t[f] for f in b}, {f: (b[f] - 1) / t[f] for f in b}
    for need, w in ((3, "FAVOURS "), (2, "LEANS ")):
        w = "LEANS " if cap else w
        if all(abs(zN[f]) < 2 and zL[f] <= -need for f in b): return w + "NEWTON"
        if all(abs(zL[f]) < 2 and zN[f] >= need for f in b): return w + ("THE BOOST" if w == "FAVOURS " else "TO THE BOOST")
    return "CANNOT TELL"


def errors(R, foot):
    b = lambda k: R[k]["beta"]; h = lambda x, y: abs(b(x) - b(y)) / 2; Q = [np.load(OUT / ("known_%s_%d.npy" % (foot, t))) for t in (0, 1)]; n, l = Q[0][:, 0], Q[1][:, 0]; m = b("main")
    s = dict(tight=h("hidden stars few", "hidden stars many"), orbits=h("hidden stars short", "hidden stars long"), ratios=h("hidden stars heavy", "hidden stars light"), stability=h("hidden stars loose", "hidden stars firm"), signs=float(np.ptp([m, b("one factor for all signs"), b("signs held loosely")])) / 2, sizes=float(np.hypot(h("sizes steep", "sizes flat"), h("sizes short", "sizes far"))), errors=h("errors squared times 1.00", "errors squared times 1.34"), masses=h("masses times 0.94", "masses times 1.06") * .5, known=float(max(abs(n.mean()), abs(l.mean() - 1))), floor=.05)
    st = max(np.sqrt(.5 * (n.var(ddof=1) + l.var(ddof=1))), R["main"]["stated"]); return dict(stat=float(st), **s, total=float(np.sqrt(st ** 2 + sum(x * x for x in s.values()))))


def word(tag):
    fn = lambda f: OUT / ("%s_%s.json" % (tag, f)) if tag != "read" else HERE / ("wbm33_read_%s.json" % f); R = {f: json.loads(fn(f).read_text()) for f in FEET}; E = {f: errors(R[f], f) for f in FEET}; t = {f: E[f]["total"] for f in FEET}; b = {f: R[f]["main"]["beta"] for f in FEET}; cap = max(t.values()) > 1 / 3.5; w = side(b, t, cap); bad = []; SUB = ("nearer half", "farther half", "RUWE under 1.05", "RUWE 1.05 to 1.10", "heavy half", "light half", "error under 0.08", "under 40 kAU", "over 40 kAU", "the sum, no orbit shapes", "orbit shapes free", "number of hidden stars free", "signs held loosely")
    for f in FEET:
        r, g, e = R[f], R[f]["_"], E[f]; dif = lambda x, y: (r[x]["beta"] - r[y]["beta"]) / np.hypot(r[x]["stated"], r[y]["stated"]); p, pe = r["main"]["p"], r["main"]["e"]; Q = np.concatenate([np.load(OUT / ("known_%s_%d.npy" % (f, k))) for k in (0, 1)]); sd = np.sqrt(np.mean([np.var(q[:, 0] - q[:, 24], ddof=1) for q in np.split(Q, 2)])); ds = (r["main"]["beta"] - r["the sum, no orbit shapes"]["beta"]) / sd
        print("%-3s %d pairs: share of the boost %.2f +- %.2f: %.1f errors from Newton, %.1f from the law; the two lie %.1f apart | pieces" % (f, g["pairs"], b[f], t[f], b[f] / t[f], (b[f] - 1) / t[f], 1 / t[f]), {k: round(v, 3) for k, v in e.items()}); print("    stretch of the orbits %.2f +- %.2f, log odds over the census %.2f +- %.2f, share with a hidden star %.3f, strangers %.1f | by speed seen" % (p[5], pe[5], p[1], pe[1], g["hidden"], p[2]), g["seen"], "told", g["told"], "| by direction", g["seen_dir"], g["told_dir"])
        for nm, ok, tx in (("G1 known answers", e["known"] < .15, "%.3f" % e["known"]), ("G2 the fit describes speeds and directions", g["prob"] > .003, "chi2 %.1f for %d, chance %.3f" % (g["chi2"], g["dof"], g["prob"])), ("G3 the sum, which knows no shapes, agrees", abs(ds) < 2.5, "%.1f errors" % ds), ("G4 near and far agree", abs(dif("nearer half", "farther half")) < 2.5, "%.1f errors" % dif("nearer half", "farther half")), ("G5 calm and less calm stars agree", abs(dif("RUWE under 1.05", "RUWE 1.05 to 1.10")) < 3, "%.1f errors" % dif("RUWE under 1.05", "RUWE 1.05 to 1.10")), ("G6 heavy and light pairs agree", abs(dif("heavy half", "light half")) < 2.5, "%.1f errors" % dif("heavy half", "light half")), ("G7 stretch and number of hidden stars as told", abs(p[5] - 1) < .7 and abs(p[1] - A_ALL) < 1.2, "%.2f, %.2f" % (p[5], p[1]))): print("    %-50s %-4s %s" % (nm, "pass" if ok else "FAIL", tx)); bad += [] if ok else [nm]
    other = []
    for k in R["can"]:
        if k in ("main", "_"): continue
        tt = {f: float(np.hypot(t[f], np.sqrt(max(R[f][k]["stated"] ** 2 - R[f]["main"]["stated"] ** 2, 0)))) if k in SUB else t[f] for f in FEET}; x = side({f: R[f][k]["beta"] for f in FEET}, tt, cap); print("    %-34s %-20s %s" % (k, x, " / ".join("%.2f +- %.2f" % (R[f][k]["beta"], R[f][k]["stated"]) for f in FEET))); other += [k] if x != w else []
    print("WORD by distance: %s%s; with the checks: %s; rows that say otherwise: %s" % (w, " (capped at LEANS)" if cap else "", "CANNOT TELL (%s)" % ", ".join(sorted(set(bad))) if bad else w + (", FRAGILE" if other and w != "CANNOT TELL" else ""), other))


def committed():
    g = lambda *a: subprocess.run(["git", *a, str(HERE / "FROZEN_CRITERIA.md")], cwd=HERE, capture_output=True, text=True).stdout.strip(); return bool(g("log", "-1", "--format=%h", "--")) and not g("status", "--porcelain", "--")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "known": known(a[1], int(a[2]))
    if a[0] == "bias": bias(a[1], int(a[2]))
    if a[0] == "dry":
        for f in FEET: (OUT / ("dry%s-%s_%s.json" % (a[1], a[2], f))).write_text(json.dumps(rows(sky(a[3] if len(a) > 3 else "can", int(a[1]), 1000 + int(a[2])), f)))
    if a[0] == "word": word(a[1] if len(a) > 1 else "read")
    if a[0] == "read":
        assert committed(), "rules not committed"; v = np.load(OUT / "locked_motion.npz")["dv"]
        for f in FEET: (HERE / ("wbm33_read_%s.json" % f)).write_text(json.dumps(rows(v, f), indent=1))
