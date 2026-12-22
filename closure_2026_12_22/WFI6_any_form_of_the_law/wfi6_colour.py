"""WFI6 step 1: pull of blue over red at equal star mass, form-free, and its price. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing."""
import json, sys, numpy as np, wfi6_lib as L, wfi6_mock as K
np.seterr(all="ignore"); CK = json.load(open("wfi6_check.json")); out = []; say = lambda t: (print(t, flush=True), out.append(t)); LN = np.log(10); fm = lambda v, k=2: " ".join(f"{x:.{k}f}" for x in v); LAB = np.repeat(range(3), 4)
CAL = np.log(np.mean([CK["cal"][f"law {ft} 3.5 bins"] for ft in L.A0], 0))      # reading of a planted law, star-mass bins x rings
WEIGH = dict(canonical=(2.15, .05, 1.37, .16), alt=(2.07, .04, 1.22, .16))
def climb(m, bare=False, beta=(0., 0.), covs=None, rep=0):
    """power by which pull climbs with star mass at fixed distance: red, blue, both (every colour and ring its own level)"""
    a, b = L.profile(m["N"], bare); B = len(a); K_ = np.array([[[L.Kflat(a[d, c, i], b[d, c, i], beta[c]) for i in range(5)] for c in (0, 1)] for d in range(B)]); y = (np.log(m["s2"] / K_))[..., :4] - CAL; x = m["lm"][..., :4] * LN; r = []; keep = climb.C = []
    for cs in ((0,), (1,), (0, 1)):
        Y = np.concatenate([y[:, c].reshape(B, -1) for c in cs], 1); X = np.zeros((20 * len(cs), 4 * len(cs) + 1)); q = np.arange(20 * len(cs)); X[q, (q // 20) * 4 + q % 4] = 1; X[:, -1] = np.concatenate([x[c].ravel() for c in cs]) - 11 * LN; C = L.block(L.shrink(Y[1:]), q // 4) + .06 ** 2 * np.eye(len(q)) if covs is None else covs[len(r)]; w = L.gls(Y[rep], C, X); keep.append(C); r.append((w[0][-1], w[1][-1], w[2], len(q) - X.shape[1]))
    return r
def slopes(P):
    """fall in number of lone hosts with star mass at the class means, red and blue: d log10 N / d log M"""
    e = np.arange(10.6, 11.71, .1); r = []
    for c in (0, 1): n = sum(np.histogram(p["lm"][p["ok"] & (p["blue"] == c)], e, weights=p["hw"][p["ok"] & (p["blue"] == c)])[0] for p in P); x = (e[1:] + e[:-1]) / 2; q = np.polyfit(x - 11, np.log10(np.maximum(n, .5)), 2, w=np.sqrt(n)); r.append([2 * q[0] * (z - 11) + q[1] for z in (10.75, 11.04, 11.36)])
    return np.array(r)
def allowance(m, sl, s=.15, weigh=None, shift=0., n=20000):
    """red over blue ordinary mass on offer at equal star mass from light, dex, per class: draws"""
    g = np.random.default_rng(4); c = m["cs"][..., :4].sum(-1) / .804; z = lambda a, e: np.maximum(g.normal(a, e, n), 0.); o = []
    for i in range(3): cr, cb = c[0, i] * g.normal(1, .2, n), c[1, i] * g.normal(1, .2, n); a, b = (1., 1.) if weigh is None else (z(*weigh[:2]), z(*weigh[2:])); o.append(np.log10((a + z(.91, .3) + .03 + cr) / (b + z(.55, .2) + z(.2, .1) + cb)) + (sl[0, i] - sl[1, i]) * s ** 2 * LN + (g.normal(shift, .1, n) if weigh is None else 0.))
    return np.array(o)
def grade(m, mb, P, tag, beta=(0., 0.), bare=False, use=None, full=False, s=.15):
    """R, prices and words of one selection"""
    y, k = L.pullratio(m, beta, bare); mu, er, chi, dof = L.mean_ln(y, use); pc = climb(mb, bare, beta); p, ep = pc[2][:2]; sl = slopes(P); C = L.block(L.shrink(y[1:].reshape(len(y) - 1, -1)), LAB); cl = [L.gls(y[0, i][(np.ones(12, bool) if use is None else use)[4 * i:4 * i + 4]], C[4 * i:4 * i + 4, 4 * i:4 * i + 4][np.ix_(*[(np.ones(12, bool) if use is None else use)[4 * i:4 * i + 4]] * 2)]) for i in range(3)]; cm = np.array([c[0][0] for c in cl]); ce = np.array([c[1][0] for c in cl]); wt = ce ** -2 / (ce ** -2).sum(); W = {}; res = {}
    price = lambda v, e, q, eq: (-v / LN / q, np.hypot(e / LN / q, v / LN / q * eq / q))
    for ft in L.A0:
        A = allowance(m, sl, s, WEIGH[ft]); a, ea = A.mean(1), A.std(1); am, eam = (A.T @ wt).mean(), (A.T @ wt).std()
        for nm, q, eq in (("cheapest form", p, ep), ("deep law", .5, 0.)):
            d, ed = price(mu, er, q, eq); z = (d - am) / np.hypot(ed, eam); zc = [(x[0] - a[i]) / np.hypot(x[1], ea[i]) for i, x in enumerate(price(cm[i], ce[i], q, eq) for i in range(3))]; w = "CANNOT TELL" if ed > .10 else "NO FORM SURVIVES" if z >= 3 or max(zc) >= 3.5 else "SURVIVES AT A PRICE" if -mu / er >= 3 else "NO PRICE"; W[(ft, nm)] = w; res[f"{ft} {nm}"] = dict(price=d, err=ed, allow=am, eallow=eam, z=z, zc=zc, word=w)
    A = allowance(m, sl, s); al, eal = (A.T @ wt).mean(), (A.T @ wt).std(); d, ed = price(mu, er, p, ep); d5, e5 = price(mu, er, .5, 0.)
    say(f"{tag}: R {np.exp(mu):.3f} +- {np.exp(mu) * er:.3f} (scatter {chi:.1f} for {dof}); by class {' '.join(f'{np.exp(a):.2f}+-{np.exp(a) * b:.2f}' for a, b in zip(cm, ce))}; climb p {p:.2f} +- {ep:.2f}; price cheapest {d:.2f} +- {ed:.2f}, deep law {d5:.2f} +- {e5:.2f} dex; allowed by light {al:.2f} +- {eal:.2f}, weighed {res['canonical deep law']['allow']:.2f} / {res['alt deep law']['allow']:.2f}; words C cheapest {W[('canonical', 'cheapest form')]}, deep {W[('canonical', 'deep law')]}; alt {W[('alt', 'cheapest form')]}, {W[('alt', 'deep law')]}")
    if full:
        sd = np.sqrt(np.diag(C)).reshape(3, 4); say("    R ring by ring (rows star mass 10.6-10.9-11.2-11.7, columns 30-70-130-200-300 kpc): " + " | ".join(" ".join(f"{np.exp(a):.2f}+-{np.exp(a) * b:.2f}" for a, b in zip(y[0, i], sd[i])) for i in range(3)))
        rg = []
        for j in range(4): u = np.zeros(12, bool); u[j::4] = True; q = L.gls(y[0].ravel()[u], C[np.ix_(u, u)]); rg.append(q[:2])
        say("    R by ring: " + " ".join(f"{np.exp(a[0]):.2f}+-{np.exp(a[0]) * b[0]:.2f}" for a, b in rg) + "; price for the deep law by ring (dex): " + " ".join(f"{-2 * a[0] / LN:.2f}+-{2 * b[0] / LN:.2f}" for a, b in rg) + "; by class: " + " ".join(f"{-2 * a / LN:.2f}+-{2 * b / LN:.2f}" for a, b in zip(cm, ce)) + "; cheapest by class: " + " ".join(f"{-a / LN / p:.2f}+-{np.hypot(b, a * ep / p) / LN / p:.2f}" for a, b in zip(cm, ce)))
        v = m["s2"][0, :, :, :4] ** .5; say("    speeds km/s, red: " + " | ".join(fm(x, 0) for x in v[0]) + "; blue: " + " | ".join(fm(x, 0) for x in v[1])); say("    plain ratio of speeds squared, no profile correction, mean " + f"{np.exp((np.log(m['s2'][0, 1] / m['s2'][0, 0])[:, :4]).mean()):.3f}; correction by profiles, ln, " + " | ".join(fm(x) for x in k)); say("    climb p by colour: red " + "{:.2f} +- {:.2f} ({:.1f} for {})".format(*pc[0]) + ", blue " + "{:.2f} +- {:.2f} ({:.1f} for {})".format(*pc[1]) + ", both " + "{:.2f} +- {:.2f} ({:.1f} for {})".format(*pc[2])); say("    companions' stars inside 300 kpc over the host's: red " + fm(m["cs"][0, :, :4].sum(1) / .804) + ", blue " + fm(m["cs"][1, :, :4].sum(1) / .804) + "; scatter term (0.15 dex), dex: " + fm((sl[0] - sl[1]) * .15 ** 2 * LN) + "; hosts red / blue after matching " + fm(m["hosts"][0], 0) + " / " + fm(m["hosts"][1], 0))
        for ft in L.A0: say(f"    {ft}: price less generous allowance, errors, mean and by class: cheapest {res[f'{ft} cheapest form']['z']:+.1f} | " + " ".join(f"{x:+.1f}" for x in res[f"{ft} cheapest form"]["zc"]) + f"; deep law {res[f'{ft} deep law']['z']:+.1f} | " + " ".join(f"{x:+.1f}" for x in res[f"{ft} deep law"]["zc"]))
        z = (d - al) / np.hypot(ed, eal); z5 = (d5 - al) / np.hypot(e5, eal); say(f"    price less light's allowance: cheapest {z:+.1f} errors, deep law {z5:+.1f}")
    return dict(R=np.exp(mu), eR=np.exp(mu) * er, cl=cm.tolist(), ecl=ce.tolist(), p=p, ep=ep, pc=[list(map(float, x)) for x in pc], res=res, light=(al, eal), word={" ".join(k): v for k, v in W.items()})
if __name__ == "__main__":
    assert CK["ka1"] and CK["ka2"]; st = sys.argv[1]; P = L.sky(); ed = L.CL; R = {}
    if st == "null":       # KA4: must fail when the signal is destroyed
        M = L.draws(P, 100); v = []; w = []
        for s in range(20):
            g = np.random.default_rng([44, s]); bl = []
            for p in P:
                b = p["blue"].copy(); f = np.where(p["ok"], np.clip(((p["lm"] - 10.6) / .05).astype(int), 0, 21), -1)
                for i in range(22): k = np.flatnonzero(f == i); b[k] = b[g.permutation(k)]
                bl.append(b)
            m = L.measure(P, ed, M if s == 0 else [x[:1] for x in M], blue=bl); y, _ = L.pullratio(m)
            if s == 0: C = L.block(L.shrink(y[1:].reshape(100, -1)), LAB)
            q = L.gls(y[0].ravel(), C); v.append(q[0][0]); w.append(q[1][0])
        v = np.array(v); ok = abs(v.mean()) < 3 * w[0] / 20 ** .5 * 1.5; say(f"KA4 labels shuffled inside star-mass cells: R {np.exp(v.mean()):.3f}, scatter {v.std():.3f}, one error {w[0]:.3f}; single tries above 3 errors {int((abs(v) > 3 * w[0]).sum())} of 20: {'PASS' if ok and (abs(v) > 3 * w[0]).sum() <= 1 else 'FAIL'}")
        Q = L.sky(shift=6000); e = L.edges(1500.); f, n = [], []
        for c in range(3):
            H = np.zeros(len(e) - 1)
            for p in Q: k = (p["R"] < 300) & (np.searchsorted(ed, p["lm"][p["I"]], "right") - 1 == c) & p["ok"][p["I"]]; H += np.histogram(np.abs(p["dv"][k]), e, weights=p["w"][k])[0]
            s_, f_ = L.fit(H[None], e); f.append(f_[0]); n.append(H.sum())
        ok2 = max(f) < .1; say(f"KA4 hosts moved by 6000 km/s: share with a Gaussian by class {fm(f, 3)}, pairs {fm(n, 0)}: {'PASS' if ok2 else 'FAIL'}"); json.dump(dict(ok=bool(ok), ok2=bool(ok2)), open("wfi6_null.json", "w"))
    elif st == "real":
        assert json.load(open("wfi6_null.json"))["ok"]; M = L.draws(P, 300); m, mb = L.measure(P, ed, M), L.measure(P, L.FB, M, match=False); R["main"] = grade(m, mb, P, "MAIN", full=True)
        # patches of sky
        v = []; n = 0; lab = [np.floor(p["ra"] / 12).astype(int) * 100 + np.floor((np.sin(np.radians(p["de"])) + 1) * 8).astype(int) for p in P]; al = np.unique(np.concatenate([x[p["ok"]] for x, p in zip(lab, P)])); g = np.random.default_rng(7).permutation(al) ; pt = np.array_split(g, 60); JM = [np.vstack([np.ones(len(p["ok"]))] + [(~np.isin(x, q)).astype(float) for q in pt]).astype("f4") for x, p in zip(lab, P)]; y, _ = L.pullratio(L.measure(P, ed, JM)); y0, _ = L.pullratio(m); C = L.block(L.shrink(y0[1:].reshape(300, -1)), LAB); v = np.array([L.gls(x.ravel(), C)[0][0] for x in y[1:]]); say(f"    error of ln R by leaving out 60 groups of sky patches: {np.sqrt(59 / 60 * ((v - v.mean()) ** 2).sum()):.3f}, by redrawing hosts {L.mean_ln(y0)[1]:.3f}")
        # red hosts alone, few against many companions at equal star mass; the same in the simulation, its halos and the planted law
        def split(P, red):
            bl = []
            for p, r in zip(P, red):
                k = np.bincount(p["I"][(p["R"] < 300) & (np.abs(p["dv"]) < 600)], minlength=len(p["ok"])); c = np.searchsorted(ed, p["lm"], "right") - 1; f = np.zeros(len(k), bool); p["ok"] = p["ok"] & r & (k > 0)
                for i in range(3): u = p["ok"] & (c == i); q = np.sort(k[u]); t = q[np.searchsorted(np.cumsum(q), q.sum() / 2)]; f[u] = k[u] < max(t, 2)
                u = p["ok"][p["I"]]; [p.__setitem__(z, p[z][u]) for z in ("I", "R", "dv", "w", "lmj")]; bl.append(f)
            return bl
        P2 = L.sky(); b = split(P2, [~p["blue"] for p in P2]); y, _ = L.pullratio(L.measure(P2, ed, L.draws(P2, 100), blue=b)); r = L.mean_ln(y); say(f"RED ALONE, few over many companions at equal star mass: R {np.exp(r[0]):.2f} +- {np.exp(r[0]) * r[1]:.2f}, price for the deep law {-2 * r[0] / LN:.2f} +- {2 * r[1] / LN:.2f} dex"); R["company"] = [r[0], r[1]]
        for nm in ("halos", "law"):
            Q = K.load(); Q = Q if nm == "halos" else K.world(Q, "canonical", 3.5); co = K.colours(K.load(), K.share(P), .5, 5); b = split(Q, [~x for x in co]); y, _ = L.pullratio(L.measure(Q, ed, L.draws(Q, 40), blue=b)); r = L.mean_ln(y); say(f"    the same in the simulation, {nm}: R {np.exp(r[0]):.2f} +- {np.exp(r[0]) * r[1]:.2f}"); R["company " + nm] = [r[0], r[1]]
        # ordinary halos, the same program: colours by star formation, and tied to halo mass
        Q = K.load(); sh = K.share(P); zQ = L.draws(Q, 40)
        for ft in L.A0: pc = climb(L.measure(K.world(Q, ft, 3.5), L.FB, zQ, match=False, blue=K.colours(Q, sh, "random", 3))); say(f"climb read from the law planted in the simulation, {ft}, 3.5 star masses at every star mass: {pc[2][0]:.2f} +- {pc[2][1]:.2f}"); R[f"climb law {ft}"] = pc[2][:2]
        for lk in (None, 0., .4, .7):
            b = K.colours(Q, sh, lk, 9); m2 = L.measure(Q, ed, zQ, blue=b); y, _ = L.pullratio(m2); r = L.mean_ln(y); c = np.exp([L.gls(y[0, i], L.shrink(y[1:, i]))[0][0] for i in range(3)]); mb2 = L.measure(Q, L.FB, zQ, match=False, blue=b); pc = climb(mb2); hm = np.mean([[np.log10(np.mean(p["Mv"][p["ok"] & p["cen"] & x & (np.searchsorted(ed, p["lm"], "right") - 1 == i)]) / np.mean(p["Mv"][p["ok"] & p["cen"] & ~x & (np.searchsorted(ed, p["lm"], "right") - 1 == i)])) for i in range(3)] for p, x in zip(Q, b)]); say(f"ordinary halos, colour {'by star formation' if lk is None else f'tied to halo mass {lk}'}: R {np.exp(r[0]):.2f} +- {np.exp(r[0]) * r[1]:.2f}, by class {fm(c)}; halo mass blue over red {hm:+.2f} dex; climb red {pc[0][0]:.2f} +- {pc[0][1]:.2f}, blue {pc[1][0]:.2f} +- {pc[1][1]:.2f}"); R[f"halos {lk}"] = [r[0], r[1], c.tolist(), hm, pc[0][0], pc[1][0]]
    else:
        ROW = {"every host once": dict(vote=True), "window 1000 km/s": dict(W=1000.), "floor as at 500 to 1000 kpc": dict(floor="outer"), "purer colours": dict(pure=True), "margin 0": dict(margin=0.), "margin 0.5 (lone)": dict(margin=.5), "near": dict(samples=("near",)), "far": dict(samples=("far",)), "deep": dict(samples=("deep",)), "no weights": dict(wt=False), "quiescent companions": dict(qonly=True)}
        for nm, o in ROW.items(): o = {**L.BASE, **o}; Q = L.sky(o); M = L.draws(Q, 100); R[nm] = grade(L.measure(Q, ed, M, o), L.measure(Q, L.FB, M, o, match=False), Q, nm)
        M = L.draws(P, 100); m, mb = L.measure(P, ed, M), L.measure(P, L.FB, M, match=False)
        for nm, b in (("orbits +0.3", (.3, .3)), ("orbits -0.3", (-.3, -.3)), ("orbits red +0.2 blue -0.2", (.2, -.2)), ("orbits red -0.2 blue +0.2", (-.2, .2))): R[nm] = grade(m, mb, P, nm, beta=b)
        R["bare power law"] = grade(m, mb, P, "bare power law", bare=True)
        for nm, j in (("inner two rings", (0, 1)), ("outer two rings", (2, 3))): R[nm] = grade(m, mb, P, nm, use=np.isin(np.arange(12) % 4, j))
        for s in (.1, .2): R[f"scatter {s}"] = grade(m, mb, P, f"(not voting) scatter {s}", s=s)
        w0 = json.load(open("wfi6_colour_real.json"))["main"]["word"]
        for k in w0: ch = [n for n, r in R.items() if not n.startswith("scatter") and r["word"][k] != w0[k]]; say(f"{k}: {w0[k]}" + (f" [FRAGILE: {', '.join(n + ' -> ' + R[n]['word'][k] for n in ch)}]" if ch else ", no voting row changes it"))
    json.dump(R, open(f"wfi6_colour_{st}.json", "w"), indent=0, default=float); open(f"wfi6_colour_{st}.out", "w").write("\n".join(out) + "\n")
