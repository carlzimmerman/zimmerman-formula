#!/usr/bin/env python3
"""RBS1, the real run. nice -n 10 python3 -W ignore -B rbs1.py main | stress K (0..5) | shuffle | extra -> part files outside git; rbs1.py join -> rbs1.out, rbs1.json. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json; from rbs1_core import *
CH = json.load(open(os.path.join(HERE, "rbs1_checks.json"))); assert all(CH.values()), CH
c, p = load(), table(); part = sys.argv[1]; FEET = ("canonical", "alt"); FB = dict(R=(30., 300.))
def outer_floor(S0):
    """floor shape from 500 to 1000 kpc round the same hosts, per colour, density per km/s"""
    o = {}; k = S0["ok"][p["i"]] & (p["R"] > 500) & (p["R"] < 1000) & (p["dm"] >= 1) & (np.abs(p["dv"]) < S0["W"]); b = np.linspace(0, S0["W"], 21)
    for nm, r in (("red", True), ("blue", False)): h = np.histogram(np.abs(p["dv"][k & (S0["red"][p["i"]] == r)]), b)[0].astype(float); d = np.maximum(h, 1) / h.sum() / (b[1] - b[0]) / 2; o[nm] = (lambda v, x=.5 * (b[1:] + b[:-1]), y=d: np.interp(v, x, y))
    return o
def rec(m, foot, **k): Nr, Nb, X, same = grade(m, foot, **k); return dict(N_red=ci(Nr), N_blue=ci(Nb), X=ci(X), word=word(X), same_gamma=same, eN=[float(np.std(Nr[1:])), float(np.std(Nb[1:]))])
def head(S, m): i = S["i"]; r = S["red"][i]; return dict(hosts=[int((S["ok"] & S["red"]).sum()), int((S["ok"] & ~S["red"]).sum())], pairs=[int(r.sum()), int((~r).sum())], s_can={q: ci(m[q]["s"]) for q in m}, gamma={q: ci(m[q]["g"]) for q in m}, floor={q: m[q]["f"][0].round(3).tolist() for q in m}, q={q: m[q]["q"] for q in m})
def save(o, nm): json.dump(o, open(os.path.join(W_, f"res_{nm}.json"), "w"), default=float)
ROWS = [("pair weighting", {}, dict(pairw=True), True), ("window 1000 km/s", dict(W=1000.), {}, True), ("window 3000 km/s", dict(W=3000.), {}, True), ("floor shape from 500 to 1000 kpc", {}, dict(floor=1), True), ("30 to 200 kpc", dict(R=(30., 200.)), {}, True), ("75 to 300 kpc", dict(R=(75., 300.)), {}, True), ("isolation 1.5 magnitudes", dict(iso=1.5), {}, True), ("isolation by star mass, 0.5 dex", dict(by="mass"), {}, True), ("colour g - r > 0.85", dict(col="gr"), {}, True), ("z below 0.1", dict(zr=(.02, .1)), {}, True), ("z above 0.1", dict(zr=(.1, .16)), {}, True), ("red stars +0.15 dex", {}, dict(dlm=(.15, 0.)), True), ("blue stars -0.2 dex", {}, dict(dlm=(0., -.2)), True), ("GAP1's star masses", {}, dict(dlm=(-.055, -.10)), True), ("hosts of log 10.6 to 10.9", dict(mass=(10.6, 10.9)), {}, False), ("hosts only brightest within 1 Mpc", dict(lone=False), {}, False)]
if part == "main":
    S = sample(c, p); m = measure(S, 1000, np.random.default_rng(1)); o = dict(head(S, m)); env = [(b, g, t) for b in (0., .3, -.3) for g in (0., .2, -.2) for t in (False, True)]
    for f in FEET:
        o[f] = rec(m, f); e = [rec(m, f, beta=(b, b), dg=g, two=t) for b, g, t in env]; o[f]["env_red"] = [min(x["N_red"][0] - 2 * x["eN"][0] for x in e), max(x["N_red"][0] + 2 * x["eN"][0] for x in e)]; o[f]["env_red_mid"] = [min(x["N_red"][0] for x in e), max(x["N_red"][0] for x in e)]; o[f]["env_blue_mid"] = [min(x["N_blue"][0] for x in e), max(x["N_blue"][0] for x in e)]
        o[f]["level"] = "ABOVE WHAT THEY HOLD" if o[f]["env_red"][0] > UP_RED else "WITHIN" if o[f]["env_red"][1] < UP_RED else "NOT SETTLED"; o[f]["beta_diff"] = {str(b): rec(m, f, beta=b)["X"][0] for b in ((.15, -.15), (-.15, .15))}; o[f]["two_body"] = rec(m, f, two=True)
    save(o, "main")
elif part == "stress":
    k = int(sys.argv[2])
    for n, (nm, a, b, w) in list(enumerate(ROWS))[k::6]:
        S = sample(c, p, **a); b = dict(b); b.update(floor=outer_floor(S)) if "floor" in b else None; m = measure(S, 300, np.random.default_rng(10 + n), **b); save(dict(head(S, m), name=nm, w=w, **{f: rec(m, f) for f in FEET}), f"s{n}")
elif part == "shuffle":
    S = sample(c, p); rng = np.random.default_rng(3); ce = np.clip(((S["lm"] - 10.6) / .1 + 1e-9).astype(int), 0, 9) * 20 + np.clip((S["z"] / .02).astype(int), 0, 19); has = np.zeros(len(ce), bool); has[S["i"]] = True; H = np.flatnonzero(has); X = []
    for t in range(200):
        r = S["red"].copy()
        for u in np.unique(ce[H]): q = H[ce[H] == u]; r[q] = rng.permutation(r[q])
        m = measure(S, 2, rng, red=r); X.append([float(grade(m, f, common=False)[2][0]) for f in FEET])
    save(np.array(X).tolist(), "shuffle")
elif part == "extra":
    S = sample(c, p); o = {}; rk = np.clip(np.searchsorted(S["rg"], S["R"], side="right") - 1, 0, 3); m0 = measure(S, 2, np.random.default_rng(2)); g0 = {q: float(m0[q]["g"][0]) for q in m0}
    for k in range(4):
        q = rk == k; T = dict(S, i=S["i"][q], j=S["j"][q], R=S["R"][q], dv=S["dv"][q], dl=S["dl"][q], rg=S["rg"][k:k + 2]); m = measure(T, 300, np.random.default_rng(20 + k)); o[f"ring {k}"] = {n: dict(s=ci(m[n]["s"]), floor=float(m[n]["f"][0, 0]), pairs=len(m[n]["R"]), law1={f: float(np.interp(g0[n], GT, slaw_table(m[n]["R"], m[n]["lm"], m[n]["ws"], f)[int(np.abs(NG - 1).argmin())])) for f in FEET}) for n in m}
    # crowding on large scales, no companion inside 1 Mpc
    h = p["h"]; k = np.flatnonzero(S["ok"]); D = np.load(os.path.join(REPO, "_external_data", "rbs1", "crowd.npz")) if os.path.exists(os.path.join(W_, "crowd.npz")) else None
    if D is None:
        u = catalogue()["u"]; b = np.flatnonzero(c["meas"] & (c["M"] < -19.5) & (c["z"] > .012) & (c["z"] < .17)); b = b[np.argsort(c["z"][b])]; zb = c["z"][b]; cr = np.full(len(h), np.nan); kk = k[np.argsort(c["z"][h[k]])]
        for a in range(0, len(kk), 150):
            t = kk[a:a + 150]; zt = c["z"][h[t]]; j = b[np.searchsorted(zb, zt.min() - .0042):np.searchsorted(zb, zt.max() + .0042)]; T = cKDTree(u[j])
            for x in t:
                z = c["z"][h[x]]; d = c["DA"][h[x]]; n = j[T.query_ball_point(u[h[x]], 15 / d)]; n = n[np.abs(C * (c["z"][n] - z) / (1 + z)) < 1000]; R = np.sqrt(((u[n] - u[h[x]]) ** 2).sum(1)) * d; a1, a2 = ((R > 1) & (R < 4)).sum(), ((R > 5) & (R < 15)).sum(); cr[x] = (a1 / 15.) / max(a2 / 200., 1 / 200.)
        np.savez(os.path.join(W_, "crowd.npz"), cr=cr)
    else: cr = D["cr"]
    zb = np.clip((c["z"][h] / .02).astype(int), 0, 9); med = np.array([np.nanmedian(cr[S["ok"] & (zb == i)]) if (S["ok"] & (zb == i)).any() else np.nan for i in range(10)])[zb]
    for nm, q in (("lonelier half", cr <= med), ("more crowded half", cr > med)): T = sample(c, p, keep=q); m = measure(T, 300, np.random.default_rng(31)); o[nm] = dict(head(T, m), **{f: rec(m, f) for f in FEET})
    save(o, "extra")
else:
    J = lambda n: json.load(open(os.path.join(W_, f"res_{n}.json"))); M = J("main"); R = [J(f"s{n}") for n in range(len(ROWS))]; E = J("extra"); SH = np.array(J("shuffle")); L = []; P = lambda s="": (print(s), L.append(s)); f3 = lambda a, d=2: f"{a[0]:.{d}f} [{a[1]:.{d}f}, {a[4]:.{d}f}]"; KS = {"canonical": 1., "alt": KF}
    P("RBS1: speeds of companions round lone red and blue galaxies of log star mass 10.9 to 11.3, DESI DR1. Information only; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Square brackets: 2.5 to 97.5 per cent, bootstrap over hosts"); P(f"checks {CH}")
    P(f"hosts red / blue {M['hosts']}, pairs {M['pairs']}; floor share by ring red {M['floor']['red']}, blue {M['floor']['blue']}; gamma red {f3(M['gamma']['red'])}, blue {f3(M['gamma']['blue'])}; mean star mass ratio of companions {M['q']['red']:.3f} / {M['q']['blue']:.3f}")
    for i, f in enumerate(FEET):
        o = M[f]; w = sorted({r[f]["word"].split(",")[0] for r in R if r["w"]} - {o["word"].split(",")[0]}); P(f"\n[{f}] s (speed spread over (G M* a0)^(1/4)): red {f3([x * KS[f] for x in M['s_can']['red']], 3)}, blue {f3([x * KS[f] for x in M['s_can']['blue']], 3)}"); P(f"[{f}] star masses needed: N red {f3(o['N_red'])}, N blue {f3(o['N_blue'])}; X = {f3(o['X'])} (one gamma: {o['same_gamma']})")
        P(f"[{f}] WORD: {o['word']}{' [FRAGILE: ' + '; '.join(r['name'] + ' reads ' + r[f]['word'] for r in R if r['w'] and r[f]['word'].split(',')[0] in w) + ']' if w else ''}"); P(f"[{f}] LEVEL, red: {o['level']} (N red over the envelope {o['env_red_mid'][0]:.2f} to {o['env_red_mid'][1]:.2f}, with 2 sigma {o['env_red'][0]:.2f} to {o['env_red'][1]:.2f}; line 2.3; N blue {o['env_blue_mid'][0]:.2f} to {o['env_blue_mid'][1]:.2f})")
        P(f"[{f}] with the two-body force: N red {f3(o['two_body']['N_red'])}, N blue {f3(o['two_body']['N_blue'])}; beta apart by 0.3: X {list(o['beta_diff'].values())[0]:.2f}, {list(o['beta_diff'].values())[1]:.2f}; colour labels shuffled: X median {np.median(SH[:, i]):.2f}, 95 per cent {np.percentile(SH[:, i], 2.5):.2f} to {np.percentile(SH[:, i], 97.5):.2f}, share at or above the real X {np.mean(SH[:, i] >= o['X'][0]):.3f}")
    P("\nStress and other samples (w: can make the word fragile)")
    for r in R + [dict(E[k], name=k, w=False) for k in ("lonelier half", "more crowded half")]: P(f"  {'w' if r['w'] else ' '} {r['name']:36s} pairs {r['pairs'][0]:5d} / {r['pairs'][1]:4d}; " + "; ".join(f"[{f}] N {r[f]['N_red'][0]:.2f} / {r[f]['N_blue'][0]:.2f}, X {f3(r[f]['X'])} {r[f]['word']}" for f in FEET))
    P("\nRing by ring: s measured (in units of (G M* a0)^(1/4)), and the law's own s for N = 1 at the measured gamma")
    for k in range(4):
        e = E[f"ring {k}"]; P(f"  {RG[k]:.0f} to {RG[k + 1]:.0f} kpc: " + "; ".join(f"[{f}] red {f3([x * KS[f] for x in e['red']['s']])} (law {e['red']['law1'][f]:.2f}), blue {f3([x * KS[f] for x in e['blue']['s']])} (law {e['blue']['law1'][f]:.2f})" for f in FEET) + f"; pairs {e['red']['pairs']} / {e['blue']['pairs']}")
    json.dump(dict(main=M, stress=R, extra=E), open(os.path.join(HERE, "rbs1.json"), "w"), indent=0); open(os.path.join(HERE, "rbs1.out"), "w").write("\n".join(L) + "\n")
