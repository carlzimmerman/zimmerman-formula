#!/usr/bin/env python3
"""SWI2 blind second program, attacks AFTER THE FACT. Changes no word. python3 -B attack.py faults|random|power|more|need FOOTING
Every line gives slope b and slope with size bs, joined with the main run's weights, and the word the main error list would give.
Information only. Adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled."""
import sys; sys.dont_write_bytecode = True
from meas import *
mode, ft = sys.argv[1], sys.argv[2]; E = DI.gsh(); SS = load(); a0 = E.P.A0[ft]; Ls = {a: Lab(E, S, ft) for a, S in SS.items()}; sw = swapped(E, SS["SPARC"], a0); Rs = {a: grade(L, swap=sw) for a, L in Ls.items()}; J = {t: join(list(Rs.values()), t) for t in ("b", "bs")}
def one(a, S=None, V=None, cov=None, size=False, k=None, false=None, W=None, sz=None):
    """corrected slope of one sample with something changed; the false trend is made again for the same galaxies, rings and columns, with the discs as measured"""
    S0 = SS[a]; S = S or S0; V = S["V"] if V is None else V; W = S0["i"] if W is None else W; k = (np.ones(len(V), bool) if k is None else k) & W.any(1); Q = sub(S, k); X = design(Q["x"], Q["mb"], 0.5, ([L10((S0["size"] if sz is None else sz)[k])] if size else []) + [c[k] for c in (cov or [])])
    if false is None: false = huber(X, Cal(sub(S0, k), W[k], Q["last"], a0).miss(Ls[a].true[:, k])[0])[:, 0].mean()
    return huber(X, Cal(Q, W[k], Q["last"], a0).miss(V[k])[0])[0, 0] - false
def line(lab, f=lambda a: {}):
    v = {t: [one(a, size=t == "bs", **f(a)) for a in SAM] for t in ("b", "bs")}; o = {t: dict(J[t], v=float(np.dot(J[t]["w"], v[t]))) for t in v}; w = word(o["b"], o["bs"], v["b"]); say(f"  {lab:64s} b {o['b']['v']:+.3f} ({o['b']['v'] / o['b']['err']:+.1f}) SPARC {v['b'][0]:+.3f} fresh {v['b'][1]:+.3f} | with size {o['bs']['v']:+.3f} ({o['bs']['v'] / o['bs']['err']:+.1f}) | {w}")
last = {a: S["last"] for a, S in SS.items()}; edge = {a: np.arange(S["r"].shape[1])[None] == S["last"][:, None] for a, S in SS.items()}; R_ = {a: S["r"][np.arange(len(S["last"])), S["last"]][:, None] for a, S in SS.items()}; ins = {a: S["ok"] & (S["r"] <= 0.5 * R_[a]) for a, S in SS.items()}; st = lambda a, m: dict(SS[a], st=SS[a]["st"] * m); X1 = {a: S["x"][:, None] for a, S in SS.items()}
say(f"[{ft}] {mode}"); say(f"  main: b {fmt(J['b'])}, with size {fmt(J['bs'])}, halos {J['b']['h']:+.3f}: {word(J['b'], J['bs'], [R['b']['v'] for R in Rs.values()])}")
if mode == "faults":
    line("as graded"); old = load("old"); line("SWI1's star discs, same galaxies and code", lambda a: dict(S=dict(SS[a], st=old[a]["st"]), sz=old[a]["size"])); line("fresh: rings picked with the measured size", lambda a: dict(W=rings(dict(SS[a], Rd=SS[a]["size"]), last[a])) if a == "fresh" else {})
    line("SPARC as measured in SWI1 (no colour change)", lambda a: dict(S=dict(SS[a], st=SS[a]["st0"])) if a == "SPARC" else {})
    say("  beam smearing")
    step = {a: np.where(S["last"] > 0, (R_[a][:, 0] - S["r"][:, 0]) / np.maximum(S["last"], 1), 1.0)[:, None] for a, S in SS.items()}
    for q in (0.05, 0.1, 0.2, 0.4): line(f"fresh: true speed higher by {q:.2f} (ring step / radius)^2", lambda a: dict(V=SS[a]["V"] * (1 + q * np.minimum(step[a] / SS[a]["r"], 1.5) ** 2)) if a == "fresh" else {})
    for q in (0.02, 0.05, 0.10): line(f"inner speeds too low by {q:.2f} dex per factor ten LESS gas", lambda a: dict(V=np.where(ins[a], SS[a]["V"] * 10 ** (-q * X1[a]), SS[a]["V"])))
    line("ring step over inner radius in the fit", lambda a: dict(cov=[L10(step[a][:, 0] / np.array([np.median(r[i]) for r, i in zip(SS[a]["r"], SS[a]["i"])]))]))
    say("  edges that do not show the pull")
    for q in (0.02, 0.05): line(f"edge speeds of gas-rich discs too low by {q:.2f} per factor ten", lambda a: dict(V=np.where(edge[a], SS[a]["V"] * 10 ** (q * X1[a]), SS[a]["V"])))
    def calm(a): S = SS[a]; z = np.arange(len(S["last"])); l = S["last"]; return abs(L10(S["V"][z, l] / S["V"][z, l - 1]) / L10(S["r"][z, l] / S["r"][z, l - 1])) < 0.25
    line(f"only discs flat between the last two rings ({[int(calm(a).sum()) for a in SAM]})", lambda a: dict(k=calm(a))); line("reach of the curve, over star size, in the fit", lambda a: dict(cov=[L10(R_[a][:, 0] / SS[a]["size"])]))
    for q in (8, 12): line(f"random motions of {q} km/s hold the gas up", lambda a: dict(V=np.sqrt(SS[a]["V"] ** 2 + 3.5 * q * q * SS[a]["r"] / R_[a])))
    say("  gas")
    for q in (0.5, 0.7, 1.4, 2.0): line(f"all gas x {q}", lambda a: dict(S=dict(SS[a], gs=SS[a]["gs"] * q)))
    for f0, k0 in ((0.10, 0.7), (0.10, 0.5), (0.20, 0.5)): line(f"molecular gas, {f0:.2f} of the star mass, disc {k0} times as wide", lambda a: dict(S=dict(SS[a], st=SS[a]["st"] + f0 * stretch(SS[a], np.full(len(SS[a]["x"]), k0))[0])))
    for q in (0.10, 0.20): line(f"the same, 0.10 of the stars in the middle and {q:+.2f} x gas share", lambda a: dict(S=dict(SS[a], st=SS[a]["st"] + np.clip(0.10 + q * X1[a], 0, 0.4) * stretch(SS[a], np.full(len(SS[a]["x"]), 0.5))[0])))
    say("  the shape of the star disc")
    for z in (0.05, 0.10, 0.20, -0.05, -0.10, -0.20): line(f"true discs wider by 10^({z:+.2f} x gas share) than measured", lambda a: dict(S=dict(SS[a], st=stretch(SS[a], 10 ** (z * SS[a]["x"]))[0])))
    for z in (0.10, -0.10): line(f"stars at the edge ring heavier by {z:+.2f} dex x gas share", lambda a: dict(S=st(a, np.where(edge[a], 10 ** (z * X1[a]), 1.0))))
    for z in (0.5, 0.8): line(f"a round bulge: stars' V^2 inside 1.5 disc lengths x {1 / z:.2f} in gas-poor", lambda a: dict(S=st(a, np.where((SS[a]["r"] < 1.5 * SS[a]["size"][:, None]) & (X1[a] < 0), 1 / z, 1.0))))
    line("dust: colour slope 0.826, the slope of the reddening line", lambda a: dict(S=st(a, SS[a]["fst"] ** ((0.826 - 0.755) / 0.4 if a == "fresh" else 0.0))))
    line("axis ratio above 0.4 where there is an image", lambda a: dict(k=~(SS[a]["ba"] <= 0.4))); line("axis ratio below 0.7 where there is an image", lambda a: dict(k=~(SS[a]["ba"] >= 0.7)))
if mode == "random":
    for lab, er in (("as used", {}), ("star masses 0.25", {0: 0.25}), ("gas 0.10", {1: 0.10}), ("gas 0.15", {1: 0.15}), ("star disc sizes 0.15", {2: 0.15}), ("distance 0.09", {3: 0.09}), ("distance 0.12", {3: 0.12}), ("gas 0.10 and distance 0.09", {1: 0.10, 3: 0.09}), ("no random errors in mass, size, distance", {0: 1e-3, 1: 1e-3, 2: 1e-3, 3: 1e-3})):
        fl = {a: worlds(E, S, draws(S, 2000, NW, tuple(er.get(j, v) for j, v in enumerate(ERR[a]))), a0) for a, S in SS.items()}; X = {(a, z): design(S["x"], S["mb"], 0.5, [L10(S["size"])] if z else None) for a, S in SS.items() for z in (False, True)}; F = {(a, z): huber(X[a, z], Cal(SS[a], SS[a]["i"], last[a], a0).miss(fl[a])[0])[:, 0].mean() for a, z in X}; v = {t: [one(a, size=z, false=F[a, z]) for a in SAM] for t, z in (("b", False), ("bs", True))}; o = {t: dict(J[t], v=float(np.dot(J[t]["w"], v[t]))) for t in v}; say(f"  random errors of single galaxies, {lab:42s}: false trends {F['SPARC', False]:+.3f} {F['fresh', False]:+.3f}; b {o['b']['v']:+.3f} ({o['b']['v'] / o['b']['err']:+.1f}), with size {o['bs']['v']:+.3f} ({o['bs']['v'] / o['bs']['err']:+.1f}) | {word(o['b'], o['bs'], v['b'])}")
if mode == "power":
    for lab, kw in (("law true", {}), ("gas without extra pull", dict(gas=0.0)), ("Moster halos", dict(halo="moster")), ("lensing halos", dict(halo="lensing"))):
        P = {t: [] for t in ("b", "bs")}
        for a in SAM:
            V = worlds(E, SS[a], draws(SS[a], 41 + len(a), 200), a0, **kw)
            for t, z in (("b", False), ("bs", True)): P[t].append(sl(E, SS[a], SS[a]["i"], last[a], dict(step=0.5, own=False), V, a0, z) - Rs[a][t]["false"])
        B = {t: np.dot(J[t]["w"], P[t]) for t in P}; ws = [word(dict(J["b"], v=x), dict(J["bs"], v=y), (p, q)) for x, y, p, q in zip(B["b"], B["bs"], *P["b"])]; say(f"  200 made-up pairs, {lab:24s}: joined b {B['b'].mean():+.3f}, scatter {B['b'].std():.3f}; " + ", ".join(f"{w} {ws.count(w) / 200:.2f}" for w in ("BREAKS", "STRAINED", "CANNOT TELL", "HOLDS")) + f"; as far below as the real one {np.mean(B['b'] <= J['b']['v']):.3f}")
    say("  the words under other readings of the error list:")
    def re(cut=(), own=None, indep=False):
        G = [{t: dict(R[t], sh={k: (0.0 if k in cut else v) for k, v in R[t]["sh"].items()}, own=R[t]["own"] if own is None else (sw[t] if own else 0.0)) for t in ("b", "bs")} for R in Rs.values()]
        for g in G:
            for t in g: g[t]["err"] = math.sqrt(g[t]["chance"] ** 2 + g[t]["own"] ** 2 + sum(v * v for v in g[t]["sh"].values()))
        j = {t: join(G, t) for t in ("b", "bs")}
        if indep: j = {t: dict(j[t], err=j[t]["plain"]) for t in j}
        return f"b {fmt(j['b'])}, with size {fmt(j['bs'])}, halos {j['b']['h']:+.3f}: {word(j['b'], j['bs'], [g['b']['v'] for g in G])}"
    for lab, kw in (("as graded", {}), ("without the one-sided entry (stars lighter at the edge)", dict(cut=("edge stars",))), ("samples independent", dict(indep=True)), ("image swap counted for both samples", dict(own=True)), ("no image swap", dict(own=False)), ("chance only", dict(cut=tuple(Rs["SPARC"]["b"]["sh"]), own=False))): say(f"    {lab:58s} {re(**kw)}")
if mode == "more":
    import meas as Z
    say("  which galaxies"); z61 = SS["fresh"]["zok"]; zl = load("zlight")["fresh"]
    line("t2's 61 fresh galaxies, but r discs", lambda a: dict(k=z61) if a == "fresh" else {}); line("the same 61, z discs", lambda a: dict(k=z61, S=dict(SS[a], st=zl["st"]), sz=zl["size"]) if a == "fresh" else {}); line("all fresh, z discs as they are, broken ones too", lambda a: dict(S=dict(SS[a], st=zl["st"]), sz=zl["size"]) if a == "fresh" else {}); line("fresh: WALLABY alone", lambda a: dict(k=SS[a]["src"] == "WALLABY") if a == "fresh" else {}); line("fresh: Apertif, z sound", lambda a: dict(k=z61 & (SS[a]["src"] == "Apertif")) if a == "fresh" else {}); line("fresh: Apertif, z broken (north)", lambda a: dict(k=~z61 & (SS[a]["src"] == "Apertif")) if a == "fresh" else {})
    M = E.P.meta(); eD = {"SPARC": np.array([M[str(n)]["eD"] / M[str(n)]["D"] / LN for n in SS["SPARC"]["n"]]), "fresh": np.hypot(0.03, 300 / (70 * SS["fresh"]["D"]) / LN)}
    say("  random distance errors, galaxy by galaxy: SPARC's own table; fresh 300 km/s of own motion over 70 km/s/Mpc, and 0.03. In dex, 16/50/84: " + ", ".join(a + " " + "/".join(f"{q:.3f}" for q in np.percentile(v, (16, 50, 84))) for a, v in eD.items()))
    def draw_each(S, sD, gas, T, seed, calm):
        """as draws, but every galaxy its own distance error; calm: no other noise from ring to ring than the listed errors"""
        d = draws(S, seed, T); rng = np.random.default_rng(seed + 1); n = len(sD); e0 = ERR[S["lab"]]; A = np.array([[1, 0, 0, 2], [0, 1, 0, 2], [0, 0, 1, 1.0]]); L = np.stack([L10(S["Ms"]), L10(S["Mg"]), L10(S["size"])], 1); Q = np.array([np.diag(np.array([e0[0], gas, e0[2], q]) ** 2) for q in sD]); C = np.cov(L.T) - np.mean([A @ q @ A.T for q in Q], 0); assert np.linalg.eigvalsh(C).min() > 0
        for a in range(n): K = Q[a] @ A.T @ np.linalg.inv(C + A @ Q[a] @ A.T); w, v = np.linalg.eigh(Q[a] - K @ A @ Q[a]); d["e"][:, a] = K @ (L[a] - L.mean(0)) + rng.normal(size=(T, 4)) @ (v * np.sqrt(np.maximum(w, 0))).T
        if calm: d["tilt"] *= 0; d["slow"] *= 0; d["ring"] *= 0
        return d
    spread = lambda X, y: 1.4826 * np.median(abs((r := y - np.einsum("nk,tk->tn", X, huber(X, y))) - np.median(r, 1, keepdims=True)), 1)
    for cap in (9, 0.12, 0.08):
        for gas in (0.05, 0.10):
            for calm in (False, True):
                F, sp = {}, {}
                for a, S in SS.items():
                    y = Cal(S, S["i"], last[a], a0).miss(worlds(E, S, draw_each(S, np.minimum(eD[a], cap), gas, 120, 71, calm), a0))[0]
                    for z in (False, True): X = design(S["x"], S["mb"], 0.5, [L10(S["size"])] if z else None); F[a, z] = huber(X, y)[:, 0].mean()
                    X = design(S["x"], S["mb"]); sp[a] = (spread(X, y).mean(), spread(X, Cal(S, S["i"], last[a], a0).miss(S["V"])[0])[0])
                v = {t: [one(a, size=z, false=F[a, z]) for a in SAM] for t, z in (("b", False), ("bs", True))}; o = {t: dict(J[t], v=float(np.dot(J[t]["w"], v[t]))) for t in v}; say(f"    distances {'as listed' if cap == 9 else f'at most {cap}'}, gas {gas:.2f}{', no warp, tilt or ring noise' if calm else '':30s}: false trends {F['SPARC', False]:+.3f} {F['fresh', False]:+.3f}; b {o['b']['v']:+.3f} ({o['b']['v'] / o['b']['err']:+.1f}), with size {o['bs']['v']:+.3f} ({o['bs']['v'] / o['bs']['err']:+.1f}) | {word(o['b'], o['bs'], v['b'])}; spread of edge misses made-up against real: SPARC {sp['SPARC'][0]:.3f} / {sp['SPARC'][1]:.3f}, fresh {sp['fresh'][0]:.3f} / {sp['fresh'][1]:.3f}")
    good = {"SPARC": eD["SPARC"] < 0.06}; say(f"  only SPARC galaxies with a listed distance error below 0.06 dex: {int(good['SPARC'].sum())}"); line("SPARC: good distances alone", lambda a: dict(k=good[a]) if a == "SPARC" else {}); line("SPARC: poor distances alone", lambda a: dict(k=~good[a]) if a == "SPARC" else {})
    say("  another way from ordinary matter to speed (not the lane's law)"); keep = Z.law2; Z.law2 = lambda b, r, a0: (lambda b: b / (1 - np.exp(-np.sqrt(np.maximum(b, 1e-3) / r / a0))))(np.maximum(b, 1.0)); Ls = {a: Lab(E, S, ft) for a, S in SS.items()}; line("1 / (1 - exp(-root)) form, made-up samples too"); Z.law2 = keep
if mode == "need":
    say("  how large must an ordinary fault be? Size q at which b comes to 3 and to 2 errors from zero, and the same for bs to 2 errors (the error kept as graded)")
    val = lambda f, q, t: float(np.dot(J[t]["w"], [one(a, size=t == "bs", **f(a, q)) for a in SAM]))
    for lab, f, hi in (("edge speeds of gas-rich discs too low, dex per factor ten", lambda a, q: dict(V=np.where(edge[a], SS[a]["V"] * 10 ** (q * X1[a]), SS[a]["V"])), 0.1), ("the same, SPARC only", lambda a, q: dict(V=np.where(edge[a], SS[a]["V"] * 10 ** (q * X1[a]), SS[a]["V"])) if a == "SPARC" else {}, 0.1), ("inner speeds too low, dex per factor ten LESS gas", lambda a, q: dict(V=np.where(ins[a], SS[a]["V"] * 10 ** (-q * X1[a]), SS[a]["V"])), 0.15), ("the same, fresh only", lambda a, q: dict(V=np.where(ins[a], SS[a]["V"] * 10 ** (-q * X1[a]), SS[a]["V"])) if a == "fresh" else {}, 0.3), ("true star discs narrower, dex per factor ten", lambda a, q: dict(S=dict(SS[a], st=stretch(SS[a], 10 ** (-q * SS[a]["x"]))[0])), 0.4), ("the same, SPARC only", lambda a, q: dict(S=dict(SS[a], st=stretch(SS[a], 10 ** (-q * SS[a]["x"]))[0])) if a == "SPARC" else {}, 0.4), ("stars' V^2 at the edge lower, dex per factor ten", lambda a, q: dict(S=st(a, np.where(edge[a], 10 ** (-q * X1[a]), 1.0))), 0.5), ("all gas too heavy, dex", lambda a, q: dict(S=dict(SS[a], gs=SS[a]["gs"] * 10 ** -q)), 0.6), ("gas too heavy in gas-rich discs, dex per factor ten", lambda a, q: dict(S=dict(SS[a], gs=SS[a]["gs"] * 10 ** (-q * X1[a]))), 0.6)):
        o = []
        for t, m in (("b", 3), ("b", 2), ("bs", 2)):
            z = lambda q: val(f, q, t) + m * J[t]["err"]
            if z(0) >= 0: o.append("already"); continue
            if z(hi) < 0: o.append(f"not by {hi}"); continue
            lo_, hi_ = 0.0, hi
            for _ in range(12): md = 0.5 * (lo_ + hi_); lo_, hi_ = (md, hi_) if z(md) < 0 else (lo_, md)
            o.append(f"{hi_:.3f}")
        say(f"    {lab:58s} b to 3: {o[0]}, b to 2: {o[1]}, bs to 2: {o[2]}")
save(f"attack_{mode}_{ft}")
