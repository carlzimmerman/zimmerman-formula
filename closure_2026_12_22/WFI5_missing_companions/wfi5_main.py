"""WFI5 main: D = ln (companions on the sky / in the simulation) for red and for all isolated hosts, and what each cause changes. Information only; kappa = 1/2, 5.41 and L* are FITTED."""
import json, os, sys, time
import numpy as np, wfi5_lib as L
SM = L.SM; NB, NS, NM = 200, 50, 3; OUT = []; t0 = time.time(); ZR = {"IN": ([0, 1], range(9)), "HEAVY": ([0, 1, 2, 3, 4], (2, 5, 8)), "OUT": ([4], (0, 3, 6))}
BASE = dict(area=2720., hw=True, f0=False, iso="iso", margin=.15, link=None, cut60=False, scat=0., drop=False, which="um", isolate=True, cen=False)
ROWS = {"main": {}, "area 2600": dict(area=2600.), "area 3000": dict(area=3000.), "hosts not weighted": dict(hw=False), "DESI redshifts only": dict(f0=True), "from 60 kpc": dict(cut60=True), "isolation without margin": dict(iso="iso0", margin=0.), "red = heavy halo (link 0.45)": dict(link=.45)}


def say(t): print(t, flush=True); OUT.append(t)


def skysum(o, red, dm=None):
    """per class (9): weighted hosts, weighted net companions per ring; (1 + NB) draws"""
    A, N = [], []
    for si, s in enumerate(SM):
        H = SKY[s]; key = (s, o["f0"], dm)
        if key not in CNT:
            X = H if dm is None else {**H, **{k: H[k][(H["lmj"] - H["lm"][H["I"]] >= dm[0]) & (H["lmj"] - H["lm"][H["I"]] < dm[1])] for k in ("I", "R", "dv", "w", "f0j", "lmj")}}; CNT[key] = L.net(L.counts(X, f0=o["f0"]))
        u = H["ok"] if not o["isolate"] else H[o["iso"]]
        if red is not None: u = u & (H["red"] == red)
        if o["f0"]: u = u & H["f0"]
        k = np.flatnonzero(u); c = np.digitize(H["lm"][k], L.MB) - 1; w = H["wh"][k] if o["hw"] else np.ones(len(k)); M = np.vstack([np.ones(len(k)), np.random.default_rng([1, si]).poisson(1., (NB, len(H["h"])))[:, k]]) * w; K = CNT[key][k]
        for i in range(3): q = c == i; A.append(M[:, q] @ K[q]); N.append(M[:, q].sum(1))
    return np.array(A), np.array(N)                                # class x draw x ring; class x draw


def share_blue(o):
    out = {}
    for s in SM: H = SKY[s]; u = H[o["iso"]] if o["isolate"] else H["ok"]; u = u & H["f0"] if o["f0"] else u; w = H["wh"] if o["hw"] else np.ones(len(H["wh"])); b = np.digitize(H["lm"], L.BB) - 1; out[s] = np.array([(w * ~H["red"])[u & (b == i)].sum() / w[u & (b == i)].sum() for i in range(len(L.BB) - 1)])
    return out


def simsum(o, dm=None):
    """per class: mean net companions per host and ring for (all, red, blue) hosts; first real, then NS redraws of 27 parts of the box"""
    S = SIM[o["which"]]; sh = share_blue(o); R = np.zeros((3, 9, NS + 1, 5)); g = np.random.default_rng(2); cm = np.vstack([np.ones(27), [np.bincount(g.integers(0, 27, 27), minlength=27) for _ in range(NS)]])
    for si, s in enumerate(SM):
        T = np.zeros((3, 3, NS + 1, 5)); N = np.zeros((3, 3, NS + 1))
        for n in range(NM):
            lm = S["lm"] if not o["scat"] else S["lm"] + np.random.default_rng([8, n]).normal(0, o["scat"], len(S["lm"])); lm, _ = L.remap(lm, S["V"], L.number(W, s, o["area"]))
            for o1 in simdm(S, lm, s, n, o, dm):
                k = np.ones(len(o1["g"]), bool) if not o["cen"] else S["cen"][o1["g"]]; b = L.bluest(S, o1, sh[s], o["link"], n); c = np.digitize(o1["lm"], L.MB) - 1; M = cm[:, S["cell"][o1["g"]]]; K = L.net(o1["K"])
                for j, u in enumerate((k, k & ~b, k & b)):
                    for i in range(3): q = np.flatnonzero(u & (c == i)); T[j, i] += M[:, q] @ K[q]; N[j, i] += M[:, q].sum(1)
        R[:, 3 * si:3 * si + 3] = T / np.maximum(N, 1e-9)[..., None]
    return R


def simdm(S, lm, s, n, o, dm):
    if dm is None: return L.simsample(S, lm, s, seed=n, margin=o["margin"], isolate=o["isolate"], drop=S["orph"] if o["drop"] else None)
    a = L.simsample(S, lm, s, seed=n, margin=o["margin"], isolate=o["isolate"]); h = S["host"]                                        # companions in a range of star mass against the host
    for x, p in zip(a, S["P"]): d = lm[p["J"]] - lm[h[p["I"]]]; ms = np.random.default_rng([5, n]).random(len(lm)) < L.MEAS; rg = L.ringof(p["R"]); q = (rg >= 0) & (lm[p["J"]] >= L.LC[s]) & ms[p["J"]] & (d >= dm[0]) & (d < dm[1]); x["K"] = (np.bincount(p["I"][q] * 6 + rg[q], minlength=len(h) * 6).reshape(-1, 6) / L.MEAS)[x["u"]]
    return a


def D(o, col, Sm=None, dm=None, per=False):
    """ln sky / simulation in each zone, (NB + 1) paired draws; col 0 all, 1 red, 2 blue"""
    A, N = skysum(o, None if col == 0 else col == 1, dm); R = (simsum(o, dm) if Sm is None else Sm)[col]; j = np.r_[0, 1 + np.arange(NB) % NS]; E = R[:, j] * N[..., None]
    if per: return np.log(np.maximum(A, 1e-3) / np.maximum(E, 1e-3))
    z = {}
    for k, (rg, cl) in ZR.items(): rg = [r for r in rg if not (o["cut60"] and r == 0)]; z[k] = np.log(A[list(cl)][:, :, rg].sum((0, 2)) / E[list(cl)][:, :, rg].sum((0, 2)))
    return z


def a1(o, red, z):
    """companions the weights do not put back, ln (1 + T / N), from all targets"""
    rg, cl = ZR[z]; rg = [r for r in rg if not (o["cut60"] and r == 0)]; t, n = np.zeros((2, NB + 1))
    for si, s in enumerate(SM):
        H = SKY[s]; u = H[o["iso"]] & np.isin(3 * si + np.digitize(H["lm"], L.MB) - 1, list(cl)); u = u & H["red"] if red else u; u = u & H["f0"] if o["f0"] else u; k = np.flatnonzero(u); w = H["wh"][k] if o["hw"] else np.ones(len(k)); M = np.vstack([np.ones(len(k)), np.random.default_rng([1, si]).poisson(1., (NB, len(H["h"])))[:, k]]) * w; t += M @ L.net(H["T"][k])[:, rg].sum(1); n += M @ L.net(H["NM"][k])[:, rg].sum(1)
    return np.log(1 + t / n)


def slope(z, red=True):
    """-d ln N / d star mass (per dex) of the companions at the cut: numbers above the cut against above the cut + 0.1"""
    rg, cl = ZR[z]; a = np.zeros(2)
    for si, s in enumerate(SM):
        H = SKY[s]; u = H["iso"] & np.isin(3 * si + np.digitize(H["lm"], L.MB) - 1, list(cl)); u = u & H["red"] if red else u
        for i, d in enumerate((0., .1)): k = H["lmj"] >= L.LC[s] + d; X = {**H, **{q: H[q][k] for q in ("I", "R", "dv", "w", "f0j")}}; a[i] += (H["wh"][:, None] * L.net(L.counts(X)))[u][:, rg].sum()
    return -np.log(a[1] / a[0]) / .1


def word(sh, e):
    if sh >= .75 and sh - 2 * e > .5: return "EXPLAINS IT"
    if sh >= .15 and sh > 2 * e: return "EXPLAINS PART"
    return "DOES NOT" if sh + 2 * e < .25 else "CANNOT TELL"


if __name__ == "__main__":
    assert all(v for v in json.load(open(os.path.join(L.HERE, "wfi5_check.json"))).values()) or "force" in sys.argv; W = L.cached("world", L.world); SKY = {s: L.cached("sky_" + s, None) for s in SM}; SIM = dict(um=L.cached("um", L.um), simba=L.cached("simba", L.simba)); CNT = {}; KD = json.load(open(os.path.join(L.HERE, "wfi5_kids_real.json")))
    f = lambda v: " ".join(f"{x:+.2f}" for x in v); st = lambda x: (x[0], x[1:].std()); J = {}; sD = KD["hat red above 11.1"][0]; extra = np.sqrt(max(sD ** 2 - KD["um noise"] ** 2, 0.)); eN = KD["hat red above 11.1"][1] * sD / max(extra, .01); say(f"noise added to the simulation's star masses for cause f: {extra:.3f} +- {eN:.3f} dex (DESI {sD:.3f}, already in the simulation {KD['um noise']:.3f})"); bias = json.load(open(os.path.join(L.HERE, "wfi5_check_a1.json")))
    B = simsum(BASE)
    for c, nm in ((0, "all"), (1, "red"), (2, "blue")):
        d = D(BASE, c, B, per=True)
        for i in range(9): say(f"{nm:4s} {SM[i // 3]:4s} {L.MB[i % 3]:.1f}-{L.MB[i % 3 + 1]:.1f}: ln sky / UniverseMachine by ring {f(d[i, 0])} (+- {f(d[i, 1:].std(0))})")
    for rn, ch in ROWS.items():
        o = {**BASE, **ch}; Sm = B if rn == "main" else simsum(o); Dr, Da = D(o, 1, Sm), D(o, 0, Sm); b1 = D(o, 1, simsum({**o, "drop": True})); b2 = D({**o, "which": "simba"}, 1); fs = D(o, 1, simsum({**o, "scat": extra})) if extra else Dr; fh = D(o, 1, simsum({**o, "scat": extra + eN})) if extra else Dr; J[rn] = {}; say(f"== row: {rn}")
        for z in ("IN", "HEAVY", "OUT"):
            d, e = st(Dr[z]); da, ea = st(Da[z]); n0 = d > -.10 or d > -3 * e; say(f" {z}: D red {d:+.3f} +- {e:.3f}, D all {da:+.3f} +- {ea:.3f}" + (": nothing to explain" if n0 and z != "OUT" else ""))
            if z == "OUT": say(f"    without orphans {st(b1[z])[0]:+.3f}, Simba {b2[z][0]:+.3f} +- {b2[z][1:].std():.3f}, noisier star masses {fs[z][0]:+.3f}; all targets S(a1) {a1(o, True, z)[0]:+.3f} +- {a1(o, True, z)[1:].std():.3f}"); continue
            k = KD[f"red {z}" + ("60" if o["cut60"] else "")]; a = a1(o, True, z); al = slope(z); S = {}; P = {"a1": a, "b1": b1[z] - Dr[z], "b2": b2[z] - Dr[z], "f": fs[z] - Dr[z]}; q = lambda *x: float(np.sqrt(sum(y * y for y in x)))
            for nm, v in P.items(): S[nm] = [float(v[0]), q(v[1:].std(), bias[z] if nm == "a1" else 0, fh[z][0] - fs[z][0] if nm == "f" else 0)]
            S["a2"] = k["a2"]; S["a"] = [S["a1"][0] + S["a2"][0], q(S["a1"][1], S["a2"][1])]; S["d"] = [k["d"][0] * .4 * al, k["d"][1] * .4 * al]; T = {nm: [v[0] / -d, q(v[1] / d, v[0] * e / d ** 2)] for nm, v in S.items()}; r = 1 - Da[z] / Dr[z]; T["c"] = [float(r[0]), float(r[1:].std())]
            rr = 1 - sum(T[x][0] for x in "acdf"); er = q(*[T[x][1] for x in "acdf"]); bm = max(("b1", "b2"), key=lambda x: T[x][0]); T["e high"] = [rr, er]; T["e low"] = [rr - T[bm][0], q(er, T[bm][1])]; wd = {x: word(*T[x]) for x in "acdf"}; w1, w2 = word(*T["b1"]), word(*T["b2"]); wd["b"] = w1 if w1 == w2 else "CANNOT TELL"; lo = word(*T["e low"]); wd["e"] = lo if lo in ("EXPLAINS IT", "EXPLAINS PART") else "DOES NOT" if rr + 2 * er < .25 else "CANNOT TELL"
            J[rn][z] = dict(D=[d, e], Dall=[da, ea], S=S, share=T, word=wd, slope=al, void=bool(n0))
            for x in ("a1", "a2", "a", "b1", "b2", "c", "d", "f", "e high", "e low"): say(f"    {x:6s} S {S[x][0]:+.3f} +- {S[x][1]:.3f}; share {T[x][0]:+.2f} +- {T[x][1]:.2f}" if x in S else f"    {x:6s} share {T[x][0]:+.2f} +- {T[x][1]:.2f}")
            say("    words: " + "; ".join(f"({x}) {wd[x]}" for x in "abcdfe") + f"; b1 alone {w1}, b2 alone {w2}; slope of companions' numbers {al:.2f} per dex")
    say("== WORDS, main row; FRAGILE if a row changes them")
    for z in ("IN", "HEAVY"):
        for x in "abcdfe": ch = [f"{rn}: {J[rn][z]['word'][x]}" for rn in ROWS if J[rn][z]["word"][x] != J["main"][z]["word"][x] and not J[rn][z]["void"]]; say(f" {z} ({x}) {J['main'][z]['word'][x]}, share {J['main'][z]['share'].get(x, J['main'][z]['share']['e low'] if x == 'e' else J['main'][z]['share']['b1'])[0]:+.2f}" + (" [FRAGILE: " + "; ".join(ch) + "]" if ch else ""))
    say("== given without a word")
    o = {**BASE, "isolate": False}; X = simsum(o); a, b = D(o, 1, X), D(o, 0, X); say(" no isolation at all: " + "; ".join(f"{z} red {st(a[z])[0]:+.3f} +- {st(a[z])[1]:.3f}, all {st(b[z])[0]:+.3f} +- {st(b[z])[1]:.3f}" for z in ZR))
    o = {**BASE, "cen": True}; X = simsum(o); a, b = D(o, 1, X), D(o, 0, X); say(" simulated hosts that are centrals only: " + "; ".join(f"{z} red {a[z][0]:+.3f}, all {b[z][0]:+.3f}" for z in ZR))
    for dm in ((-.6, -.15), (-1.0, -.6), (-3., -1.0)): a, b = D(BASE, 1, dm=dm), D(BASE, 0, dm=dm); say(f" companions at {dm[0]:+.2f} to {dm[1]:+.2f} dex of the host's star mass: " + "; ".join(f"{z} red {st(a[z])[0]:+.3f} +- {st(a[z])[1]:.3f}, all {st(b[z])[0]:+.3f} +- {st(b[z])[1]:.3f}" for z in ZR))
    for s2 in (.10, .15, .20): X = simsum({**BASE, "scat": s2}); a, b = D(BASE, 1, X), D(BASE, 0, X); say(f" star masses in the simulation scattered by {s2:.2f} dex more: " + "; ".join(f"{z} red {a[z][0]:+.3f}, all {b[z][0]:+.3f}" for z in ZR))
    json.dump(J, open(os.path.join(L.HERE, "wfi5_main.json"), "w"), indent=0, default=float); say(f"{time.time() - t0:.0f} s; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED"); open(os.path.join(L.HERE, "wfi5_main.out"), "w").write("\n".join(OUT) + "\n")
