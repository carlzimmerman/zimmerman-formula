"""WFI5 checks 1 to 3, before the real read. Information only; kappa = 1/2, 5.41 and L* are FITTED."""
import json, os
import numpy as np, wfi5_lib as L
OUT = []; RNG = np.random.default_rng(11)
A8 = np.array([-.10, -.06, -.40, -.07, -.13, -.51, -.11, -.23, -.52])


def say(t): print(t, flush=True); OUT.append(t)


def zone(T, N, w, lab, n=200, r=2):
    """ln (1 + net T / net N), 30 to 100 kpc (r = 2) or 500 (r = 5), hosts lab, redrawn"""
    f = lambda m: np.log(1 + (m[:, None] * L.net(T))[:, :r].sum() / (m[:, None] * L.net(N))[:, :r].sum())
    k = np.flatnonzero(lab); T, N, w = T[k], N[k], w[k]; b = [f(w * RNG.poisson(1., len(k))) for _ in range(n)]; return f(w), np.std(b)


def fake(W, P, plant):
    """real measured galaxies only; a part of them marked 'no redshift' by the real share at their crowding and brightness; plant: extra share lost among companions inside 100 kpc of hosts"""
    k = np.flatnonzero(W["ms"]); V = {a: b[k] for a, b in W.items()}; V["ms"] = RNG.random(len(k)) < L.own(V, P, np.arange(len(k)))
    if plant:
        h = np.flatnonzero((V["z"] > .02) & (V["z"] < .2) & (V["lm"] >= 10.6) & (V["lm"] < 11.7)); DA = L.DC(V["z"][h]) / (1 + V["z"][h]) * 1e3
        i, j = L.flat(L.cKDTree(V["X"]).query_ball_point(V["X"][h], 2 * np.sin(100 / DA / 2), workers=3), 0); c = (j != h[i]) & (np.abs(L.C * (V["z"][j] - V["z"][h[i]]) / (1 + V["z"][h[i]])) < 1500); m = np.unique(j[c]); V["ms"][m[RNG.random(len(m)) < plant]] = False
    return V


if __name__ == "__main__":
    W = L.cached("world", L.world); P = L.cached("ptab", lambda: L.ptable(W)); ok = {}
    S = {s: L.cached("sky_" + s, lambda: L.sky(W, P, s)) for s in L.SM}
    U = L.cached("um", L.um); U0 = dict(U, P=[dict(p, R=p["R"] / L.CONV) for p in U["P"]], V=U["V"] / L.CONV ** 3); d = []
    for s in L.SM:                                                  # check 1: WFI2's own settings (no conversion, hosts not weighted, no rule for unmeasured brighter neighbours in the box)
        lm, _ = L.remap(U0["lm"], U0["V"], L.number(W, s, 2720.)); o = sum([L.simsample(U0, lm, s, veto=False, seed=i) for i in range(3)], []); K = L.net(L.counts(S[s], key="w2")).sum(1); m = np.concatenate([x["lm"] for x in o]); k = np.concatenate([L.net(x["K"]).sum(1) for x in o])
        for a, b in zip(L.MB[:-1], L.MB[1:]): h = S[s]["iso"] & (S[s]["lm"] >= a) & (S[s]["lm"] < b); d.append(np.log(K[h].mean() / k[(m >= a) & (m < b)].mean()))
    d = np.array(d); ok[1] = bool(np.abs(d - A8).max() < .05); say("check 1, ln company sky less simulation with WFI2's settings: " + " ".join(f"{x:+.2f}" for x in d) + " | WFI2 A8 " + " ".join(f"{x:+.2f}" for x in A8) + f" | largest difference {np.abs(d - A8).max():.3f}: " + ("PASS" if ok[1] else "FAIL"))
    r = []
    for plant in (0., .15):                                         # check 2, three made-up skies each
        X = []
        for n in range(3): V = fake(W, P, plant); Q = L.ptable(V, seed=3 + n); x = [L.sky(V, Q, s) for s in L.SM]; c = lambda k: np.concatenate([y[k] for y in x]); X.append(zone(c("T"), c("NM"), c("wh"), c("iso")) + zone(c("T"), c("NM"), c("wh"), c("iso") & c("red")) + zone(c("T"), c("NM"), c("wh"), c("iso") & c("red") & (c("lm") >= 11.2), r=5))
        X = np.array(X); left = left if plant else dict(IN=float(np.hypot(X[:, 2].mean(), 0)), HEAVY=float(np.hypot(X[:, 4].mean(), 0))); v, vr = X[:, 0].mean(), X[:, 2].mean(); e, er = X[:, 1].mean() / 3 ** .5, X[:, 3].mean() / 3 ** .5; want = -np.log(1 - plant); g = abs(v - want) < 2 * e; r.append(g)
        say(f"check 2, planted loss {plant:.2f}: S(a1), mean of three, all hosts {v:+.3f} +- {e:.3f} (single " + " ".join(f"{q:+.3f}" for q in X[:, 0]) + f"), red {vr:+.3f} +- {er:.3f}, heavy red 30 to 500 kpc {X[:, 4].mean():+.3f}; wanted {want:+.3f}: " + ("PASS" if g else "FAIL"))
    ok[2] = bool(all(r)); a, b = 0., 0.
    for s in L.SM: Z = L.sky(W, P, s, zswap=7); q = S[s]["iso"]; u = Z["ok"] & q & (np.abs(Z["z"] - S[s]["z"]) > .012); a += L.net(L.counts(Z))[u].sum(); b += L.net(L.counts(S[s]))[q].sum()
    ok[3] = bool(abs(a / b) < .05); say(f"check 3, hosts' redshifts swapped: companions {a / b:+.3f} of the real number: " + ("PASS" if ok[3] else "FAIL"))
    json.dump(left, open(os.path.join(L.HERE, "wfi5_check_a1.json"), "w")); json.dump(ok, open(os.path.join(L.HERE, "wfi5_check.json"), "w")); open(os.path.join(L.HERE, "wfi5_check.out"), "w").write("\n".join(OUT) + "\n")
