"""TNG1B, second part, after the fact, no vote: t read WITHOUT any velocity of a centre. Satellites of one group against the mean of the others of that group; the scatter of that mean is taken off.
UM's sky at (q, t): lost galaxies exist with chance q(d) and move at t, also when they are among the others; its groups are weighted so that the number of satellites per group is spread as in the gas simulation.
  python3 -W ignore -B tng1b_free.py planted     planted t of 0.6 and 1.3, one half of UM against the other
  python3 -W ignore -B tng1b_free.py real        TNG300 (listed velocities, one output)
  python3 -W ignore -B tng1b_free.py compare     the same groups with and without the mended centre, both outputs
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from tng1b_mend import *
import json
TG = np.array([-.5, 1., 2.5]); FINE = np.round(np.arange(-.5, 2.5001, .01), 2); NE = np.array([3, 4, 5, 6, 8, 11, 16, 26, 51, 100000])
LG = []
def P(s=""): print(s, flush=True); LG.append(s)


def um_w():
    """UM's table with the velocity of each satellite against its centre, over V200"""
    p = BIG + "/um_w.npy"; U = um()
    if not os.path.exists(p):
        b = np.load(EXT + "/ktp1/sc/simbase.npz"); V, X = b["V"].astype(float), b["P"].astype(float); _, i = cKDTree(X).query(U["P"] * UB); hs = U["host"]; D = X[i] - X[hs]; D -= UB * np.round(D / UB); D *= 1e3 * UA / UH
        w = (V[i] - V[hs] + hub(UH, UOM, UA) * D) / np.sqrt(G * 10 ** U["lM"] / (U["d"] / U["x"]))[:, None]; assert np.allclose((w ** 2).sum(1) / 3, U["vv"], rtol=1e-3); np.save(p, w)
    U["w"] = np.load(p); return U


def groups(T, live, need):
    """satellites of class A that exist, in groups of at least `need`: their rows, group number, number per group"""
    i = np.flatnonzero(cls(T, "A") & live); _, g, n = np.unique(T["host"][i], return_inverse=True, return_counts=True); k = n[g] >= need; return i[k], g[k], n[g][k]


def spread(w, g, n, centre=False):
    """one-direction mean square of each satellite against the mean of the others (their scatter over their number taken off), in V200^2"""
    if centre: return (w ** 2).sum(1) / 3
    S1 = np.stack([np.bincount(g, w[:, j]) for j in range(3)], 1)[g]; S2 = np.bincount(g, (w ** 2).sum(1))[g]; m = n - 1.; mean = (S1 - w) / m[:, None]; var = (S2 - (w ** 2).sum(1) - m * (mean ** 2).sum(1)) / (m - 1); return (((w - mean) ** 2).sum(1) - var / m) / 3


def side(T, c, live, need, rm=None, w=None, centre=False):
    """per bin and room: number and sum of (spread over the circular speed at the place, squared), and per step of group size"""
    i, g, n = groups(T, live, need); u = spread(T["w"][i] if w is None else w[i], g, n, centre) * T["u2"][i] / T["vv"][i]; k = cls(T, c)[i]; b = np.digitize(T["x"][i], EDGE) - 1; r = rooms(T["P"][i]) if rm is None else rm[i]; s = np.digitize(n, NE) - 1; ix = ((b * 27 + r) * (len(NE) - 1) + s)[k]; sh = (NB, 27, len(NE) - 1); f = lambda v: np.bincount(ix, v, NB * 27 * (len(NE) - 1)).reshape(sh); return f(np.ones(k.sum())), f(u[k])


def sky(U, c, need, draws, keep=None, centre=False, t=TG, seed=100):
    """UM's sums for each t, mean over draws of which lost ones exist: (draws, t, bins, rooms, sizes)"""
    N, Q = [], []; f = np.where(U["lost"], factor(U), 0.); q = np.where(U["lost"], qnum("main", U["d"]), 1.); keep = np.ones(len(q), bool) if keep is None else keep
    for s in range(draws):
        live = keep & (np.random.default_rng(seed + s).random(len(q)) < q); a = [side(U, c, live, need, w=U["w"] * (1 + x * f)[:, None], centre=centre) for x in t]; N.append([y[0] for y in a]); Q.append([y[1] for y in a])
    return np.array(N).sum(0), np.array(Q).sum(0)


def lnm(N, Q, target):
    """ln s per bin of the model; N, Q (t, bins, rooms or 1, sizes); groups weighted so that the sizes of the class are spread as in target (sizes)"""
    a = N.sum(1, keepdims=True); W = np.divide(target / target.sum(), a / a.sum(-1, keepdims=True), out=np.zeros(a.shape), where=a > 0); return .5 * np.log((W * Q).sum(-1) / (W * N).sum(-1))


def fine(m):
    """bins x t on the fine grid: every velocity is linear in t, so the mean square is a parabola in t and three values of t give it exactly"""
    return np.stack([.5 * np.log(np.polyval(np.polyfit(TG, np.exp(2 * r), 2), FINE)) for r in m])


def read(n, u, N, Q, prior=.05, err=True):
    """t of a gas side (n, u: bins, rooms, sizes) against UM (N, Q: t, bins, rooms, sizes)"""
    y, J = .5 * np.log(u.sum((1, 2)) / n.sum((1, 2))), .5 * np.log(lno(u.sum(2)) / lno(n.sum(2))); e = np.maximum(jk(J), 1 / np.sqrt(6 * n.sum((1, 2)))); tg = n.sum((0, 1)); m = lnm(N.sum(2, keepdims=True), Q.sum(2, keepdims=True), tg)[..., 0].T; F = fine(m); t, K, X = best(y, F, e, prior, FINE)
    out = dict(t=t, K=K, chi2=X, y=y, e=e, n=n.sum((1, 2)), m=F, edge=bool(t <= FINE[0] or t >= FINE[-1]))
    if err:
        tS = [best(J[:, i], F, e, prior, FINE)[0] for i in range(27)]; eS = float(jk(tS)); mj = lnm(N.sum(2, keepdims=True) - N, Q.sum(2, keepdims=True) - Q, tg); tU = [best(y, fine(mj[:, :, i].T), e, prior, FINE)[0] for i in range(27)]; eU = float(jk(tU)); out.update(eS=eS, eU=eU, err=math.hypot(eS, eU), tS=np.array(tS), tU=np.array(tU))
    return out


if __name__ == "__main__":
    md = sys.argv[1]; U = um_w()
    if md == "planted":
        O = {}; P("planted t, one half of UM (its volume is 0.90 of TNG300's) as the gas simulation, the other half as the sky it is read against; 3 cuts, both ways, 4 draws of which lost ones exist: 24 readings"); f = np.where(U["lost"], factor(U), 0.); q = np.where(U["lost"], qnum("main", U["d"]), 1.)
        for need in (3, 5):
            for c in "PAF":
                R = {.6: [], 1.3: []}
                for h in range(3):
                    sd = U["P"][:, h] >= .5
                    for a in (False, True):
                        N, Q = sky(U, c, need, 4, keep=sd != a)
                        for T0_ in R:
                            for s in range(4):
                                live = (sd == a) & (np.random.default_rng(900 + s).random(len(q)) < q); X = dict(U); PP = U["P"].copy(); PP[:, h] = (PP[:, h] * 2) % 1.; X["P"] = PP; n, u = side(X, c, live, need, w=U["w"] * (1 + T0_ * f)[:, None]); R[T0_].append(read(n, u, N, Q, err=False)["t"])
                for T0_ in R: v = np.array(R[T0_]); O[f"{need}|{c}|{T0_}"] = [v.mean(), v.std(ddof=1)]; P(f"   groups of at least {need}, class {c}: planted {T0_:.1f}, back {v.mean():.2f}, scatter {v.std(ddof=1):.2f}, at the edge {int(((v <= -.5) | (v >= 2.5)).sum())} of 24")
        json.dump(O, open(BIG + "/free_planted.json", "w"), indent=0, default=float)
    if md == "real":
        PL = json.load(open(BIG + "/free_planted.json")); O = {}; TA = {k: tng(f"TNG300-1_{k}") for k in (84, 78, 99)}; ME = pair(84, 85, one=True)
        for need in (3, 5):
            for c in "PAF":
                N, Q = sky(U, c, need, 8); Nc, Qc = sky(U, c, need, 8, centre=True)
                for k in (84, 78, 99):
                    T = TA[k]; all_ = np.ones(len(T["x"]), bool); r = read(*side(T, c, all_, need), N, Q); sc = PL[f"{need}|{c}|{1.3 if r['t'] > .95 else .6}"][1]; er = max(r["err"], sc); O[f"{need}|{c}|{k}"] = dict(t=r["t"], err=er); j = [int(np.abs(FINE - x).argmin()) for x in (0., 1., r["t"])]
                    P(f"groups of at least {need}, class {c}, output {k}: t {r['t']:.2f} +- {er:.2f} (rooms {r['eS']:.2f}, UM {r['eU']:.2f}, planted halves {sc:.2f}), common factor {math.exp(r['K']):.3f}, chi-square {r['chi2']:.1f}" + (" AT THE EDGE" if r["edge"] else "") + (f"\n     n {r['n'].astype(int).tolist()}; s {f3(np.exp(r['y']))} +- {f3(np.exp(r['y']) * r['e'])}; UM at t 0 | 1 | best: " + " | ".join(f3(np.exp(r["m"][:, i])) for i in j) if k == 84 else ""))
                M = {x: v[:len(v) // 2] if hasattr(v, "shape") and x not in ("slosh", "lMc", "g") else v for x, v in ME.items()}; r = read(*side(M, c, np.ones(len(M["x"]), bool), need, centre=True), Nc, Qc); P(f"     the same groups against the mended centre (output 84): t {r['t']:.2f} +- {r['err']:.2f}, common factor {math.exp(r['K']):.3f}, chi-square {r['chi2']:.1f}; s {f3(np.exp(r['y']))}"); O[f"{need}|{c}|mended"] = dict(t=r["t"], err=r["err"])
                SI = simba(500); al_ = np.ones(len(SI["x"]), bool); r, r2 = read(*side(SI, c, al_, need), N, Q), read(*side(SI, c, al_, need, centre=True), Nc, Qc); O[f"{need}|{c}|simba"] = [r["t"], r["err"], r2["t"], r2["err"]]; P(f"     Simba, where the centre's velocity is the galaxy's: without the centre t {r['t']:.2f} +- {r['err']:.2f} (factor {math.exp(r['K']):.3f}), the same groups against the centre {r2['t']:.2f} +- {r2['err']:.2f} (factor {math.exp(r2['K']):.3f}); n {r['n'].astype(int).tolist()}")
        json.dump(O, open(BIG + "/free_real.json", "w"), indent=0, default=float)
    if md == "compare":
        PL = json.load(open(BIG + "/free_planted.json")); O = {}; half = lambda T, h: {x: (v[:len(v) // 2] if h == 0 else v[len(v) // 2:]) if hasattr(v, "shape") and x not in ("slosh", "lMc", "g") else v for x, v in T.items()}
        L, W_ = pair(84, 85), pair(84, 85, sat="way"); P("class P, the same groups read without and with the centre; differences with their own error (the same rooms left out on both sides)")
        def two(T, c, need, centre, hs=(0, 1)): a = [side(X, c, np.ones(len(X["x"]), bool), need, centre=centre) for X in (half(T, h) for h in hs)]; return sum(x[0] for x in a) / len(a), sum(x[1] for x in a) / len(a)
        for c in "PAF":
            for need in (3, 5):
                N, Q = sky(U, c, need, 8); Nc, Qc = sky(U, c, need, 8, centre=True); R = {"no centre, listed, output 84": read(*two(L, c, need, False, (0,)), N, Q), "no centre, listed, both outputs": read(*two(L, c, need, False), N, Q), "no centre, core's way, both": read(*two(W_, c, need, False), N, Q), "mended centre, listed, output 84": read(*two(L, c, need, True, (0,)), Nc, Qc), "mended centre, listed, both": read(*two(L, c, need, True), Nc, Qc), "mended centre, core's way, both": read(*two(W_, c, need, True), Nc, Qc)}
                P(f"groups of at least {need}, class {c}"); sc = max(PL[f"{need}|{c}|0.6"][1], PL[f"{need}|{c}|1.3"][1])
                for n, x in R.items(): O[f"{need}|{c}|{n}"] = dict(t=x["t"], err=max(x["err"], sc)); P(f"   {n:34s} t {x['t']:.2f} +- {max(x['err'], sc):.2f}, common factor {math.exp(x['K']):.3f}, chi-square {x['chi2']:.1f}, s {f3(np.exp(x['y']))}")
                for a, b in (("mended centre, listed, both", "no centre, listed, both outputs"), ("mended centre, core's way, both", "no centre, core's way, both")): d = R[a]["t"] - R[b]["t"]; ed = math.hypot(jk(R[a]["tS"] - R[b]["tS"]), jk(R[a]["tU"] - R[b]["tU"])); P(f"   {a} less the same without the centre: {d:+.2f} +- {ed:.2f}"); O[f"{need}|{c}|diff {a}"] = [d, ed]
                a, b = R["mended centre, listed, both"], R["no centre, listed, both outputs"]; cm = lambda p, q: f3(np.sqrt(np.maximum(np.exp(2 * p) - np.exp(2 * q), 0)), 2); P("   the centre's own part, over the circular speed at the place, by bin: TNG " + cm(a["y"], b["y"]) + "; UM at t 0 | 0.5 | 1: " + " | ".join(cm(a["m"][:, int(np.abs(FINE - x).argmin())], b["m"][:, int(np.abs(FINE - x).argmin())]) for x in (0., .5, 1.)))
                SI = simba(500); al_ = np.ones(len(SI["x"]), bool); ya, yb = [read(*side(SI, c, al_, need, centre=z_), *w_, err=False)["y"] for z_, w_ in ((True, (Nc, Qc)), (False, (N, Q)))]; P("      Simba (few): " + cm(ya, yb))
        json.dump(O, open(BIG + "/free_compare.json", "w"), indent=0, default=float)
    P("TNG1B; after the fact, no vote; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + f"/tng1b_free_{md}.out", "w").write("\n".join(LG) + "\n")
