"""WFI5, after the main numbers. Part 1 was promised in the criteria (plain count of all targets less background); parts 2 to 4 are post hoc and set no word.
2: which share of UniverseMachine's orphans would give the sky's companions; 3: Simba by ring; 4: speeds with that share of orphans. Information only; kappa = 1/2, 5.41 and L* are FITTED."""
import json, os
import numpy as np, wfi5_lib as L, wfi5_main as M, wfi5_speeds as V
from scipy.stats import chi2 as CH
OUT = []; SM = L.SM


def say(t): print(t, flush=True); OUT.append(t)


f = lambda v: " ".join(f"{x:+.2f}" for x in v)


def plain(red, cl, rg):
    """ln (all targets less background) / (targets with a redshift within 1500 km/s, weighted), at least a magnitude fainter than the host; redraws of hosts"""
    a, b = np.zeros((2, 201))
    for si, s in enumerate(SM):
        H = M.SKY[s]; k = np.flatnonzero(H["iso"] & (H["red"] if red else True) & np.isin(3 * si + np.digitize(H["lm"], L.MB) - 1, cl)); m = np.vstack([np.ones(len(k)), np.random.default_rng([1, si]).poisson(1., (200, len(H["h"])))[:, k]]) * H["wh"][k]; a += m @ L.net(H["NA"][k])[:, rg].sum(1); b += m @ L.net(H["NM"][k])[:, rg].sum(1)
    v = np.log(np.maximum(a, 1e-9) / b); return v[0], v[1:].std()


if __name__ == "__main__":
    W = L.cached("world", L.world); M.W, M.CNT = W, {}; M.SKY = {s: L.cached("sky_" + s, None) for s in SM}; U = L.cached("um", L.um); M.SIM = dict(um=U, simba=L.cached("simba", L.simba)); o = M.BASE
    say("1. all targets less chance background over weighted count with redshifts (ln; 0 = the weights put everything back)")
    for nm, red in (("red", True), ("all", False)): say(f"  {nm}: " + "; ".join("{} {:+.2f} +- {:.2f}".format(z, *plain(red, list(cl), rg)) for z, (rg, cl) in M.ZR.items()) + " | by ring, all nine classes " + " ".join("{:+.2f}({:.2f})".format(*plain(red, list(range(9)), [r])) for r in range(5)) + " | by ring, above 11.2 " + " ".join("{:+.2f}({:.2f})".format(*plain(red, [2, 5, 8], [r])) for r in range(5)))
    B, N0 = M.simsum(o), M.simsum({**o, "drop": True}); say("2. share of UniverseMachine's net companions that are orphans, by ring (all hosts): " + "; ".join(f"{SM[i // 3]} {L.MB[i % 3]:.1f} " + " ".join(f"{x:.2f}" for x in 1 - N0[0, i, 0] / B[0, i, 0]) for i in range(9)))
    for c, nm in ((0, "all"), (1, "red")):
        A, N = M.skysum(o, None if c == 0 else True); y = A / N[..., None]; n0, b = N0[c], B[c]; j = 1 + np.arange(200) % 50; sg = np.sqrt(y[:, 1:].var(1) + n0[:, 1:].var(1)); g = np.linspace(-.5, 1.5, 401); w = lambda p, cl, rg: ((y[cl][:, 0][:, rg] - n0[cl][:, 0][:, rg] - p * (b - n0)[cl][:, 0][:, rg]) ** 2 / sg[cl][:, rg] ** 2).sum()
        def best(cl, rg): x = np.array([w(p, cl, rg) for p in g]); i = x.argmin(); q = g[x < x[i] + 1]; return g[i], (q[-1] - q[0]) / 2, x[i], len(cl) * len(rg) - 1
        nin = list(range(9)); light = [0, 1, 3, 4, 6, 7]
        for lb, cl, rg in (("all classes, all rings", nin, range(5)), ("all classes, 30-150 kpc", nin, range(3)), ("below 11.2, 30-150 kpc", light, range(3)), ("above 11.2, 30-150 kpc", [2, 5, 8], range(3)), ("above 11.2, all rings", [2, 5, 8], range(5))): v = best(cl, list(rg)); say(f"  {nm} hosts, {lb}: orphans kept {v[0]:.2f} +- {v[1]:.2f}, chi-square {v[2]:.1f} for {v[3]} (chance {CH.sf(v[2], v[3]):.3f}); with all kept {w(1., cl, list(rg)):.0f}")
        say(f"  {nm} hosts, by ring: " + " ".join("{:.2f}({:.2f})".format(*best(nin, [r])[:2]) for r in range(5)) + "; below 11.2 " + " ".join("{:.2f}({:.2f})".format(*best(light, [r])[:2]) for r in range(5)) + "; above 11.2 " + " ".join("{:.2f}({:.2f})".format(*best([2, 5, 8], [r])[:2]) for r in range(5)))
        if c == 0: keep = best(nin, [0, 1, 2])[0]
    X = M.simsum({**o, "which": "simba"}); say("3. ln sky / Simba by ring (all hosts; red hosts)"); da, dr = M.D(o, 0, X, per=True), M.D(o, 1, X, per=True); [say(f"  {SM[i // 3]:4s} {L.MB[i % 3]:.1f}: {f(da[i, 0])} (+- {f(da[i, 1:].std(0))}); red {f(dr[i, 0])}") for i in range(9)]
    z = M.D(o, 0, X); say("  all hosts: " + "; ".join(f"{k} {v[0]:+.3f} +- {v[1:].std():.3f}" for k, v in z.items()))
    g = np.random.default_rng(4); cm = np.vstack([np.ones(27), [np.bincount(g.integers(0, 27, 27), minlength=27) for _ in range(40)]]); rnd = np.random.default_rng(9).random(len(U["lm"])); Y = {k: [] for k in ("base", "kept", "none")}
    for s in SM:
        lm, _ = L.remap(U["lm"], U["V"], L.number(W, s, 2720.)); H = {k: 0. for k in Y}
        for n in range(2):
            t = V.table(U, lm, s, n)
            for k, q in (("base", np.ones(len(t[4]), bool)), ("kept", ~U["orph"][t[4]] | (rnd[t[4]] < keep)), ("none", ~U["orph"][t[4]])): u = t[6] & q; h = np.zeros((27, 3, V.NBIN)); np.add.at(h, (t[5][u], t[0][u], t[2][u]), 1.); H[k] = H[k] + h
        for k in Y: x = np.tensordot(cm, H[k], (1, 0)); Y[k].append(np.array([[V.width(x[d, i]) for i in range(3)] for d in range(41)]))
    for k, t in (("kept", f"{keep:.2f} of the orphans kept, drawn at random"), ("none", "no orphans")): d = 2 * (np.hstack(Y[k]) - np.hstack(Y["base"])); m = np.exp(d.mean(1)); say(f"4. simulation with {t}: pull read from speeds {m[0]:.3f} +- {m[1:].std():.3f} of the untouched one (mean of nine) | by class " + " ".join(f"{x:.2f}" for x in np.exp(d[0])))
    say("information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED"); open(os.path.join(L.HERE, "wfi5_after.out"), "w").write("\n".join(OUT) + "\n")
