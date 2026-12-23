"""CNL1 blind, step 6: the simulated ladder and the planted ratio for every row that changes the estimator or the hosts, so that each row is graded with its own bias.
python3 -W ignore -B blind_rowsims.py <class> -> blind_rowsims_<class>.json/.out. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
from blind_lib import *; import blind_worlds as bw
from blind_lib import _bgint
V = {"as it is": {}, "50 to 300 kpc": dict(rlo=50.), "30 to 200 kpc": dict(rhi=200.), "window 1000 km/s": dict(win=1000.), "each host once": dict(once=True), "redshift below 0.10": dict(z=(0, .1)), "redshift above 0.10": dict(z=(.1, 1)), "background 1000 to 1500, k 2": dict(back="near", k=2.), "background 1500 to 3000, k 1.5": dict(back="wing", k=1.5), "background 1500 to 3000, k 2 (the plan's)": dict(back="wing", k=2.), "background moved by 6000, k 2": dict(back="far", k=2.), "rs x 0.7": dict(rsf=.7), "rs x 1.4": dict(rsf=1.4)}
def quick(P, tabs, rlo, rhi, rsf):
    """the main estimator without draws of hosts: same sums, taken over all hosts at once"""
    out = {"need": {f: [np.nan] * NR for f in tabs}, "sd": [np.nan] * NR}; one = np.ones((1, P.nh)); ir = {}; t = P.k ** 2 / (1 + P.k ** 2); wa, wb = P.hw[P.h], P.hw[P.bh]
    for g in range(3): n, b = counts(P, np.flatnonzero(GROUP == g), one); ir[g] = float(np.clip(fit_rs(n[0], b[0], .5) + np.log(rsf) / np.log(RS[1] / RS[0]), 0, len(RS) - 1.001))
    for q in range(NR):
        a = np.flatnonzero((P.rg == q) & (P.R >= rlo) & (P.R < rhi) & (P.v < P.win)); b = np.flatnonzero((P.brg == q) & (P.bR >= rlo) & (P.bR < rhi))
        if len(a) < 100: continue
        E = []
        for S in VG: u2 = (P.v[a] / S) ** 2; i0, i2 = _bgint(S, P.k, P.win); E.append((wa[a] * np.exp(-u2 / 2 / P.k ** 2) * (u2 - t)).sum() - (wb[b] * P.bl[b]).sum() * (i2 - t * i0))
        out["sd"][q] = float(root(np.array(E), VG)[0])
        for f, T in tabs.items():
            E = []; sa, sb = [[width(T, ir[GROUP[q]], l + n / np.log(10), R) for n in NG[::6]] for l, R in ((P.lm[a], P.R[a]), (P.blm[b], P.bR[b]))]
            for S, Sb in zip(np.exp(sa), np.exp(sb)): u2 = (P.v[a] / S) ** 2; i0, i2 = _bgint(Sb, P.k, P.win); E.append((wa[a] * np.exp(-u2 / 2 / P.k ** 2) * (u2 - t)).sum() - (wb[b] * P.bl[b] * (i2 - t * i0)).sum())
            out["need"][f][q] = float(np.exp(root(np.array(E), NG[::6])[0]))
    return out
def run(cl):
    S0 = bw.load(cl); tabs = {f: table(f) for f in FT}; out = {}; W = {"halos": (S0, None)}
    for f in FT: v, M, _, _ = bw.plant(S0, f, cl); W[f] = (bw.recount(S0, v), M)
    for nm, kw in V.items():
        for arm in ("fresh", "catalogue"):
            r = {}
            for w, (S, M) in W.items():
                T = S
                if "z" in kw: k = (S["h_z"] >= kw["z"][0]) & (S["h_z"] < kw["z"][1]); a = k[S["p_i"]]; T = {n: (y[a] if n.startswith("p_") else y) for n, y in S.items() if n != "cnt"}
                P = bw.build(T, arm, back=kw.get("back", "near"), k=kw.get("k", 1.5), win=kw.get("win", 1500.))
                if kw.get("once"): c = np.bincount(P.h[P.R < 300], minlength=P.nh) + np.bincount(P.bh[(P.bR < 300)], minlength=P.nh); P.hw = 1 / np.maximum(c, 1)
                m = quick(P, tabs if M is None else {w: tabs[w]}, kw.get("rlo", 30.), kw.get("rhi", 300.), kw.get("rsf", 1.))
                if M is None:
                    for f in FT: r["halos_" + f] = m["need"][f]
                    r["halos_sd"] = m["sd"]
                else: t = bw.truth(P, M); r[w] = [a / b for a, b in zip(m["need"][w], t)]
            out[f"{arm}|{nm}"] = r; print(cl, arm, nm, "ratio", np.round(r["canonical"], 2), "halos", np.round(r["halos_canonical"], 1), flush=True)
    return out
if __name__ == "__main__": cl = int(sys.argv[1]); json.dump(run(cl), open(os.path.join(HERE, f"blind_rowsims_{cl}.json"), "w"), indent=1)
