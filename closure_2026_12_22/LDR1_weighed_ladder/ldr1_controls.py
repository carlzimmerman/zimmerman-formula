#!/usr/bin/env python3
"""LDR1 known answers before any real speed (FROZEN_CRITERIA.md). python3 -W ignore -B ldr1_controls.py mock <bin> | shift | weigh -> tmp/*.json. Mocks use real hosts and pair places, never a real speed. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from ldr1_core import *; TMP = os.path.join(HL, "tmp"); os.makedirs(TMP, exist_ok=True); FLOOR = np.interp(ED[:-1], [30, 100, 200, 370], [.12, .3, .5, .65])
def plant(S, sel, N, rng, foot="canonical"):
    """speeds drawn from the law with N star masses over an assumed floor (not read from the data)"""
    k = np.flatnonzero(sel[S["i"]]); i, R = S["i"][k], S["R"][k]; lm = S["lm"][i]; r = np.clip(np.searchsorted(ED, R, side="right") - 1, 0, 9); nh = np.bincount(i, minlength=len(S["ok"])); w = 1 / nh[i]; n = np.bincount(r, w, 10) * (1 - FLOOR); npf = nprof(n, ED); q = np.quantile(lm, np.linspace(0, 1, 9)); il = np.clip(np.searchsorted(q[1:-1], lm), 0, 7); s = np.zeros(len(R))
    for t in range(8):
        u = il == t
        if u.any(): s[u] = np.interp(np.log(R[u]), np.log(SX), slos(a_law(N * 10 ** lm[u].mean(), 0., A0[foot]), npf, 0.))
    v = np.full(len(S["i"]), np.nan); d = rng.standard_normal(len(R)) * s; bad = np.abs(d) > 2000; d[bad] = 0; fl = rng.random(len(R)) < FLOOR[r]; v[k] = np.where(fl, rng.uniform(-2000, 2000, len(R)), d); return v
if __name__ == "__main__":
    w = sys.argv[1]
    if w == "mock":
        b = int(sys.argv[2]); sd = int(sys.argv[3]); c, p, h = data(); p["dv"] = np.where(np.isfinite(p["dv"]), p["dv"], 0); S = pick(c, p, h); sel = bins(S)[b]; S["dv"] = np.zeros(len(S["dv"])); rng = np.random.default_rng(100 * sd + b); NT = (2., 5.)[b % 2]; r = []
        for m in range(45): o = need(S, sel, seed=m, nb=50, full=False, dv=plant(S, sel, NT, rng)); l = np.log(o["N"]); r.append([l[0, 0] - np.log(NT), l[1:, 0].std(), l[0, 1] - l[0, 0], o["C"][0]])
        r = np.array(r); d = dict(raw=r[:, :2].tolist(), bin=b, N=NT, hosts=o["hosts"], pairs=o["pairs"], bias=float(r[:, 0].mean()), err=float(r[:, 1].mean()), scatter=float(r[:, 0].std()), cover=float(np.mean(np.abs(r[:, 0]) < r[:, 1])), foot=float(r[:, 2].mean())); json.dump(d, open(os.path.join(TMP, f"mock_{b}_{sd}.json"), "w")); print(f"KA2 bin {BINS[b]:.1f}-{BINS[b + 1]:.1f}: hosts {d['hosts']:,}, pairs {d['pairs']:,}; planted N {NT}, back {np.exp(d['bias']):.3f} of it, error {d['err']:.3f}, scatter {d['scatter']:.3f}, covers {d['cover']:.2f}", flush=True)
    if w == "shift":
        c, p, h = data(shift=True); _, pb, _ = data(); S = pick(c, p, h, pb=pb); o = []
        for b, sel in enumerate(bins(S)):
            k = sel[S["i"]] & (S["R"] < 300); i = S["i"][k]; V = Vh(S["lm"][i], "canonical"); dv = S["dv"][k]; nh = np.bincount(i, minlength=len(S["ok"])); H = np.unique(i); pos = np.searchsorted(H, i); rng = np.random.default_rng(b); M = np.array([np.ones(len(H))] + [np.bincount(rng.integers(0, len(H), len(H)), minlength=len(H)) for _ in range(100)]); wt = M[:, pos] / nh[i]; wt *= len(i) / wt.sum(1, keepdims=True); f = []
            A = ratios(dv / V, V, 2000., np.array([1.0]))          # share of a companion-like Gaussian (width 1 Vh) allowed to be negative: linear estimate
            x = A[:, 0]; g = x - 1; est = (wt @ g) / (wt @ (g * g)); o.append([len(H), int(k.sum()), float(est[0]), float(est[1:].std())]); print(f"KA3 bin {BINS[b]:.1f}-{BINS[b + 1]:.1f}: hosts moved by 6000 km/s, pairs {k.sum():,}, share of a companion-like Gaussian {est[0]:+.3f} +- {est[1:].std():.3f}: {'PASS' if abs(est[0]) < 3 * est[1:].std() else 'FAIL'}", flush=True)
        json.dump(o, open(os.path.join(TMP, "shift.json"), "w"))
    if w == "weigh":                                             # weighed stars per bin (no companion speed)
        c, p, h = data(); S = pick(c, p, h); has = np.zeros(len(S["ok"]), bool); has[S["i"]] = True; H = [np.flatnonzero(x & has) for x in bins(S)]; o = dict(hosts=[len(x) for x in H], lm=[float(S["lm"][x].mean()) for x in H], S=[float(S["S"][x].mean()) for x in H])
        print("hosts with companions per bin", o["hosts"], "mean log star mass", np.round(o["lm"], 3).tolist(), "mean Sigma_Re", np.round(10 ** np.array(o["S"])).tolist())
        for f in FT:
            for nm, a in (("main", {}), ("no scale correction", dict(corr=False)), ("bin's own galaxies", dict(own=True)), ("JAM 2", dict(tb=2)), ("JAM 5", dict(tb=5)), ("flag 0 only", dict(f0=True))): W = weighed(f, S, H, lw=h["lmw"], **a); o[f"{f}|{nm}"] = W.tolist(); print(f"[{f}] W {nm}: " + "  ".join(f"{a_:.2f} +- {b_:.2f}" for a_, b_ in zip(W[0], np.nanstd(W[1:], 0))), flush=True)
        u = [np.flatnonzero(S["ok"] & S["red"] & has & (S["lm"] >= 10.9) & (S["lm"] < 11.3))]; W = weighed("canonical", S, u, corr=False, lw=h["lmw"], nb=2); print(f"this lane's weighing on lone red hosts of 10.9 to 11.3, uncorrected: {W[0, 0]:.2f} (KND1, its own mix of hosts, 2.05)"); json.dump(o, open(os.path.join(TMP, "weigh.json"), "w"))
