#!/usr/bin/env python3
"""LDR3 halo-line check, step 3: the lane's simulated sample with its halos turned to each published halo mass - star mass relation. Hosts of UniverseMachine are weighted by exp(A x + B x^2), x = log halo mass, per 0.1 dex of star mass, so that the galaxies the source stands for (all quenched centrals; or isolated ones, taken as lonely by 0.7 dex) get the source's mean mass, and its spread where it has one. The chance to be lonely and to show a companion, and the companions' real motions, stay the simulation's. 'As if lonely': the source's relation put on the lonely galaxies themselves, with no correction. python3 -W ignore -B hl_step3_sources.py <part of 3> | join -> hl_step3_sources.out. No real companion speed. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from hl_nfw import *; from hl_sources import *; OUT_ = lambda n: os.path.join(CA, "s3_" + "".join(c if c.isalnum() else "_" for c in n) + ".json")
def parents():
    u = dict(np.load(os.path.join(CA, "um_0.npz"))); lone = np.mean([np.load(simname("B", x, 0.))["lone"] for x in range(3)], 0); iso7 = np.mean([np.load(os.path.join(T3, f"sim_B_{x}_0_2650_-11_iso0.7.npz"))["lone"] for x in range(3)], 0); return u["lm"], u["mv"].astype(float), dict(centrals=u["cen"] * 1., isolated=iso7, lonely=lone)
def cases():
    lm, mv, w = parents(); S = sources(); b = binof(lm); per = lambda x, w: np.array([np.average(x[k], weights=w[k]) if (k := (b == q) & (w > 0)).sum() > 8 else np.nan for q in range(len(LBM))]); ml = lambda w: per(mv, w); sd = lambda w: np.sqrt(per(mv ** 2, w) - per(mv, w) ** 2); fill = lambda v: np.interp(LBM, LBM[np.isfinite(v)], v[np.isfinite(v)])
    o = {"UniverseMachine itself (control)": dict(t=fill(ml(w["centrals"])), kind="log", of="centrals", sd=None)}; C = np.load(os.path.join(CA, "simba_centrals.npz")); q = C["q"]; e = np.arange(10.2, 11.91, .2); z = [(C["lm"][k].mean(), C["mv"][k].mean(), C["mv"][k].std(), k.sum()) for x, y in zip(e[:-1], e[1:]) if (k := q & (C["lm"] >= x) & (C["lm"] < y)).sum() > 8]; z = np.array(z); o["Simba, quenched centrals"] = dict(t=at_bins(dict(x=z[:, 0], y=z[:, 1])), kind="log", of="centrals", sd=np.interp(LBM, z[:, 0], z[:, 2]), e=np.interp(LBM, z[:, 0], z[:, 2] / np.sqrt(z[:, 3])))
    for n, s in S.items(): o[n] = dict(t=at_bins(s), kind=s["kind"], of=s["of"], sd=None, src=s)
    for n in ("Zu & Mandelbaum 2016 halo model, red centrals", "More+ 2011 satellite speeds, red centrals", "Rodriguez-Puebla+ 2015 HOD, red centrals"): s = S[n]; o[n + ", its own spread"] = dict(t=s["ylog"], kind="log", of="centrals", sd=s["sd"])
    return o, (lm, mv, w)
def shifted(c, d):
    """the target if the source's star masses were d dex larger on DESI's scale"""
    t = c["t"]; x = LBM - d; g = lambda v: np.where(x < LBM[0], v[0] + (x - LBM[0]) * (v[1] - v[0]) / .1, np.where(x > LBM[-1], v[-1] + (x - LBM[-1]) * (v[-1] - v[-2]) / .1, np.interp(x, LBM, v))); return dict(c, t=g(t))
def one(n, c, PW_):
    lm, mv, w = PW_; r = dict(target=c["t"].tolist(), of=c["of"]); D = {(nm, no): simx(nm, no) for nm in "BC" for no in (0., .1)}
    f = tilt(lm, mv, w[c["of"]], c["t"], c["kind"], c["sd"]); r["got"] = f.got[:, 0].tolist()
    for (nm, no), S in D.items(): X = turned(S, f); q = fitline(X, nm); r[f"{nm}{no:g}"] = q[0].tolist(); r[f"rel_{nm}{no:g}"] = rel(X["lm"], X["mv"], X["lone2"], E6).tolist(); r[f"slope_{nm}{no:g}"] = slope(X["lm"], X["mv"], X["lone2"]); r[f"neff_{nm}{no:g}"] = neff(X)
    S = D["B", 0.]; X = turned(S, f); r["alt"] = fitline(X, "B", "alt")[0].tolist(); sg = _SG.setdefault("s", sigma_own(1.6, 2.)); r["nfw"] = np.mean([planted(X, "B", sg, seed=s) for s in range(3)], 0).tolist(); r["parent_slope"] = float(np.polyfit(LBM[(LBM > 10.6) & (LBM < 11.6)], c["t"][(LBM > 10.6) & (LBM < 11.6)], 1)[0])
    g = tilt(lm, mv, w["lonely"], c["t"], c["kind"], None); X = turned(S, g); r["aslonely"] = fitline(X, "B")[0].tolist(); r["slope_aslonely"] = slope(X["lm"], X["mv"], X["lone2"])
    for d in (-.1, .1): X = turned(S, tilt(lm, mv, w[c["of"]], shifted(c, d)["t"], c["kind"], c["sd"])); r[f"shift{d:+g}"] = fitline(X, "B")[0].tolist()
    s = c.get("src", {})
    if "e" in s or "e" in c:
        rng = np.random.default_rng(9); q = []
        for _ in range(10): t = at_bins(dict(x=s["x"], y=s["y"] + rng.standard_normal(len(s["y"])) * s["e"])) if "e" in s else c["t"] + np.interp(LBM, LBM[::3], rng.standard_normal(5) * c["e"][::3]); q.append(fitline(turned(S, tilt(lm, mv, w[c["of"]], t, c["kind"], c["sd"])), "B")[0])
        r["draws"] = np.array(q).tolist()
    return r
_SG = {}
if __name__ == "__main__":
    o, PW_ = cases()
    if sys.argv[1] != "join":
        for i, (n, c) in enumerate(o.items()):
            if i % 3 == int(sys.argv[1]) and not os.path.exists(OUT_(n)): r = one(n, c, PW_); json.dump(r, open(OUT_(n), "w")); print(n, {k: np.round(r[k], 2).tolist() for k in ("B0", "C0", "B0.1", "C0.1", "slope_B0", "nfw", "aslonely", "shift-0.1", "shift+0.1")}, flush=True)
        sys.exit()
    O = []; P = lambda s="": (print(s, flush=True), O.append(s)); P(__doc__.split("python3")[0]); R = {n: json.load(open(OUT_(n))) for n in o}; two = lambda r: (np.interp(11.4, LBM, r["target"]) - np.interp(10.75, LBM, r["target"])) / .65; lon = lambda r: (r["rel_B0"][4][0] - r["rel_B0"][1][0]) / .65; mix = lambda r, k: .72 * r["B" + k][1] + .28 * r["C" + k][1]
    P("canonical unless said. slope: log halo mass on log star mass between 10^10.75 and 10^11.4, for the galaxies the source is about / for the lane's lonely ones after the turn. b per dex of star mass, samples B and C; both = 0.72 B + 0.28 C, the lane's weights. level = exp(a) at 10^11. error: from the source's own errors, where it gives them. The sampling error of each b is about 0.15 (B) and 0.25 (C), shared by all rows"); P()
    P(f"{'source':62s} | slope    | b, B  C  both     | +0.1 dex: B  C  both | level B C | as if lonely: b, level | its star masses 0.1 less / more | NFW in place of the simulation's motions | alt b | error of b"); Z = []
    for n, r in R.items():
        P(f"{n:62s} | {two(r):.2f} {lon(r):.2f} | {r['B0'][1]:+.2f} {r['C0'][1]:+.2f} {mix(r, '0'):+.2f} | {r['B0.1'][1]:+.2f} {r['C0.1'][1]:+.2f} {mix(r, '0.1'):+.2f} | {np.exp(r['B0'][0]):.2f} {np.exp(r['C0'][0]):.2f} | {r['aslonely'][1]:+.2f} {np.exp(r['aslonely'][0]):.2f} | {r['shift-0.1'][1]:+.2f} / {r['shift+0.1'][1]:+.2f} | {r['nfw'][1]:+.2f} | {r['alt'][1]:+.2f} | " + (f"{np.std(np.array(r['draws'])[:, 1]):.2f}" if "draws" in r else "  - "))
        if "own spread" not in n and "kcorrect" not in n: Z.append((n, mix(r, "0"), mix(r, "0.1"), .72 * r["B0"][0] + .28 * r["C0"][0], .72 * r["B0.1"][0] + .28 * r["C0.1"][0]))
    P(); z = np.array([x[1:] for x in Z]); P(f"one row per source ({len(z)}: UniverseMachine, Simba and {len(z) - 2} published; Mandelbaum+ 2016 once): b, 0 dex: mean {z[:, 0].mean():+.2f}, middle {np.median(z[:, 0]):+.2f}, spread {z[:, 0].std(ddof=1):.2f}, least {z[:, 0].min():+.2f}, most {z[:, 0].max():+.2f}; 0.1 dex: mean {z[:, 1].mean():+.2f}, middle {np.median(z[:, 1]):+.2f}, spread {z[:, 1].std(ddof=1):.2f}, least {z[:, 1].min():+.2f}"); P(f"ln level, 0 dex: mean {z[:, 2].mean():+.2f}, spread {z[:, 2].std(ddof=1):.2f}; 0.1 dex: mean {z[:, 3].mean():+.2f}, spread {z[:, 3].std(ddof=1):.2f}; correlation of level and b {np.corrcoef(z[:, 0], z[:, 2])[0, 1]:+.2f}"); y = z[2:]; P(f"published only: b mean {y[:, 0].mean():+.2f} spread {y[:, 0].std(ddof=1):.2f}; 0.1 dex {y[:, 1].mean():+.2f} spread {y[:, 1].std(ddof=1):.2f}; less UniverseMachine {y[:, 0].mean() - z[0, 0]:+.2f} and {y[:, 1].mean() - z[0, 1]:+.2f}; ln level less UniverseMachine {y[:, 2].mean() - z[0, 2]:+.2f}")
    w = [i for i, x in enumerate(Z) if "derived" not in x[0]]; P(f"without the row we derived ourselves (Zhang+ 2022): b mean {z[w, 0].mean():+.2f} spread {z[w, 0].std(ddof=1):.2f} least {z[w, 0].min():+.2f}; 0.1 dex {z[w, 1].mean():+.2f} spread {z[w, 1].std(ddof=1):.2f} least {z[w, 1].min():+.2f}"); json.dump([list(x) for x in Z], open(os.path.join(CA, "lines.json"), "w"))
    P(); P("log virial mass, as used, at log star mass 10.45, 10.75, 11.0, 11.2, 11.4, 11.6 for the source's galaxies | median for the lonely ones per star mass 10.3-10.6-10.9-11.1-11.3-11.5-11.8 | number of hosts the weights are worth")
    for n, r in R.items(): P(f"{n:62s} " + " ".join(f"{x:.2f}" for x in np.interp([10.45, 10.75, 11., 11.2, 11.4, 11.6], LBM, r["target"])) + " | " + " ".join(f"{x[0]:.2f}" for x in r["rel_B0"]) + " | " + " ".join(f"{x:.0f}" for x in r["neff_B0"]))
    open(os.path.join(HC, "hl_step3_sources.out"), "w").write("\n".join(O) + "\n")
