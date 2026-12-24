#!/usr/bin/env python3
"""WBJ4: do the motions of our wide pairs change between DR3 (34 months) and DR4 (66 months) as often as the assumed hidden stars would make them?
(FROZEN_CRITERIA.md, 204e55631e.)
  python3 -B wbj4.py known CATS     K2 (pure noise) and K3 (hidden stars put into the real changes), K1; the real share is not printed
  python3 -B wbj4.py real CATS      the reading                                                 -> wbj4.json
CATS = cats.npz of `wbj1.py data`. Information only; adopts nothing; kappa = 1/2 FITTED."""
import sys; sys.dont_write_bytecode = True
import csv, json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "WBJ2_why_the_halves_disagree"))
import wbj2 as B  # noqa: E402
W, H, TL = B.W, B.H, B.W.TL
LINE = {3: 11.829, 4: 19.334, 5: 28.744}; NOISE = {3: .0027, 4: 6.33e-5, 5: 5.73e-7}; MED = 2 * np.log(2); F0 = W.F0; DAY = 86400.0
T3, T4 = 34 / 12 * TL.YR, 66 / 12 * TL.YR                               # both spans start in July 2014


def cov(a, b, r):
    r = np.where(np.isfinite(r), r, 0); return np.stack([np.stack([a * a, r * a * b], -1), np.stack([r * a * b, b * b], -1)], -2)


def pairs(s, Z):
    """change of the relative motion of every pair (DR3 minus DR4, mas/yr), its stated covariance, the fainter star's magnitude and colour, distance, total mass, separation."""
    raw = {k: Z[s + "_raw|" + k] for k in W.COLS}; st = B.star_columns(s, raw, ("ra", "dec", "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "bp_rp")); ids = {n: raw["source_id" + n] for n in "12"}
    if s == "U":
        z = np.load(os.path.join(W.W, "dr4_extract_bulk/pma1/pma1_stars.npz")); sid = z["source_id"]; want = np.unique(np.r_[ids["1"], ids["2"]]); i = np.minimum(np.searchsorted(sid, want), len(sid) - 1); i = i[sid[i] == want]; c3 = z["cov3"][:, i]
        T = {int(a): list(v) for a, v in zip(sid[i], np.stack([z["pm3a"][i], z["pm3d"][i], c3[0], c3[1], c3[2], z["G"][i], z["S"][i]], 1))}
    else:
        want = set(ids["1"].tolist()) | set(ids["2"].tolist()); T = {}
        for r in csv.DictReader(open(os.path.join(W.SH, "ids/cs1_dr3_pm.csv"))):
            if int(r["source_id"]) in want and r["pmra"] not in ("", "nan", "NaN", "null"):
                T[int(r["source_id"])] = [float(r[k]) for k in ("pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag")] + [np.nan]
    X = {n: np.array([T.get(int(i), [np.nan] * 7) for i in ids[n]]) for n in "12"}; ok = np.isfinite(X["1"][:, :6]).all(1) & np.isfinite(X["2"][:, :6]).all(1); D = 0; C = np.zeros((len(ok), 2, 2)); own = {}
    for sg, n in ((1, "1"), (-1, "2")):
        a, d = B.unframe(X[n][:, 5], st["ra" + n], st["dec" + n], X[n][:, 0], X[n][:, 1]); D = D + sg * np.stack([a - st["pmra" + n], d - st["pmdec" + n]], 1); q = cov(X[n][:, 2], X[n][:, 3], X[n][:, 4]) - cov(st["pmra_error" + n], st["pmdec_error" + n], st["pmra_pmdec_corr" + n])
        q[~ok] = np.eye(2); w, V = np.linalg.eigh(q); q = np.einsum("nij,nj,nkj->nik", V, np.maximum(w, 1e-8), V); C += q; own[n] = (np.stack([a - st["pmra" + n], d - st["pmdec" + n]], 1)[ok], q[ok])
    G = np.stack([st["phot_g_mean_mag1"], st["phot_g_mean_mag2"]]); f = G.argmax(0); col = np.where(f == 0, st["bp_rp1"], st["bp_rp2"])
    return dict(D=D[ok], C=C[ok], G=G.max(0)[ok], col=np.nan_to_num(col[ok], nan=np.nanmedian(col)), d=raw["d_pc"][ok], M=(raw["M1_msun"] + raw["M2_msun"])[ok], s=raw["sep_kAU"][ok], S=np.fmax(X["1"][:, 6], X["2"][:, 6])[ok], ok=ok, own=own, G12={n: st["phot_g_mean_mag" + n][ok] for n in "12"})


def chi(D, C):
    return np.einsum("ni,nij,nj->n", D, np.linalg.inv(C), D)


def bins(p, colour=False):
    g = np.digitize(p["G"], np.quantile(p["G"], [.2, .4, .6, .8])); return g * 3 + np.digitize(p["col"], np.quantile(p["col"], [1 / 3, 2 / 3])) if colour else g


def scale(x, b):
    k = np.ones(len(x))
    for i in np.unique(b):
        k[b == i] = np.median(x[b == i]) / MED
    return k


def hidden(p, rng, shape="published"):
    """TRIP1's hidden stars: change of the light centre's motion (mas/yr) and its motion over DR4's span (km/s), from straight lines through 20 even times in each span."""
    n = len(p["d"]); q = rng.uniform(.02, 1, n); fpb = q / (1 + q) if shape == "dark" else TL.fpb_of_q(q); eo = np.clip(rng.uniform(0, 1, n) ** (1 / (1 + TL.GAMMA_E)), 0, TL.EOUT_CAP); top = np.maximum(.342 * (1 - eo) ** 2, .01) * p["s"] * TL.KAU
    r = rng.uniform(.3, 1, n); M23 = p["M"] * r / (1 + r) * (1 + q); low = TL.MIN_AINN if shape != "short" else (TL.G * M23 * TL.MSUN * DAY ** 2 / (4 * np.pi ** 2)) ** (1 / 3); a = np.exp(rng.uniform(np.log(low), np.log(np.maximum(top, TL.MIN_AINN)))); e = np.sqrt(rng.uniform(0, 1, n))
    w = np.sqrt(TL.G * M23 * TL.MSUN / a ** 3); M0 = rng.uniform(0, 2 * np.pi, n); om, node, ci = rng.uniform(0, 2 * np.pi, n), rng.uniform(0, 2 * np.pi, n), rng.uniform(-1, 1, n)

    def slope(T):
        t = np.linspace(0, T, 20); E = np.stack([TL.kepler_E(np.mod(M0 + w * x, 2 * np.pi), e) for x in t]); x, y = a * (np.cos(E) - e), a * np.sqrt(1 - e * e) * np.sin(E); X, Y = x * np.cos(om) - y * np.sin(om), (x * np.sin(om) + y * np.cos(om)) * ci
        X, Y = X * np.cos(node) - Y * np.sin(node), X * np.sin(node) + Y * np.cos(node); u = (t - t.mean()) / ((t - t.mean()) ** 2).sum(); return np.stack([(u[:, None] * X).sum(0), (u[:, None] * Y).sum(0)], 1) * (fpb / 1e3)[:, None]
    v3, v4 = slope(T3), slope(T4); return (v3 - v4) / (4.74047 * p["d"] / 1000)[:, None], v4, 2 * np.pi / w / TL.YR


def noise(C, rng):
    w, V = np.linalg.eigh(C); return np.einsum("nij,nj->ni", V * np.sqrt(np.clip(w, 0, None))[:, None, :], rng.standard_normal((len(C), 2)))


def predict(p, k, shape, seed, reps=8):
    """share of pairs with a hidden star whose motions would change by more than 3, 4, 5 errors; and what stays unseen."""
    rng = np.random.default_rng(seed); C = p["C"] * k[:, None, None]; out = {i: [] for i in LINE}
    for _ in range(reps):
        dv, _, _ = hidden(p, rng, shape); x = chi(dv + noise(C, rng), C); [out[i].append(float((x > LINE[i]).mean())) for i in LINE]
    return {i: float(np.mean(v)) for i, v in out.items()}


def read(p, colour=False, shape="published", seed=11):
    x = chi(p["D"], p["C"]); k = scale(x, bins(p, colour)); x = x / k; o = {i: float((x > LINE[i]).mean()) for i in LINE}; h = predict(p, k, shape, seed); f = {i: (o[i] - NOISE[i]) / (h[i] - NOISE[i]) for i in LINE}; n = len(x)
    e = {i: float(np.sqrt((np.sqrt(o[i] * (1 - o[i]) / n) / (h[i] - NOISE[i])) ** 2 + (.5 * (f[3] - f[4])) ** 2)) for i in LINE}; return dict(n=n, observed=o, predicted=h, f=f, err=e, k=sorted(set(np.round(np.sqrt(k), 3).tolist()))), x, k


def stars(p, seed=11, add=None, reps=8):
    """the same, star by star (DEPARTURES 2): a pair counts if either star's own motion changes; the line is set so that noise alone gives 0.27 per cent of pairs."""
    line = {i: -2 * np.log(NOISE[i] / 2) for i in LINE}; b = {n: np.digitize(p["G12"][n], np.quantile(p["G12"][n], [.2, .4, .6, .8])) for n in "12"}; D = {n: p["own"][n][0] + (add if add is not None and n == "2" else 0) for n in "12"}
    x = {n: chi(D[n], p["own"][n][1]) for n in "12"}; k = {n: scale(x[n], b[n]) for n in "12"}; X = np.maximum(x["1"] / k["1"], x["2"] / k["2"]); o = {i: float((X > line[i]).mean()) for i in LINE}; rng = np.random.default_rng(seed); C = {n: p["own"][n][1] * k[n][:, None, None] for n in "12"}; h = {i: [] for i in LINE}
    for _ in range(reps):
        dv, _, _ = hidden(p, rng); y = np.maximum(chi(noise(C["1"], rng), C["1"]), chi(dv + noise(C["2"], rng), C["2"])); [h[i].append(float((y > line[i]).mean())) for i in LINE]
    h = {i: float(np.mean(v)) for i, v in h.items()}; f = {i: (o[i] - NOISE[i]) / (h[i] - NOISE[i]) for i in LINE}
    return dict(n=len(X), observed=o, predicted=h, f=f, err={i: float(np.sqrt((np.sqrt(o[i] * (1 - o[i]) / len(X)) / (h[i] - NOISE[i])) ** 2 + (.5 * (f[3] - f[4])) ** 2)) for i in LINE}), X, line


def say(f, e):
    return "FEWER THAN ASSUMED" if f + 2 * e < F0 else "MORE (the limit does not bite)" if f - 2 * e > F0 else "AS MANY AS ASSUMED"


def main(a):
    Z = np.load(a[1]); P = {s: pairs(s, Z) for s in "UR"}; J = {}
    if a[0] == "known":
        for s, p in P.items():
            rng = np.random.default_rng(5); base, x, k = read(p); C = p["C"] * k[:, None, None]; m = []
            for _ in range(16):
                q = dict(p, D=noise(C, rng)); y = chi(q["D"], q["C"]); m.append(float((y / scale(y, bins(q)) > LINE[3]).mean()))
            up = []
            for i in range(8):
                g = rng.random(len(x)) < F0; dv, _, _ = hidden(p, rng); up.append(read(dict(p, D=p["D"] + dv * g[:, None]), seed=20 + i)[0]["f"][3] - base["f"][3])
            sb, X, line = stars(p); us = []
            for i in range(8):
                g = rng.random(len(x)) < F0; dv, _, _ = hidden(p, rng); us.append(stars(p, 40 + i, dv * g[:, None])[0]["f"][3] - sb["f"][3])
            J[s] = dict(K3_stars_rise=float(np.mean(us)), pairs=len(x), K2=float(np.mean(m)), K3_rise=float(np.mean(up)), K3_scatter=float(np.std(up)))
            if s == "U":
                b = p["S"] > 3; J[s].update(K1_pairs=int(b.sum()), K1=float((x[b] > LINE[3]).mean()), K1_stars=float((X[b] > line[3]).mean()), K1_by_S={t: [int((p["S"] > t).sum()), float((x[p["S"] > t] > LINE[3]).mean()), float((X[p["S"] > t] > line[3]).mean())] for t in (3, 3.5, 4, 5, 7)})
            print(s, J[s])
        J["passes"] = dict(K1=J["U"]["K1"] >= .8, K2=all(abs(J[s]["K2"] - .0027) <= .001 for s in P), K3=all(abs(J[s]["K3_rise"] - F0) <= .03 for s in P)); print(J["passes"]); json.dump(J, open(os.path.join(HERE, "wbj4_known.json"), "w"), indent=1); return
    K = json.load(open(os.path.join(HERE, "wbj4_known.json"))); print("checks", K["passes"])
    for s, p in P.items():
        J[s] = {}; print("\n%s: %d pairs with both stars in DR3" % (s, len(p["d"])))
        for name, kw, i in (("main", {}, 3), ("line at 4 errors", {}, 4), ("line at 5 errors", {}, 5), ("noise factor by colour too", dict(colour=True), 3), ("inner orbits from 1 day", dict(shape="short"), 3), ("hidden stars dark", dict(shape="dark"), 3)):
            r, x, k = read(p, **kw); r["word"] = say(r["f"][i], r["err"][i]); J[s][name] = r; print("  %-28s seen %.4f  predicted for a pair with a hidden star %.4f  f = %.3f +- %.3f  %s" % (name, r["observed"][i], r["predicted"][i], r["f"][i], r["err"][i], r["word"]))
        r = stars(p)[0]; r["word"] = say(r["f"][3], r["err"][3]); J[s]["star by star"] = r; print("  %-28s seen %.4f  predicted for a pair with a hidden star %.4f  f = %.3f +- %.3f  %s" % ("star by star", r["observed"][3], r["predicted"][3], r["f"][3], r["err"][3], r["word"]))
        print("  noise factors (error units)", J[s]["main"]["k"]); r, x, k = read(p); quiet = np.zeros(len(p["ok"]), bool); quiet[np.flatnonzero(p["ok"])] = x <= LINE[3]; c = {q: Z[s + "_cor|" + q] for q in W.COLS}; g, v = W.arr(c); both = p["ok"]
        for f in W.FOOTS:
            J[s]["value " + f] = [B.fit(g, v, f, m)[0] for m in (both, quiet, both & ~quiet)] if (both & ~quiet).sum() > 700 else [B.fit(g, v, f, m)[0] for m in (both, quiet)]; print("  value, %s: pairs in DR3 / the unchanged ones%s" % (f, " / the changed ones" if len(J[s]["value " + f]) > 2 else ""), J[s]["value " + f])
        # what this test cannot see of TRIP1's kicks
        rng = np.random.default_rng(31); C = p["C"] * k[:, None, None]; dv, v4, per = hidden(p, rng); seen = chi(dv + noise(C, rng), C) > LINE[3]; u = np.hypot(*v4.T); px, py, _ = TL.triple_perturbation(rng, p["s"] * TL.KAU, p["M"]); t = np.hypot(px, py) / 1e3
        J[s]["kicks"] = dict(seen=float(seen.mean()), median_period_seen=float(np.median(per[seen])), median_period_unseen=float(np.median(per[~seen])), kick_above_0p1={"TRIP1": float((t > .1).mean()), "straight line, all": float((u > .1).mean()), "straight line, unseen": float((u[~seen] > .1).mean())},
                             power=dict(TRIP1=float((t ** 2).mean()), line=float((u ** 2).mean()), unseen=float((u[~seen] ** 2).sum() / len(u)))); print("  kicks", J[s]["kicks"])
    json.dump(J, open(os.path.join(HERE, "wbj4.json"), "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1:])
