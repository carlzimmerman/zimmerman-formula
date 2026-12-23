#!/usr/bin/env python3
"""GSP2, blind second program: age's slope from measured rotation curves (the discs of GSH1's addendum A2, speed at the last ring).
python3 -B curves.py"""
from common import *
import gsh1_edge as E

keep = {}
_mk = E.mk


def mk(n, D_, a, *r):
    g = _mk(n, D_, a, *r)
    keep[n, g["src"]] = dict(ra=a["ra"], dec=a["dec"], gr=a["gr"], Re=a["a50"] * D_ * 1e3 / 206264.8, D=D_)
    return g


E.mk = mk


class Few(Design):
    pass


def main():
    say = Say()
    L = E.atlas()
    G = E.prep(E.apertif(L) + E.wallaby(L))
    P = S.P
    cz = {(q["AWES"], "Apertif"): P.num(q["Vsyskin"]) for q in P.tsv(os.path.join(P.FR, "galaxies.tsv"))}
    F = os.path.join(REPO, "_external_data", "wrb1")
    for f in ("AS102.wallaby_pilot_dr1_kinmodel_cat_v01.csv", "AS102.wallaby_pdr2_kinematic_models_v01.csv"):
        for r in csv.DictReader(open(os.path.join(F, f))):
            cz[r["name"], "WALLABY"] = P.num(r["vsys_model"])
    k = [(g["n"], g["src"]) for g in G]
    a = {c: np.array([keep[i][c] for i in k], float) for c in ("ra", "dec", "gr", "Re")}
    v = np.array([cz[i] for i in k])
    T = fibres()
    j = match(a["ra"], a["dec"], v, T)
    col = lambda c: np.where(j >= 0, T[c].values[np.maximum(j, 0)], np.nan)
    d, ed, sn = col("d4000_n"), col("d4000_n_err"), col("sn_median")
    q = (j >= 0) & (d >= 0.8) & (d <= 2.5) & (ed <= 0.05) & (sn >= 5) & (a["Re"] > 0.3) & (a["Re"] < 40) & np.isfinite(a["gr"])
    say(f"{len(G)} discs with measured curves; a fibre for {int((j >= 0).sum())}; kept {int(q.sum())} (Apertif {sum(1 for i, u in zip(k, q) if u and i[1] == 'Apertif')}, WALLABY {sum(1 for i, u in zip(k, q) if u and i[1] == 'WALLABY')})")
    H = [g for g, u in zip(G, q) if u]
    d, ed, s, c = d[q], ed[q], L10(a["Re"][q]), a["gr"][q]
    x, mb = np.array([g["x"] for g in H]), np.array([g["mb"] for g in H])
    base = json.load(open(os.path.join(HERE, "run_base.json")))
    R = {}

    def slopes(H, y, d, W=None, h=None):
        xx, mm = np.array([g["x"] for g in H]), np.array([g["mb"] for g in H])
        cols = {"B0": (xx,), "B1": (xx, s), "B2": (xx, s, d), "A2": (xx, s, d, c)}
        D = Design(mm, cols, step=0.5, need=5)
        return five(D, y, W), D.n

    re = lambda g, u=0.0, h=0.0, z=0.0: dict(g, Ms=g["Ms"] * 10 ** u, Mg=g["Mg"] * 10 ** h, gs=g["gs"] * 10 ** h, st=P.exp_v2(g["r"], g["Ms"] * 10 ** u, g["Rd"] * 10 ** z))
    for fi, ft in enumerate(FEET):
        rng = rng_for(20, fi)
        edge = lambda H: E.misses(H, "law", A0[ft])[0]
        y = edge(H)
        b, n = slopes(H, y, d)
        f = np.array([slopes(H, edge(E.fake(H, rng, A0[ft])), d + ed * rng.normal(size=len(d)))[0] for _ in range(20)])
        B, _ = slopes(H, y, d, rng.integers(0, n, (300, n)))
        ch = B.std(0)
        sh = [slopes(H, edge([re(g, **o) for g in H]), d)[0] - slopes(H, edge([re(g) for g in H]), d)[0] for o in (dict(u=0.10), dict(h=0.04), dict(z=0.05))]
        er = np.sqrt(ch ** 2 + sum(a * a for a in sh))
        b1 = b - f.mean(0)
        say(f"[{ft:9s}] n {n}: " + " ".join(f"{w} {b1[i]:+.3f}+-{er[i]:.3f}" for i, w in enumerate(WANT)) + f"; before false trends A {b[3]:+.3f}, false trend {f.mean(0)[3]:+.3f}+-{f.std(0)[3] / 20 ** 0.5:.3f}; one made-up sample scatters by {f.std(0)[3]:.3f}")
        R[ft] = dict(n=n, b=b1, err=er, chance=ch, raw=b)
        for w in ("fashi", "alfalfa"):
            o = base[f"{w}|{ft}"]
            gap, e = b1[3] - o["b"][3], math.hypot(er[3], o["noage"][3])
            say(f"    against {w}'s A {o['b'][3]:+.3f}+-{o['noage'][3]:.3f}: {gap / e:+.1f} joint errors: {'not asked (fewer than 30)' if n < 30 else 'CONTESTED' if abs(gap) > 3 * e else 'no contest'}")
            R[ft][w] = gap / e
    say.save("curves", R)


if __name__ == "__main__":
    main()
