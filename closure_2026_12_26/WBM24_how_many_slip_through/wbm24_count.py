"""WBM24: KEEP counted on known companions. argv: classes (how many can be used; no list is opened) | count
No real speed of a wide pair is read. Star tables stay outside the repository. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, re, sys; sys.dont_write_bytecode = True
from collections import defaultdict
from pathlib import Path
import numpy as np
REPO = Path(__file__).resolve().parents[2]; X = REPO / "_external_data"; U = {'"': 1, "m": 1e-3, "'": 60}; PY = {"d": 1 / 365.25, "y": 1, "k": 1e3, "M": 1e6}
num = lambda s: float(s) if re.match(r"^[+-]?\d*\.?\d+$", s or "") else np.nan
BAD = re.compile(r"gaia|ruwe|nss|dbl|soar|kpp|rao", re.I)


def systems():
    """one row for each inner system of a star that has a wide partner at 2 to 30 thousand au: class, orbit size, mass ratio, magnitudes, places of both wide stars"""
    S, C = json.load(open(X / "wbm22/table_mscsys.json")), json.load(open(X / "wbm22/table_msc.json")); by, comp = defaultdict(list), defaultdict(dict)
    for r in S: by[r["ID"]].append(r)
    for r in C: comp[r["ID"]][r["m_ID"]] = r
    R = []
    for i, v in by.items():
        c = comp.get(i, {}); p = [num(x["plx"]) for x in c.values() if num(x["plx"]) > 2]
        if not p: continue
        d = 1e3 / max(p, key=p.count); seen = lambda n: next((c[k] for k in (n, n[0], n + "a") if k in c), None)      # the catalogue names a wide star A, AB or Aa; its place is that of the first letter
        for o in v:
            s = num(o["Sep"]) * U.get(o["x_Sep"], np.nan) * d
            if not 2000 < s < 30000: continue
            a, b = seen(o["Prim"]), seen(o["Sec"])
            if a is None or b is None or a is b: continue
            for n, me, vm in ((o["Prim"], a, "Vmag1"), (o["Sec"], b, "Vmag2")):
                for r in v:
                    if r["Parent"] != n: continue
                    P = num(r["Per"]) * PY.get(r["x_Per"], np.nan); m1, m2 = num(r["Mass1"]), num(r["Mass2"]); t = (r["Type"] or "").replace("?", ""); kind = set(t.split(","))
                    if not (P > 0 and m1 > 0): continue
                    size = (P ** 2 * (m1 + np.nan_to_num(m2))) ** (1 / 3); point = bool(kind & {"v", "V", "Ch", "Chm", "Chmp", "Chmpr", "Chpm", "Cmp", "Cmpr", "Cpm", "C", "Chp"}); orbit = bool(kind & {"S1", "S2", "E", "A", "V", "s", "s2", "s1", "E*"})
                    if BAD.search(r["Comm"] or "") or not (point or orbit): continue
                    k = "tight" if 3 <= size < 100 else "control" if size < .5 else "test" if 300 <= size < 2000 else None
                    if k: R.append(dict(sys=i, cls=k, a=size, q=m2 / m1 if m2 > 0 else np.nan, m1=m1, d=d, s=s, V=num(o[vm]), M=np.nansum([num(o["Mass1"]), num(o["Mass2"])]), V1=num(r["Vmag1"]), V2=num(r["Vmag2"]), acc="a" in kind, ra=[num(z["RAJ2000"]) for z in (me, b if me is a else a)], dec=[num(z["DEJ2000"]) for z in (me, b if me is a else a)]))
    from astropy.coordinates import SkyCoord
    b = SkyCoord([r["ra"][0] for r in R], [r["dec"][0] for r in R], unit="deg").galactic.b.deg; return [r for r, x in zip(R, b) if abs(x) > 10 and r["d"] < 500]


if __name__ == "__main__" and sys.argv[1] == "classes":
    R = systems()
    for k in ("tight", "control", "test"):
        q = [r for r in R if r["cls"] == k]; print("%-8s inner systems %4d in %4d wide systems | distance %s pc | V %s | mass ratio known %d" % (k, len(q), len({r["sys"] for r in q}), np.percentile([r["d"] for r in q], [16, 50, 84]).round(), np.nanpercentile([r["V"] for r in q], [16, 50, 84]).round(1), sum(np.isfinite(r["q"]) for r in q)), "| 3-10, 10-30, 30-100 au: %s" % [sum(lo <= r["a"] < hi for r in q) for lo, hi in ((3, 10), (10, 30), (30, 100))] if k == "tight" else "")


def base_fit(x, y, it=60):
    """logistic fit with a weak prior (slopes 0 +- 3), so that a class of 95 cannot run away"""
    p = np.zeros(x.shape[1]); H0 = np.diag([.01] + [1 / 9.] * (x.shape[1] - 1))
    for _ in range(it):
        m = 1 / (1 + np.exp(-np.clip(x @ p, -30, 30))); d = np.linalg.solve((x * (m * (1 - m))[:, None]).T @ x + H0, x.T @ (y - m) - H0 @ p); p = p + np.clip(d, -2, 2)
        if abs(d).max() < 1e-7: break
    return p


def keep(R, inl, left, P, cls="tight", sel=None, boot=1000, seed=0):
    """S (in the list, over the controls at equal V and distance), f (left after the marks), mean P, KEEP and its error by drawing systems again"""
    c = np.array([r["cls"] for r in R]); x = np.array([[1, r["V"] / 2 - 4.5, np.log(r["d"] / 80)] for r in R]); ok = np.isfinite(x).all(1) & np.isfinite(P); C = np.flatnonzero((c == "control") & np.isfinite(x).all(1)); T = np.flatnonzero((c == cls) & ok & (True if sel is None else sel))

    def one(C, T): b = 1 / (1 + np.exp(-x[T] @ base_fit(x[C], inl[C] * 1.))); n = inl[T].sum(); S = n / max(b.sum(), 1e-9); f = left[T].sum() / max(n, 1); return S, f, P[T].mean(), S * f / P[T].mean(), b.mean()
    v = one(C, T); g = np.random.default_rng(seed); B = np.array([one(g.choice(C, len(C)), g.choice(T, len(T))) for _ in range(boot)]); return dict(n=len(T), inlist=int(inl[T].sum()), left=int(left[T].sum()), S=v[0], f=v[1], P=v[2], keep=v[3], base=v[4], err=B[:, 3].std(), eS=B[:, 0].std(), lo=np.percentile(B[:, 3], 16), hi=np.percentile(B[:, 3], 84))


def model(R, n=400, seed=4, line=1.4):
    """WBM20's chance that a star with this very companion passes the marks, over all directions, phases and roundness"""
    sys.path[:0] = [str(REPO / "closure_2026_12_25/WBM20_companion_census")]; import wbm20_hide as HD; p = np.load(X / "wbm20/fit.npz")["p"]; rng = np.random.default_rng(seed); t = lambda k: np.repeat(np.array([r[k] for r in R], float), n); a, q, d, s, V = t("a"), np.nan_to_num(t("q"), nan=.5).clip(.1, 1), t("d"), t("s") / 1e3, np.nan_to_num(t("V"), nan=9.)

    class Given:                                                       # hands the known size and mass ratio to the library, which would draw them; everything else stays drawn
        def __init__(s): s.k = 0
        def uniform(s, *z): s.k += 1; return np.log(np.maximum(a, .51)) if s.k == 1 else q if s.k == 2 else rng.uniform(*z)
        def random(s, *z): return rng.random(*z)
    G = V - .2; O = HD.library(d, s, G - 5 * np.log10(d / 10), G, Given(), chunk=10 ** 9); ps, ru = HD.passes(O, p, 1.01); return np.where(ru < line, ps, 0).reshape(-1, n).mean(1)


if __name__ == "__main__" and sys.argv[1] == "known":
    R = systems(); P = model(R); c = np.array([r["cls"] for r in R]); g = np.random.default_rng(3); V = np.nan_to_num(np.array([r["V"] for r in R]), nan=9.); d = np.array([r["d"] for r in R]); print("model's chance to pass the marks: tight %.3f, test %.3f, control %.3f | tight by size" % tuple(np.nanmean(P[c == k]) for k in ("tight", "test", "control")), [round(P[(c == "tight") & np.array([lo <= r["a"] < hi for r in R])].mean(), 3) for lo, hi in ((3, 10), (10, 30), (30, 100))])
    for K in (.1, .25, .5, 1.):
        Z = []
        for _ in range(40): b = 1 / (1 + np.exp(-(.8 + .3 * (V - 9) - .4 * np.log(d / 80)))); lost = np.where(c == "control", 1, np.where(c == "test", 1, K)); inl = g.random(len(R)) < b * lost; left = inl & (g.random(len(R)) < P); r = keep(R, inl, left, P, boot=60); Z.append((r["keep"], r["err"]))
        Z = np.array(Z); print("planted KEEP %.2f -> %.3f +- %.3f, scatter %.3f, stated %.3f" % (K, Z[:, 0].mean(), Z[:, 0].std() / 40 ** .5, Z[:, 0].std(), Z[:, 1].mean()))


if __name__ == "__main__" and sys.argv[1] == "count":
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    sys.path.insert(0, str(REPO / "closure_2026_12_24/WBM8_blind_rebuild")); import wbm8_data as D; A = np.load(D.SIDE / "stage_A.npz"); I = A["source_id"]; o = np.argsort(I); cen = np.load(X / "wbm20/census.npz"); z = np.load(X / "wbm20/graded_stars.npz"); look = lambda ids: o[np.searchsorted(I, ids, sorter=o)]; i1, i2 = look(cen["id1"]), look(cen["id2"])
    f = lambda k, i: np.nan_to_num(A[k][i].astype(float)); place = lambda i: (f("ra", i) - 17.5 * f("pmra", i) / 3.6e6 / np.cos(np.radians(f("dec", i))), f("dec", i) - 17.5 * f("pmdec", i) / 3.6e6); s1, s2 = (SkyCoord(*place(i), unit="deg") for i in (i1, i2)); R = systems(); P, P11 = model(R), model(R, line=1.1); ra, dec = np.array([r["ra"] for r in R]), np.array([r["dec"] for r in R])

    def member(ra, dec):
        """row of the census pair whose two stars lie at the two places, and which of its stars is ours; -1 if none"""
        out = np.full(len(ra), -1); who = np.zeros(len(ra), int)
        for w, (a, b) in enumerate(((s1, s2), (s2, s1))):
            i, j, _, _ = a.search_around_sky(SkyCoord(ra[:, 0], dec[:, 0], unit="deg"), 3 * u.arcsec); ok = b[j].separation(SkyCoord(ra[i, 1], dec[i, 1], unit="deg")).arcsec < 3; out[i[ok]] = j[ok]; who[i[ok]] = w
        return out, who
    m, w = member(ra, dec); inl = m >= 0; g = np.random.default_rng(8); mv = []
    for _ in range(10): r, t = g.uniform(1, 5, len(ra)) / 60, g.uniform(0, 2 * np.pi, len(ra)); mv.append((member(ra + (r * np.cos(t))[:, None] / np.cos(np.radians(dec)), np.clip(dec + (r * np.sin(t))[:, None], -89.9, 89.9))[0] >= 0).mean())
    ids = np.where(w == 0, cen["id1"][m], cen["id2"][m]); k = np.searchsorted(z["id"], ids).clip(0, len(z["id"]) - 1); assert (z["id"][k][inl] == ids[inl]).all(); clean = lambda line: inl & (z["ruwe"][k] < line) & (np.nan_to_num(z["peaks"][k]) <= 2) & ~np.isfinite(z["comp_th"][k]) & ~z["solved"][k]; left, left11 = clean(1.4), clean(1.1); c = np.array([r["cls"] for r in R]); a = np.array([r["a"] for r in R]); V = np.array([r["V"] for r in R]); d = np.array([r["d"] for r in R]); acc = np.array([r["acc"] for r in R])
    say = lambda t, r: print("%-28s known %3d, in the census list %3d, left after the marks %3d | S %.2f +- %.2f  f %.3f  model P %.3f | KEEP %.2f +- %.2f (68 %%: %.2f to %.2f)" % (t, r["n"], r["inlist"], r["left"], r["S"], r["eS"], r["f"], r["P"], r["keep"], r["err"], r["lo"], r["hi"])); q = c == "control"; print("controls %d, in the census list %d = %.0f %% | moved places %.3f %%" % (q.sum(), inl[q].sum(), 100 * inl[q].mean(), 100 * np.mean(mv)))
    main = keep(R, inl, left, P); say("tight, 3 to 100 au", main); test = keep(R, inl, left, P, "test"); say("test, 300 to 2,000 au", test)
    for t, s in (("3 to 10 au", a < 10), ("10 to 30 au", (a >= 10) & (a < 30)), ("30 to 100 au", a >= 30), ("brighter than V 9", V < 9), ("fainter than V 9", V >= 9), ("nearer than 75 pc", d < 75), ("farther than 75 pc", d >= 75), ("without an acceleration", ~acc)): say("  " + t, keep(R, inl, left, P, sel=s))
    say("  RUWE under 1.10", keep(R, inl, left11, P11)); t = (c == "tight") & inl; print("marks of the %d tight ones in the census list: RUWE over 1.4 %d, double images over 2 %% %d, seen as two %d, solved %d" % (t.sum(), (z["ruwe"][k][t] > 1.4).sum(), (z["peaks"][k][t] > 2).sum(), np.isfinite(z["comp_th"][k][t]).sum(), z["solved"][k][t].sum()))
    print("K1", (c == "tight").sum() >= 60 and q.sum() >= 60 and inl[q].mean() >= .4, "| K2 %.1f errors" % (abs(test["keep"] - 1) / test["err"] if test["err"] > 0 else np.inf), "| K3", np.mean(mv) < .01); json.dump(dict(main=main, test=test), open(X / "wbm24_keep.json", "w"), default=float)
