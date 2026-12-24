#!/usr/bin/env python3
"""WBM9, strong pairs only (rules: FROZEN_CRITERIA.md sections 2 and 3): the correction, its cross-checks, mass or companion. Speeds of all other pairs are nan here.
  nice -n 10 python3 -B wbm9_strong.py        -> wbm9_strong.json"""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
from wbm9_lib import Lane, FOOTS, SAM, HERE, SHARED, ROOT, W, A0
from wbm9_check import library, companion_skies, templates, pattern, kind, TAUS


def extra(L):
    """per pair: misshapen images, dust, change of motion DR3 to DR4."""
    sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_23", "WBJ4_hidden_share_from_motion_changes")); import wbj4 as C4
    cats = np.load(os.path.join(SHARED, "cats.npz")); E = {}
    for s in "UR":
        S = np.load(os.path.join(W.EXT[s], "stage_A.npz")); sid = S["source_id"]; o = np.argsort(sid); g = [L.Z["%s_main|source_id%s" % (s, n)] for n in "12"]; k = [o[np.searchsorted(sid[o], i)] for i in g]; av = np.load(os.path.join(W.EXT[s], "AV_sfd98.npz"))["av"]; ipd = S["ipd_frac_multi_peak"]
        E[s] = dict(ipd=np.maximum(ipd[k[0]], ipd[k[1]]).astype(float), av=(av[k[0]] + av[k[1]]) / 2); q = C4.pairs(s, cats); x = C4.chi(q["D"], q["C"]); x = x / C4.scale(x, C4.bins(q)); i1, i2 = (cats["%s_raw|source_id%s" % (s, n)][q["ok"]] for n in "12"); T = {(min(a, b), max(a, b)): v for a, b, v in zip(i1.tolist(), i2.tolist(), x)}
        E[s]["change"] = np.array([T.get((min(a, b), max(a, b)), np.nan) for a, b in zip(g[0].tolist(), g[1].tolist())])
    return E


def main():
    L = Lane(); v = {s: L.real(s, "strong") for s in SAM}; rng = np.random.default_rng(11); J = {}; lib = library(L); C3, _ = companion_skies(L, lib, 48); E = extra(L); n = {s: len(L.P[s]["M"]) for s in SAM}; sky = [{s: L.sky("main", s, "N")[k] for s in SAM} for k in range(128)]
    for f in FOOTS:
        J[f] = o = {}

        def one(nm, **kw):
            D = L.design(f, **kw); S = np.array([L.beta(D, x) for x in sky]); b = L.beta(D, v) - S.mean(0); B = np.array([L.beta(D, v, w={s: rng.exponential(size=n[s]) for s in SAM}) for _ in range(300)]); e = np.maximum(S.std(0, ddof=1), B.std(0, ddof=1)); C = np.cov(B.T); o[nm] = dict(pairs=len(D["m"]), b=b.round(3).tolist(), error=e.round(3).tolist(), chi2_of_none=round(float(b @ np.linalg.inv(C) @ b), 1)); return D
        D = one("main"); one("near alone", samples="U"); one("far alone", samples="R"); one("close lists", samples=("cU", "cR")); one("close near", samples=("cU",)); one("close far", samples=("cR",)); one("above 8 a0", lim=8.0); one("brightness slope too", third=True); one("within 0.10 mag", xlim=.1); one("within 0.15 mag", xlim=.15)
        d = L.delta("U", o["main"]["b"]), L.delta("R", o["main"]["b"]); o["ln mass, spread and largest"] = [[round(float(x.std()), 3), round(float(abs(x).max()), 3)] for x in d]

        def slope(pick, get):
            Q = L.design(f, pick=pick); X = np.delete(Q["X"], 1, 1); X = X[:, (X != 0).any(0)]; return np.array([L.solve(X, np.log(np.concatenate([u[s][Q["ix"][s]] for s in "UR"])) - Q["m"])[0] for u in get])
        st = {s: L.P[s]["gN"] > 4 * A0[f] for s in "UR"}; P = L.P; half = {s: rng.random(n[s]) < .5 for s in "UR"}; med = lambda q: {s: q[s] > np.nanmedian(q[s][st[s]]) for s in "UR"}
        SP = {"random halves": half, "separation": med({s: P[s]["sep"] for s in "UR"}), "RUWE": med({s: P[s]["ruwe"] for s in "UR"}), "misshapen image": {s: E[s]["ipd"] > 0 for s in "UR"}, "change of motion": med({s: E[s]["change"] for s in "UR"}), "bright (MG < 4.5)": {s: P[s]["MGb"] < 4.5 for s in "UR"}, "dust": med({s: E[s]["av"] for s in "UR"}), "far against near": {"U": np.zeros(n["U"], bool), "R": np.ones(n["R"], bool)}}; o["splits"] = {}
        for nm, h in SP.items():
            ok = {s: np.isfinite(E[s]["change"]) if nm[:6] == "change" else np.ones(n[s], bool) for s in "UR"}; r = []
            for q in ({s: ~h[s] & ok[s] for s in "UR"}, {s: h[s] & ok[s] for s in "UR"}):
                a = slope(q, sky); r.append((float(slope(q, [v])[0] - a.mean()), a, int(sum((q[s] & st[s]).sum() for s in "UR"))))
            e = [x[1].std(ddof=1) for x in r]; df = r[1][0] - r[0][0]; ed = (r[1][1] - r[0][1]).std(ddof=1); o["splits"][nm] = dict(pairs=[r[0][2], r[1][2]], low=[round(r[0][0], 2), round(float(e[0]), 2)], high=[round(r[1][0], 2), round(float(e[1]), 2)], difference=round(df, 2), error=round(float(ed), 2), z=round(float(df / ed), 1))
        m, cv, T, _ = templates(L, D, C3, 48); y = pattern(L, D, v) - m; w, dc, q = kind(y, T, cv); o["pattern"] = dict(deciles=TAUS, real=y.round(3).tolist(), error=np.sqrt(np.diag(cv)).round(3).tolist(), templates={k: x.round(3).tolist() for k, x in T.items()}, chi2_and_scale={k: [round(z, 2) for z in x] for k, x in q.items()}, mass_better_by=round(dc, 2), word=w)
        for s in ("cU", "cR"):
            Dc = L.design(f, samples=(s,)); b0 = np.array([pattern(L, Dc, x) for x in sky]); o["pattern " + s] = dict(real=(pattern(L, Dc, v) - b0.mean(0)).round(3).tolist(), error=b0.std(0, ddof=1).round(3).tolist())
        print(f); [print("  ", k, x) for k, x in o.items() if k != "splits"]; [print("   split", k, x) for k, x in o["splits"].items()]; sys.stdout.flush()
    json.dump(J, open(os.path.join(HERE, "wbm9_strong.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
