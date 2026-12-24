"""Second program, after the reading: error of the gap from resampling the real pairs (no new value, no vote).   python3 -B resample.py -> resample.out"""
from readings import *
from power import T
from stats import keeps
g = np.random.default_rng(12); NB = 40
S = {}
for l in WIDE:
    L = List(l); K = keeps(L)[0]; v = real(l); lv = np.log(v)
    for k in ("all", "main"):
        for f in FOOTS:
            a, b, w = L.match(f, K[k]); i0 = np.flatnonzero(K[k]); o = []
            for _ in range(NB):
                j = g.choice(i0, len(i0)); c = np.bincount(j, minlength=len(v)).astype(float); q = frozen().gamma_fit(L.p["gN"][j].astype(float), v[j], f, np.random.default_rng(int(g.integers(1 << 30))))[0]; o.append((q, wmed(lv[a][None], np.maximum(c[a], 1e-9))[0] - wmed(lv[b][None], np.maximum(w * c[b], 1e-9))[0]))
            S[l, k, f] = np.array(o)
for nm, k, ls in (("never-used, all", "all", ("N",)), ("old, all", "all", ("U", "R")), ("all three, double-looking left out", "main", WIDE)):
    for f in FOOTS:
        t = T("main", k, f, ls); c = combine(t, f); D = {l: {r: t[l][r + "B"].mean() - t[l][r + "N"].mean() for r in "fm"} for l in ls}; J = [sum(c["w"][l] * S[l, k, f][:, i] / D[l][r] for l in ls) for i, r in enumerate("fm")]; print("%-36s %-9s error from the skies: fit %.2f matched %.2f gap %.3f | from resampling the real pairs: fit %.2f matched %.2f gap %.3f" % (nm, f, c["stf"], c["stm"], c["gaperr"], J[0].std(ddof=1), J[1].std(ddof=1), (J[1] - J[0]).std(ddof=1)))
