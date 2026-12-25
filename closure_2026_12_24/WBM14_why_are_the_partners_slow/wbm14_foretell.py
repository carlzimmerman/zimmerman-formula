#!/usr/bin/env python3
"""WBM14 part B: made-up skies whose hidden stars ask colours and RUWE (`ruwe`), read with skies that ask the colours only (`main`): how slow do the partners look, how large a gap opens, how far do the two readings move? And the real pairs read with `ruwe` skies.
python3 -B wbm14_foretell.py skies FOOT CUT      made-up skies only -> _external_data/wbm14/foretell_FOOT_CUT.npz, printed
python3 -B wbm14_foretell.py real FOOT CUT       the real pairs, skies `ruwe` -> wbm14_ruwe_FOOT_CUT.json"""
from wbm14_kind import *
from wbm13_weak import gapword, GP


def skyR(z, h): f = sorted(x for x in os.listdir(O14) if x.startswith("ruwe_%s_" % z)); return np.concatenate([np.load(os.path.join(O14, x))[h] for x in f]).astype(float)


def slow(x, s): return wmid(x[:, s["b"]], s["w3"]) - np.median(x[:, s["b"]], 1)


if __name__ == "__main__":
    what, f, cu = sys.argv[1:4]; P = props(); K = keep(cu); fn = os.path.join(O14, "foretell_%s_%s.npz" % (f, cu))
    if what == "skies":
        D = {}
        for z in ZA:
            p = cut(P[z], K[z]); s = sets(p, z, f)
            for h in ("N", "B_" + f):
                V = skyR(z, h)[:, K[z]]; m = sky("main", z, h, len(V))[:, K[z]]; x, y = np.log(np.maximum(V, 1e-4)), np.log(np.maximum(m, 1e-4))
                if h == "N":
                    d = slow(x, s); e = slow(y, s); D[z + "|slow"] = np.array([d.mean() - e.mean(), d.std(ddof=1)]); a = lambda q: np.median(q[:, s["b"]], 1); D[z + "|level"] = np.array([a(x).mean() - a(y).mean()]); print(f, cu, z, "strong pairs, `ruwe` against `main`: all %+.4f; partners minus all %+.4f (one sky's error %.4f); weak pairs %+.4f" % (D[z + "|level"][0], *D[z + "|slow"], (np.median(x[:, s["all"]], 1).mean() - np.median(y[:, s["all"]], 1).mean())))
                for k, v in values(p, s, V, f).items(): D["%s|%s|%s" % (z, h[0], k)] = v
        np.savez(fn, **D); M = dict(np.load(os.path.join(O13, "val_%s_main_%s.npz" % (f, cu)))); e = {z: D[z + "|slow"][1] ** -2 for z in ZA}; print(f, cu, "FORETOLD slowness of the partners, lists joined by their errors: %+.4f" % (sum(e[z] * D[z + "|slow"][0] for z in ZA) / sum(e.values())))
        for nm, zs in GP: S = {k: share(f, {z: D["%s|N|%s" % (z, k)].mean() for z in zs}, {z: M["%s|N|%s" % (z, k)] for z in zs}, {z: M["%s|B|%s" % (z, k)] for z in zs}, k, zs) for k in STEPS}; print("   made-up Newton pairs of `ruwe` read with `main` skies, %s: fit %+.2f, matched %+.2f, gap %+.2f" % (nm, S["fit"]["A"], S["matched"]["A"], S["matched"]["A"] - S["fit"]["A"]))
    else:
        v = dict(np.load(fn)); from wbm13_weak import read; R = {}
        for z in ZA: p = cut(P[z], K[z]); s = sets(p, z, f); R[z] = {k: q[0] for k, q in values(p, s, real(z)[K[z]][None], f).items()}; x = np.log(np.maximum(real(z)[K[z]], 1e-4))[None]; y = np.log(np.maximum(skyR(z, "N")[:, K[z]], 1e-4)); print(f, cu, z, "strong pairs over `ruwe` skies: all %+.3f, partners minus all %+.3f +- %.3f, partners %+.3f, weak %+.3f" % (np.median(x[:, s["b"]]) - np.median(y[:, s["b"]], 1).mean(), slow(x, s)[0] - slow(y, s).mean(), slow(y, s).std(ddof=1), wmid(x[:, s["b"]], s["w3"])[0] - wmid(y[:, s["b"]], s["w3"]).mean(), np.median(x[:, s["all"]]) - np.median(y[:, s["all"]], 1).mean()))
        json.dump(read(f, "ruwe", cu, R, v), open(os.path.join(HERE, "wbm14_ruwe_%s_%s.json" % (f, cu)), "w"), indent=1)
