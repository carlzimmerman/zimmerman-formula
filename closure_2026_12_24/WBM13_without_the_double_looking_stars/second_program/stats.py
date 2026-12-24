"""Second program: both readings of every made-up sky, for each case of skies, list and set of pairs kept. No real speed is read.
python3 -B stats.py PART OF     (work shared among OF processes; what is there already is skipped)   -> T_CASE_LIST_KEEP.npz"""
from readings import *
import time
KEEPS = ("all", "main", "p5", "post", "red05", "ruwe", "mg4")


def keeps(L):
    """which pairs stay. main: chance of a double by my sign (mirror) at most 0.2. post: the rule's own words, chance that a hidden star reddens a star by more than 0.03, from my skies' weights"""
    l = L.l; Z = np.load(os.path.join(TMP, "sign.npz")); p, x = Z[l + "|p"], Z[l + "|x"]; q = 1 - (1 - p[0]) * (1 - p[1]); s = np.load(os.path.join(TMP, "post_main_%s.npz" % l))["show"]; s = 1 - (1 - s[0]) * (1 - s[1]); m = q <= .2
    return dict(all=np.ones(len(q), bool), main=m, p5=q <= .5, post=s <= .2, red05=(x < .05).all(0), ruwe=m & (L.p["R"] < 1.05).all(0), mg4=m & (L.p["MG"] > 4).all(0)), q, s


def todo():
    a = [(c, l, k, 64) for k in ("all", "main") for c in ("main", "blind") for l in WIDE] + [("main", l, k, 40) for k in ("post", "p5", "red05", "ruwe", "mg4") for l in WIDE] + [(c, l, "main", 40) for c in ("more", "fewer") for l in WIDE]
    return a + [("blind", l, "post", 40) for l in WIDE]


if __name__ == "__main__":
    i, n = int(sys.argv[1]), int(sys.argv[2]); LL = {}
    for c, l, k, m in todo()[i::n]:
        o = os.path.join(TMP, "T_%s_%s_%s.npz" % (c, l, k))
        if os.path.exists(o): continue
        if l not in LL: L = List(l); LL[l] = (L, keeps(L)[0])
        t = time.time(); L, K = LL[l]; V = {g: np.load(os.path.join(TMP, "sky_%s_%s_%s.npy" % (c, l, g)))[:m] for g in ("N", "B_canonical", "B_alt")}; r = {}
        for f in FOOTS:
            M = L.match(f, K[k])
            for h, g in (("N", "N"), ("B", "B_" + f)): r[f + "|f" + h] = fitted(V[g], L, f, K[k]); r[f + "|m" + h] = matched(V[g], M)
        np.savez(o, **r); print(c, l, k, "%.0f s" % (time.time() - t), {q: round(float(v.mean()), 4) for q, v in r.items()}, flush=True)
