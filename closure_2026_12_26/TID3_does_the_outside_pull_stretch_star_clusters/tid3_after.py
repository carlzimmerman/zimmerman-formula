"""TID3, looks that have no vote: made-up skies of MOND with the outside pull ring by ring, and hearts and middle rings against the direction of view for all sets.
python3 -B -W ignore tid3_after.py stars <nb | cb | cr | ab | qb> <number> -> _external_data/tid3/rings_<kind>_<number>.npz   (made-up skies only)
python3 -B -W ignore tid3_after.py sum -> tid3_after.out, tid3_after.json   (only after tid3_read.py has written its result)"""
from tid3_read import *
from tid2_after import RING, middle
def sky(c, H, kind, seed):
    """stars of one made-up sky, cluster by cluster: as made() of tid3_read.py, lists lose stars far out"""
    g = np.random.default_rng([78, seed]); T, S = (unevenlib(kind, d) for d in (.0342, .1))
    for i, r in enumerate(c.itertuples()):
        L = S if g.random() < np.clip(np.log(r.sq) / np.log(3.14), 0, 1) else T; age = 10 ** (r.age - 6); rho = H[r.id]; J, w = L.match(np.median(rho), r.M, age, r.faint, need=10, g=g); V = side(r.l, r.b, r.distance_50)
        for j in J[:12]:
            p, q = pool(L, [j], V, r.faint, age)
            if len(p) >= min(r.n, 25): break
        if len(p) < 15: continue
        q = q * g.choice([-1, 1]); x = np.hypot(p, q); o = np.argsort(x); s = np.clip(np.searchsorted(x[o], rho) + g.integers(-2, 2, len(rho)), 0, len(o) - 1); yield i, p[o[s]], q[o[s]]
if __name__ == "__main__":
    c, m = clusters(); H = radii(m)
    if sys.argv[1] == "stars":
        kind, seed = sys.argv[2], int(sys.argv[3]); S, K = np.zeros((len(c), len(RING) - 1)), np.zeros((len(c), len(RING) - 1))
        for i, p, q in sky(c, H, kind, seed): k = p * p + q * q < 1; p, q = p[k], q[k]; a, b = middle(p, q); p, q = p - a, q - b; r2 = np.maximum(p * p + q * q, 1e-12); j = np.clip(np.searchsorted(RING, np.sqrt(r2), side="right") - 1, 0, len(RING) - 2); np.add.at(S[i], j, (p * p - q * q) / r2); np.add.at(K[i], j, 1)
        np.savez(os.path.join(BIG3, "rings_%s_%d.npz" % (kind, seed)), id=c.id.values, S=S, K=K); print(kind, seed, int((K.sum(1) > 0).sum()), "clusters")
    else:
        assert os.path.exists(os.path.join(HERE3, "tid3_read.json")), "the reading comes first"; OUT, J = [], {}; say = lambda s: (print(s), OUT.append(s)); side_ = np.degrees(np.arcsin(abs(np.sin(c.f.values)))); G = np.random.default_rng(4)
        for grp, q in (("the 1,696", ~c.seen664.values), ("all 2,360", np.ones(len(c), bool)), ("all, seen from the side (within 30 degrees)", side_ < 30), ("all, end on (more than 60)", side_ > 60)):
            idx = np.flatnonzero(q); B = [G.choice(idx, len(idx)) for _ in range(300)]
            for kind in ("real", "nb", "cb", "cr", "ab", "qb"):
                z = [np.load(f) for f in (glob.glob(os.path.join(BIG2, "after_real_*.npz")) if kind == "real" else sorted(glob.glob(os.path.join(BIG3, "rings_%s_*.npz" % kind))))]; ring = lambda i: sum(a["S"][i].sum(0) for a in z) / np.maximum(sum(a["K"][i].sum(0) for a in z), 1); r, e = ring(idx), np.std([ring(b) for b in B], 0); J.setdefault(grp, {})[kind] = [r.tolist(), e.tolist()]; say("%-45s %-5s mean cos 2a in rings of %s tidal radii: %s" % (grp, kind, RING.round(1).tolist(), " ".join("%.3f+-%.3f" % x for x in zip(r, e))))
        O = np.load(os.path.join(BIG2, "real_shapes.npz"))["all"]; T = lambda a: askedof(a, c, H); N1 = T("base"); N = .5 * (N1 + T("Mnb")); E = N + T("edge") - N1; n = rings(H, c); sc = {a: (stretch(A0S[a], (1e3 * c.Rgal.values)) / stretch(A0S[a], R0_))[:, None] for a in "ca"}; M = {t: N + (T("M" + t) - N) * sc["a" if t == "ab" else "c"] for t in NAMES}; k = np.isfinite(O[:, 0]) & np.isfinite(N[:, 0]) & np.isfinite(E[:, 0]) & np.all([np.isfinite(A[:, 0]) for A in M.values()], 0)
        for j, nm in ((4, "heart"), (5, "middle ring")):
            J[nm] = []
            for lo in range(0, 90, 15): q = k & (side_ >= lo) & (side_ <= lo + 15); r = mean(O[q, j], .5 / np.maximum(n[q, j - 4], 1), also=(N[q, j], E[q, j], *[M[t][q, j] for t in NAMES])); J[nm].append([lo + 7.5, int(q.sum()), *[float(x[0]) for x in r]]); say("%-12s l direction %2d to %2d degrees from the line, %4d clusters: %.4f +- %.4f; Newton %.4f, thin edge lost %.4f; MOND %.4f %.4f %.4f %.4f (cb cr ab qb)" % (nm, lo, lo + 15, *J[nm][-1][1:]))
        open(os.path.join(HERE3, "tid3_after.out"), "w").write("\n".join(OUT) + "\n"); json.dump(J, open(os.path.join(HERE3, "tid3_after.json"), "w"), indent=1)
