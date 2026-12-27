"""TID3, after the reading (no vote): attacks on "the hearts are round". python3 -B -W ignore tid3_attack.py -> tid3_attack.out, tid3_attack.json
1. The real stars themselves are drawn out by MOND's amount, cluster by cluster, along the line to the Galaxy's centre: does the reading find it? 2. Any eighth of the Galactic circle left out. 3. Other weights and other choices of hearts. 4. Thirds by size, mass, place, squeeze, own pull. 5. How uneven may the pull inside be?"""
from tid3_read import *
from tid2_after import real as places_of
assert os.path.exists(os.path.join(HERE3, "tid3_read.json")), "the reading comes first"
c, m = clusters(); H = radii(m); OUT, J = [], {}; say = lambda s: (print(s, flush=True), OUT.append(s)); Rk = 1e3 * c.Rgal.values
T = lambda a: askedof(a, c, H); N1, N2 = T("base"), T("Mnb"); N = .5 * (N1 + N2); P, E = N + T("heavier") - N1, N + T("edge") - N1; n = rings(H, c); sc = {a: (stretch(A0S[a], Rk) / stretch(A0S[a], R0_))[:, None] for a in "ca"}; M = {t: N + (T("M" + t) - N) * sc["a" if t == "ab" else "c"] for t in NAMES}
O = np.load(os.path.join(BIG2, "real_shapes.npz"))["all"]; k = np.isfinite(O[:, 0]) & np.all([np.isfinite(A[:, 0]) for A in (N, P, E, *M.values())], 0); lib = json.load(open(os.path.join(HERE3, "tid3_read.json")))["library"]
def U(O_, k_=k, B=60, sets=("cb", "cr", "ab"), n_=n): return {t: total(fits(O_, N, M[t], P, E, n_, k_, B=B), lib) for t in sets}
show = lambda r: "; ".join("%s K %+.2f +- %.2f, B %+.2f +- %.2f, heart alone %+.2f +- %.2f" % (t, *r[t]["K"][:2], *r[t]["B"][:2], *r[t]["H"]) for t in r)
base = U(O); J["as read"] = base; say("as read: " + show(base))
# 1. the real stars, drawn out
PL = [(i, p, q) for i, p, q in places_of(c, m)]
def drawn(s, seed=0, only=None):
    """every real cluster drawn out by (its stretch in MOND)^s along the line to the Galaxy's centre; the depth of a star is not known and is taken from another star of the same cluster"""
    g = np.random.default_rng([11, seed]); o = np.full((len(c), 9), np.nan)
    for i, p, q in PL:
        r = c.iloc[i]; V = side(r.l, r.b, r.distance_50); a = (1 + stretch(A0S["c"], Rk[i])) ** s - 1; e = [v[0] for v in V]; p0, q0 = p - np.median(p), q - np.median(q); d = g.permutation(np.r_[p0, q0])[:len(p0)] * g.choice([-1, 1], len(p0)); w = a * (d * e[0] + p0 * e[1] + q0 * e[2]); o[i] = shape(p + w * e[1], q + w * e[2])
    return o
O0 = drawn(0.); say("the same stars, not drawn out, through this step: " + show(U(O0, sets=("cb",)))); J["drawn"] = {}
for s in (.5, 1., -1.): r = U(drawn(s)); J["drawn"][str(s)] = r; say("the real stars drawn out by %+.1f times MOND's stretch: %s" % (s, show(r))); say("     change of U against the stars as they are: " + ", ".join("%s %+.2f (K), %+.2f (heart alone)" % (t, r[t]["K"][0] - base[t]["K"][0], r[t]["H"][0] - base[t]["H"][0]) for t in r))
# 2. parts of the sky
v = [U(O, k & ~((c.l.values >= a) & (c.l.values < a + 45)), B=2) for a in range(0, 360, 45)]; J["without an eighth"] = v; say("without one eighth of the Galactic circle at a time: " + "; ".join("%s K %.2f to %.2f, heart alone %.2f to %.2f" % (t, min(x[t]["K"][0] for x in v), max(x[t]["K"][0] for x in v), min(x[t]["H"][0] for x in v), max(x[t]["H"][0] for x in v)) for t in VOTE)); j8 = {t: (7 / 8 * sum((x[t]["K"][0] - np.mean([y[t]["K"][0] for y in v])) ** 2 for x in v)) ** .5 for t in VOTE}; J["error by eighths"] = j8; say("   error of U(K) from leaving out eighths: " + ", ".join("%s %.2f" % (t, j8[t]) for t in VOTE))
# 3. other choices
for nm, q in (("hearts with 15 stars or more", n[:, 0] >= 15), ("hearts with 50 stars or more", n[:, 0] >= 50), ("hearts with 3 to 30 stars", (n[:, 0] >= 3) & (n[:, 0] <= 30)), ("without the 50 clusters with most stars", c.n.values < np.sort(c.n.values)[-50]), ("within 25 degrees of the line, from the side", np.degrees(np.arcsin(abs(np.sin(c.f.values)))) < 25), ("less than 5 degrees off the plane", abs(c.b.values) < 5), ("5 degrees or more off the plane", abs(c.b.values) >= 5)): r = U(O, k & q); J[nm] = r; say("%-46s %4d clusters: %s" % (nm, (k & q).sum(), show(r)))
r = U(O, n_=np.where(n > 0, 30., 0.)); J["every cluster alike"] = r; say("%-46s %4d clusters: %s" % ("every cluster given the same weight", k.sum(), show(r)))
# 4. thirds
half = np.array([np.median(H[i]) for i in c.id]); own = 4.30091e-3 * .5 * c.M.values / np.maximum(half * c.RJ.values, .1) ** 2 / (OM_ ** 2 * R0_ ** 2 / Rk)
for nm, x in (("half-star radius over tidal radius", half), ("mass", c.M.values), ("age", 10 ** (c.age.values - 6)), ("distance from the Galaxy's centre, kpc", Rk / 1e3), ("squeeze of the disc", c.sq.values), ("own pull over the outside pull", own), ("distance from us", c.distance_50.values)):
    e = np.quantile(x[k], [0, 1 / 3, 2 / 3, 1])
    for a, b in zip(e[:-1], e[1:]): q = k & (x >= a) & (x <= b); r = U(O, q, sets=("cb",)); h = mean(O[q, 4], .5 / np.maximum(n[q, 0], 1), also=(N[q, 4], M["cb"][q, 4])); J.setdefault(nm, []).append([float(a), float(b), r["cb"], [float(y[0]) for y in h]]); say("%-42s %8.3g to %8.3g: heart %.4f +- %.4f (Newton %.4f, MOND %.4f); %s" % (nm, a, b, *[y[0] for y in h], show(r)))
# 5. the pull itself
s_ = {t: (stretch(A0S["a" if t == "ab" else "c"], R0_)) for t in VOTE}; J["unevenness"] = {t: [100 * base[t][f][i] * s_[t] for f in "KH" for i in (0, 1)] for t in VOTE}; say("how much stronger the pull is along the line than across it, in per cent, if the hearts answer as in the made-up clusters: " + "; ".join("%s %.1f +- %.1f (K), %.1f +- %.1f (heart alone), MOND asks %.1f" % (t, *J["unevenness"][t], 100 * s_[t]) for t in VOTE))
open(os.path.join(HERE3, "tid3_attack.out"), "w").write("\n".join(OUT) + "\n"); json.dump(J, open(os.path.join(HERE3, "tid3_attack.json"), "w"), indent=1)
