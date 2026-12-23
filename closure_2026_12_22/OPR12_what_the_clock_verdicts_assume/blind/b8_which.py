"""Step 6: which sky is nearer the truth, and rows that try to break the count. No vote."""
from b0 import *
P = Out("b8_which.out"); z = np.load(BIG + "/gal.npz"); o = z["orph"]; g = M.simbase(); D = dict(np.load(BIG + "/desi_0.npz")); rng = np.random.default_rng(3); SK = dict(ASIS=("asis", 1.), FAST=("fast", 1.), OUT=("asis", 0.), HALF=("asis", .5), STRIP=("strip", 1.))
# 1. shape of the speeds in the two inner rings: slow orphans on top of faster pairs make a sharp middle. Free of the overall speed.
def shape(x, w):
    i = np.argsort(x); c = np.cumsum(w[i]); c /= c[-1]; q = [x[i][np.searchsorted(c, p)] for p in (.25, .5, .75)]; return q[0] / q[2]
P("shape of the speeds, 25th over 75th per cent point of |speed| (a plain bell without a floor: 0.277); smaller = sharper middle")
for r in (0, 1, (2, 3)):
    inn = lambda T: np.isin(RING(T["R"]), r) & (np.abs(T["dv"]) < 600); k = inn(D); x = np.abs(D["dv"][k]) / M.scale(D["l1"][k], D["l2"][k]); s0 = shape(x, np.ones(len(x))); b = [shape(y, np.ones(len(y))) for y in x[rng.integers(0, len(x), (500, len(x)))]]; L = [f"DESI {s0:.3f}+-{np.std(b):.3f} ({len(x)} pairs)"]
    for s, (src, u) in SK.items():
        Z = np.load(BIG + f"/sim_{src}_0.npz"); a = []
        for j in (0, *range(2, 13)): S = {c: Z[f"{c}{j}"] for c in ("R", "dv", "l1", "l2")}; k = inn(S); w = np.where(o[Z[f"a{j}"]] | o[Z[f"b{j}"]], u, 1.)[k]; m = w > 0; a.append(shape((np.abs(S["dv"][k]) / M.scale(S["l1"][k], S["l2"][k]))[m], w[m]))
        L.append(f"{s} {np.mean(a):.3f}")
    P(f"  ring {r}: " + ", ".join(L))
# 2. weight: pairs with an orphan carry less halo in the model, so leaving them out lowers the measured share alpha. A rough factor from the halo masses alone.
Z = np.load(BIG + "/sim_asis_0.npz"); m = g["M"][Z["a0"]].astype(float) + g["M"][Z["b0"]]; q = o[Z["a0"]] | o[Z["b0"]]; fO = m.mean() / m[~q].mean(); fH = m.mean() / np.average(m, weights=np.where(q, .5, 1.)); gm = np.exp(np.log(m).mean() - np.log(m[~q]).mean()); P(f"mean halo mass of a pair, all over those without orphans: {fO:.3f} (geometric {gm:.3f}); half: {fH:.3f}. alpha .876 would read {.876 * fO:.3f} / {.876 * fH:.3f}")
# 3. scores with that weight, and with each ring left out
import io, contextlib
def S_(x, e, lp, al, er, k=slice(None)): a, s = .5 * math.log(al), .5 * er / al; x, e, lp = x[k], e[k], lp[k]; C = np.diag(e ** 2 + .0025) + s ** 2; y = x - lp - a; return math.sqrt(y @ np.linalg.solve(C, y))
MV = {k: {n: v for p in (0, 1) for n, v in np.load(BIG + f"/move_{k}_{p}.npz").items()} for k in ("asis", "fast", "strip")}; ui = {1.: 0, 0.: 1, .5: 2}
P("main row, published draw, score beyond no slow fall: as scored | with alpha moved by the factor above | without ring 1 | without ring 4")
for f in FT:
    for kd, mu in ((1, 0.), (1, 2.), (1, 3.5), (2, 3.5), (2, 5.), (2, 6.3), (2, 8.)):
        L = []
        for s, (src, u) in SK.items():
            X = np.load(BIG + f"/ratio_{s}.npz")["X"][0, 0]; lp = np.log(MV[src][f"{f}|{kd}|{mu:g}|main"][0, ui[u]] / MV[src]["none|main"][0, ui[u]]); fa = {0.: fO, .5: fH, 1.: 1.}[u]; v = []
            for al, k in ((.876, slice(None)), (.876 * fa, slice(None)), (.876, [1, 2, 3]), (.876, [0, 1, 2])): v.append(math.sqrt(max(S_(*X, lp, al, .127, k) ** 2 - S_(*X, np.zeros(4), al, .127, k) ** 2, 0)))
            L.append(f"{s} " + " ".join(f"{x:.1f}" for x in v))
        P(f"  {f} {'one' if kd == 1 else 'KWH1'} {mu:g}: " + "; ".join(L))
# 4. the clock's work done by the pairs of each kind
P("speed after 3.8 Gyr over the start's, no clock, rings 1 to 4: " + "; ".join(f"{s} " + " ".join(f"{x:.2f}" for x in MV[src]["none|main"][0, ui[u]] / MV[src]["start|main"][0, ui[u]]) for s, (src, u) in SK.items()))
P.close()
