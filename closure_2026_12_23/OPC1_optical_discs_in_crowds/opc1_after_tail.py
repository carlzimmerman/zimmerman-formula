"""OPC1, AFTER THE FACT: do all lone discs in crowds shift alike (a change of the law's scale by place would do that), or do a few turn far too slow?
python3 -B -W ignore opc1_after_tail.py -> opc1_after_tail.out"""
from opc1_after_radio import *; import opc1_law as W; Q.L_.clear(); from scipy.optimize import linprog; import opc1_lib as LB
EX.update(extras()); RNG = np.random.default_rng(8)
def loose():
    """misses with no limit at all: (name, r, w, N, y, lone, pos, group, S, companion), spread in a dict"""
    M0 = K.Map; o = []
    for src in ("fashi", "alfalfa"): t = K.discs(src); m = K.Map(t, "canonical", cut=1e9); u = f[src + "_use"]; N = m.N[u]; N = N[:, np.abs(N).sum(0) > 0]; o.append((src, (m.u * m.sd)[u], m.sd[u] ** -2., N, f[src + "_y"][u], f[src + "_lone"][u], t["pos"][u], m.cell[u], m.S[u], nr[src][1][u] < .5))
    t = sample(); v, S = W.miss(t, "canonical"); t["v"] = v; r, w, N, s = weigh(t, (), cut=1e9); n_ = np.load(X + "/opc1/near_optical.npz"); ix = {q: n for n, q in enumerate(n_["sga_id"])}; ne = n_["near"][:, [ix[q] for q in t["sga_id"]]]; o.append(("desi", r, w, N, t["y8"], ne[2] >= 1, t["pos"], np.digitize(t["D"], np.quantile(t["D"], np.linspace(0, 1, 11)[1:-1])), S, ne[1] < .5)); SP["desi"] = s; return o
SP = {}; A = loose()
def lim(a, how, c=3.):
    r, w = a[1], a[2]; s = w ** -.5 * (SP.get(a[0], 1.)); z = r / s
    if how == "drop": k = np.abs(z) <= c; return tuple(v[k] if isinstance(v, np.ndarray) and len(v) == len(k) else v for v in a)
    return (a[0], np.clip(z, -c, c) * s if how == "pull in" else r, *a[2:])
say("how the far misses are handled (radio joined; optical), slope of lone discs:")
for how, c in (("as they are", 0), ("pull in", 3.), ("drop", 3.), ("pull in", 2.), ("drop", 2.), ("pull in", 1.)):
    B_ = [lim(a, how, c) for a in A]; j1, j2 = join(B_[:2]), join(B_[2:]); k = {}
    # what a true shift of all discs alike comes back as, with the same handling: planted on dealt misses
    g = []
    for _ in range(12): D_ = [deal(a, RNG) for a in A]; P0 = [lim(a, how, c) for a in D_]; P1 = [lim((a[0], a[1] + q * a[4], *a[2:]), how, c) for a, q in zip(D_, (-.0285, -.0285, -.0096))]; g.append([(two2(P1[:2]) - two2(P0[:2])) / -.0285, (two2(P1[2:]) - two2(P0[2:])) / -.0096]) if False else g.append([(join(P1[:2])[2][0] - join(P0[:2])[2][0]) / -.0285, (join(P1[2:])[2][0] - join(P0[2:])[2][0]) / -.0096])
    g = np.mean(g, 0); say(f"   {how:12s} at {c:.0f}:  radio {j1[2][0]:+.4f} +- {j1[3][0]:.4f}, a shift of all alike comes back at {g[0]:.2f} -> {j1[2][0] / g[0]:+.4f};  optical {j2[2][0]:+.4f} +- {j2[3][0]:.4f}, {g[1]:.2f} -> {j2[2][0] / g[1]:+.4f}")
say("lone discs, parts of the misses: share per unit of y of discs far too slow / far too fast (below -2, above +2 spreads), and the slope among the middle ones")
for a in A:
    s = a[2] ** -.5 * SP.get(a[0], 1.); z = a[1] / s; k = a[5]; N, p, y = a[3][k], a[6][k], a[4][k]; o = []
    for nm, q in (("too slow", (z < -2) * 1.), ("too fast", (z > 2) * 1.)): v = q[k]; b, h = slope(v, np.ones(k.sum()), N, y); r = v - N @ np.linalg.lstsq(N, v, rcond=None)[0]; o.append(f"{nm} {v.mean():.3f}, {b:+.3f} +- {cubes(p, h * r, np.random.default_rng(3), shifts=4):.3f}")
    t3 = [z[k][(y >= lo) & (y <= hi)] for lo, hi in zip(np.quantile(y, [0, 1 / 3, 2 / 3]), np.quantile(y, [1 / 3, 2 / 3, 1]))]; say(f"   {a[0]:8s} " + "; ".join(o) + "; quantiles 5 16 50 84 95 of the misses (spreads), empty / middle / crowded third: " + " / ".join(np.round(np.quantile(q, [.05, .16, .5, .84, .95]), 2).astype(str).tolist().__str__().replace("'", "") for q in t3))
# own entry of the disc in 2MRS out to 1,000 km/s (39 per cent of FASHI's own entries miss 300): flags redone
say("lone flag with the disc's own 2MRS entry taken out to 1,000 km/s:"); a_ = np.genfromtxt(K.M2, delimiter=",", names=True); from opc1_discs import cmb, CC, u as un
D = cmb(a_["cz"] / CC, a_["RAJ2000"], a_["DEJ2000"]) * CC / 70; k = (D > 5) & (D < 140); k[k] &= a_["Ktmag"][k] - 5 * np.log10(D[k] * 1e5) < -24; U, Dk = un(a_["RAJ2000"], a_["DEJ2000"])[k], D[k]; mk = -.4 * (a_["Ktmag"][k] - 5 * np.log10(Dk * 1e5) - 3.28) - .2; T = cKDTree(U); R_ = []
for a in rad():
    s = a[0]; q = np.flatnonzero(f[s + "_use"]); p = un(f[s + "_ra"][q], f[s + "_dec"][q]); d, ms = f[s + "_D"][q], f[s + "_ms"][q]; lo, co = np.ones(len(q), bool), np.zeros(len(q), bool)
    for i, L in enumerate(T.query_ball_point(p, 1. / d)):
        if L: L = np.array(L); x_ = np.linalg.norm(U[L] - p[i], axis=1); dv = np.abs(Dk[L] - d[i]) * 70; g = ~((x_ < 60 / 206265) & (dv < 1000)) & (mk[L] > ms[i]); lo[i] = not (g & (dv < 1000)).any(); co[i] = (g & (dv < 500) & (x_ * d[i] < .5)).any()
    say(f"   {s}: lone {int(a[5].sum())} -> {int(lo.sum())}, companions {int(a[9].sum())} -> {int(co.sum())}"); R_.append((*a[:5], lo, *a[6:9], co))
put("   radio, flags redone", R_); put("   radio, line shape and size out, flags redone", [(*a[:5], b[5], *a[6:9], b[9]) for a, b in zip(rad(("shape", "size")), R_)])
open(HERE + "/opc1_after_tail.out", "w").write("\n".join(Q.L_) + "\n")
