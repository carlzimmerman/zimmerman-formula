"""OPC1: two numbers for each set of discs. b = slope of log speed on y among LONE discs; s = step, companions less lone discs, with y in the same fit. Lone: no big galaxy heavier than the disc within 1 Mpc across and 1,000 km/s. Companion: one within 0.5 Mpc and 500 km/s. The rest enters only the slope of all. Speeds enter as misses against the law with everything but place taken out.
radio: KMP1's discs, its misses and its frame (2MRS, M_K below -24, 8 Mpc, 20 to 120 Mpc). optical: DESI speeds at 0.4 of the edge, big SDSS galaxies, 8 Mpc, z .012 to .105.
python3 -B -W ignore opc1_sky.py make            stores places, counts, flags (no speed beside them) -> _external_data/opc1/radio.npz
python3 -B -W ignore opc1_sky.py errors          expected errors from misses dealt again among discs of like distance
python3 -B -W ignore opc1_sky.py read            THE READING, once -> opc1_sky.json, opc1_sky.out"""
import sys, os; MODE = sys.argv[1] if len(sys.argv) > 1 else ""; sys.argv = ["x"]; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); from opc1_lib import *; from scipy.spatial import cKDTree; L_ = []
def say(*a): q = " ".join(map(str, a)); print(q, flush=True); L_.append(q)
def make():
    sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_22", "KMP1_kappa_as_a_gauge")); import kmp1 as K; a = np.genfromtxt(K.M2, delimiter=",", names=True); from opc1_discs import cmb; out = {}
    for src in ("fashi", "alfalfa"):
        t = K.discs(src); c = K.crowd(t); out[src + "_use"] = c[2]
        for q in ("ms", "mb", "x", "inc", "D", "ra", "dec", "pos"): out[f"{src}_{q}"] = t[q]
        # 2MRS places as in K.crowd
        ra, de, cz, kt = a[[n for n in a.dtype.names if n.lower().startswith("ra")][0]], a[[n for n in a.dtype.names if n.lower().startswith("de")][0]], a[[n for n in a.dtype.names if "cz" in n.lower() or n.lower() in ("v", "vhelio")][0]], a["Ktmag"]; D = cmb(cz / 299792.458, ra, de) * 299792.458 / 70; k = (D > 5) & (D < 140) & np.isfinite(kt); MK = np.where(k, kt - 5 * np.log10(np.maximum(D, 1e-3) * 1e5), 0); k &= MK < -24; U = K.unit(ra, de)[k]; Dk, MK = D[k], MK[k]; mk = -.4 * (MK - 3.28) - .2; T = cKDTree(U * Dk[:, None]); F = cKDTree(U); n8 = np.zeros(len(t["D"])); al = np.ones(len(n8), bool); cm = np.zeros(len(n8), bool)
        for i, L in enumerate(T.query_ball_point(t["pos"], 8.)):
            if L: L = np.array(L); own = (np.linalg.norm(U[L] - t["n"][i], axis=1) < 60 / 206265) & (np.abs(Dk[L] - t["D"][i]) * 70 < 300); n8[i] = (~own).sum()
        for i, L in enumerate(F.query_ball_point(t["n"], 1. / t["D"])):
            if L: L = np.array(L); own = (np.linalg.norm(U[L] - t["n"][i], axis=1) < 60 / 206265) & (np.abs(Dk[L] - t["D"][i]) * 70 < 300); al[i] = not (~own & (np.abs(Dk[L] - t["D"][i]) * 70 < 1000) & (mk[L] > t["ms"][i])).any()
        u = c[2]; q = np.polyfit(t["D"][u], n8[u], 2); mean = np.maximum(np.polyval(q, t["D"]), .1); out[src + "_y"] = np.log10(1 + n8 / mean); out[src + "_lone"] = al; v = 4 / 3 * np.pi * 512; print(src, "discs used", int(u.sum()), "; lone", round(al[u].mean(), 3), "; big galaxies within 8 Mpc, mean", round(n8[u].mean(), 2), "; spread of y", round(out[src + "_y"][u].std(), 3))
    sh = [((D[k] > lo) & (D[k] < hi)).sum() / (4 / 3 * np.pi * (hi ** 3 - lo ** 3)) for lo, hi in ((20, 60), (60, 90), (90, 120))] if False else [((Dk > lo) & (Dk < hi)).sum() / (4 / 3 * np.pi * (hi ** 3 - lo ** 3)) / .91 for lo, hi in ((20, 60), (60, 90), (90, 120))]; print("2MRS galaxies above the limit per cubic Mpc at 20-60, 60-90, 90-120 Mpc:", np.round(np.array(sh) * 1e3, 2).tolist(), "e-3"); np.savez(X + "/opc1/radio.npz", dens=np.array(sh), **out)
def radio(ft="canonical", **kw):
    """[(name, misses, weights, terms, y, lone, places, distance groups, S)] in log speed"""
    sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_22", "KMP1_kappa_as_a_gauge")); import kmp1 as K; f = np.load(X + "/opc1/radio.npz"); o = []; nr = np.load(X + "/opc1/near_radio.npz")
    for src in ("fashi", "alfalfa"): t = K.discs(src); m = K.Map(t, ft); u = f[src + "_use"] & (kw.get("lim", lambda t: True)(t)); N = m.N[u]; N = N[:, np.abs(N).sum(0) > 0]; o.append((src, (m.u * m.sd)[u], m.sd[u] ** -2., N, f[src + "_y"][u], f[src + "_lone"][u], t["pos"][u], m.cell[u], m.S[u], nr[src][1][u] < .5))
    return o
def optical(ft="canonical", R=8, extra=(), **kw):
    from opc1_law import miss; t = sample(**kw); l = np.load(X + "/opc1/lone.npy"); d = np.load(X + "/opc1/discs.npz"); l = l[np.searchsorted(d["sga_id"], t["sga_id"])] if (np.diff(d["sga_id"]) > 0).all() else np.array([dict(zip(d["sga_id"], l))[q] for q in t["sga_id"]]); f = np.load(X + "/opc1/near_optical.npz"); ix = {q: n for n, q in enumerate(f["sga_id"])}; ix = np.array([ix[q] for q in t["sga_id"]]); near = f["near"][:, ix]; l = near[2] >= 1.; t["v"], S = miss(t, ft); r, w, N, s = weigh(t, extra); return [("desi", r, w, N, t[f"y{R}"], l, t["pos"], np.digitize(t["D"], np.quantile(t["D"], np.linspace(0, 1, 11)[1:-1])), S, near[1] < .5)]
def strong(ft):
    """KMP1's discs above signal to noise 30 (ALFALFA's measure 24): the flags follow by place"""
    import kmp1 as K; f = np.load(X + "/opc1/radio.npz"); nr = np.load(X + "/opc1/near_radio.npz"); o = []
    for src, cut in (("fashi", 30), ("alfalfa", 0)):
        t = K.discs(src, snr=cut) if src == "fashi" else K.discs(src); m = K.Map(t, ft); d, i = cKDTree(f[src + "_pos"]).query(t["pos"]); assert (d < 1e-6).all(); u = f[src + "_use"][i]; N = m.N[u]; N = N[:, np.abs(N).sum(0) > 0]; o.append((src, (m.u * m.sd)[u], m.sd[u] ** -2., N, f[src + "_y"][i][u], f[src + "_lone"][i][u], t["pos"][u], m.cell[u], m.S[u], nr[src][1][i][u] < .5))
    return o
def two(a, o=None):
    """b among lone discs, s = step with y in the same fit; and the shares of each disc in both"""
    _, r, w, N, y, l, p, c, S, cp = a; r = r if o is None else r[o]; k = l; b, hb = slope(r[k], w[k], N[k], y[k]); k2 = l | cp; s, hs = slope(r[k2], w[k2], np.c_[N, y][k2], cp[k2] * 1.); al, ha = slope(r, w, N, y); H = np.zeros((3, len(r))); H[0, k] = hb; H[1, k2] = hs; H[2] = ha; return np.array([b, s, al]), H * r
def join(A, o=None, rng=None, n=0):
    v, e, HH, PP = [], [], [], []
    for a in A: q, H = two(a); v.append(q); e.append([cubes(a[6], h, np.random.default_rng(7), shifts=6) for h in H]); HH.append(H); PP.append(a[6])
    v, e = np.array(v), np.array(e); w = e ** -2 / (e ** -2).sum(0); m = (w * v).sum(0); er = np.array([cubes(np.concatenate(PP), np.concatenate([w[i, j] * HH[i][j] for i in range(len(A))]), np.random.default_rng(7), shifts=6) for j in range(3)]); return v, e, m, er
def deal(a, rng):
    o = np.arange(len(a[1]))
    for c in np.unique(a[7]): k = np.flatnonzero(a[7] == c); o[k] = k[rng.permutation(len(k))]
    return (a[0], a[1][o], a[2], *a[3:])
FULL = (-.0285, -.0096); REF_S = -.011
def crowdcut(A, q=.9): return [tuple(v[k] if isinstance(v, np.ndarray) and len(v) == len(k) else v for v in a) for a in A for k in [a[4] < np.quantile(a[4], q)]]
def lone75(A, R_=.75):
    nr, no_ = np.load(X + "/opc1/near_radio.npz"), np.load(X + "/opc1/near_optical.npz"); f = np.load(X + "/opc1/radio.npz"); o = []
    for a in A:
        if a[0] in ("fashi", "alfalfa"): n = nr[a[0]][2][f[a[0] + "_use"]]
        else: t = sample(); ix = {q: n for n, q in enumerate(no_["sga_id"])}; n = no_["near"][2][[ix[q] for q in t["sga_id"]]]
        o.append((*a[:5], n >= R_, *a[6:]))
    return o
def P_of(ra, op):
    p = [ra[2][0] / FULL[0]] + ([op[2][0] / FULL[1]] if op else []); e = [ra[3][0] / abs(FULL[0])] + ([op[3][0] / abs(FULL[1])] if op else []); p, e = np.array(p), np.array(e); w = e ** -2.; return float((w * p).sum() / w.sum()), float(w.sum() ** -.5)
word = lambda P, e: "THE PLACE" if P >= .5 and P / e >= 3 else "NOT THE PLACE" if P <= .5 and (1 - P) / e >= 3 else "CANNOT TELL"
step = lambda s, e: "A STEP" if s <= -3 * e else "NO STEP" if abs(s) < 2 * e and s - REF_S >= 2 * e else "CANNOT TELL"
def floor(J, e0): J[3][:] = np.maximum(J[3], e0); return J
E0 = dict(radio=np.array([.0066, .0038, .0051]), optical=np.array([.0047, .0045, .0040]))   # shuffles, before the reading
if __name__ == "__main__":
    if MODE == "make": make()
    if MODE == "errors":
        rng = np.random.default_rng(11)
        for nm, A in (("radio", radio()), ("optical", optical())):
            B = np.array([join([deal(a, rng) for a in A])[2] for _ in range(60)]); e = join([deal(a, rng) for a in A])[3]; say(nm, "discs", sum(len(a[1]) for a in A), "lone", sum(int(a[5].sum()) for a in A), "companions", sum(int(a[9].sum()) for a in A), "; middle S", np.round([np.average(a[8], weights=a[2]) for a in A], 3).tolist(), "; dealt again: lone slope, step, all", B.mean(0).round(4).tolist(), "+-", B.std(0).round(4).tolist(), "; by cubes", e.round(4).tolist())
    if MODE == "check":
        rng = np.random.default_rng(12); A, O = radio(), optical(); Z, Q = [], []
        for _ in range(40): a = [deal(q, rng) for q in A]; o = [deal(q, rng) for q in O]; Z.append(P_of(join(a), join(o))[0]); a2 = [(*q[:1], q[1] + FULL[0] * q[4] - .02 * q[9], *q[2:]) for q in a]; o2 = [(*q[:1], q[1] + FULL[1] * q[4] - .02 * q[9], *q[2:]) for q in o]; j1, j2 = join(a2), join(o2); Q.append((P_of(j1, j2)[0], j1[2][1], j2[2][1]))
        Z, Q = np.array(Z), np.array(Q); say("dealt again: P", round(Z.mean(), 3), "+-", round(Z.std(), 3), "; mean within", round(abs(Z.mean()) / Z.std() * 40 ** .5, 1), "of its errors; planted P = 1 and steps of -0.02 come back as", (Q.mean(0) - [Z.mean(), 0, 0]).round(3).tolist()); open(HERE + "/opc1_check.out", "w").write("\n".join(L_) + "\n")
    if MODE == "read":
        assert not os.path.exists(HERE + "/opc1_sky.json"), "read once"; H = {n: json.load(open(HERE + f"/opc1_halos_{n}.json")) for n in ("um", "tng")}; RES = {}
        for ft in ("canonical", "alt"):
            A, O = radio(ft), optical(ft); ra, op = floor(join(A), E0["radio"]), floor(join(O), E0["optical"]); P, e = P_of(ra, op); say(f"[{ft}]")
            for a, v, er in zip([*A, *O], [*ra[0], *op[0]], [*ra[1], *op[1]]): say(f"   {a[0]:8s} discs {len(a[1])}, lone {int(a[5].sum())}, companions {int(a[9].sum())}: slope of lone {v[0]:+.4f} +- {er[0]:.4f}; step {v[1]:+.4f} +- {er[1]:.4f}; slope of all {v[2]:+.4f} +- {er[2]:.4f}")
            for nm, J in (("radio", ra), ("optical", op)): say(f"   {nm} joined: slope of lone {J[2][0]:+.4f} +- {J[3][0]:.4f} ({J[2][0] / J[3][0]:+.1f}); step {J[2][1]:+.4f} +- {J[3][1]:.4f} ({J[2][1] / J[3][1]:+.1f}); slope of all {J[2][2]:+.4f} +- {J[3][2]:.4f}")
            W = word(P, e); say(f"   P, the place's share {P:+.2f} +- {e:.2f}: {W}; the step: {step(ra[2][1], ra[3][1])}"); V = {}
            for vn, f in {"1 optical left out": lambda: (ra, None), "2 radio tilt 60 to 80": lambda: (join(radio(ft, lim=lambda t: t["inc"] >= 60)), op), "3 radio beyond 60 Mpc": lambda: (join(radio(ft, lim=lambda t: t["D"] > 60)), op), "4 strong signals": lambda: (join(strong(ft)), op), "5 most crowded tenth out": lambda: (join(crowdcut(A)), join(crowdcut(O))), "6 lone by 0.75 Mpc": lambda: (join(lone75(A)), join(lone75(O)))}.items(): r_, o_ = f(); p, q = P_of(r_, o_); V[vn] = word(p, q); say(f"      {vn:26s} P {p:+.2f} +- {q:.2f} {V[vn]}; step {r_[2][1]:+.4f} +- {r_[3][1]:.4f}")
            for a, v, er in zip(A, ra[0], ra[1]): p, q = v[0] / FULL[0], er[0] / abs(FULL[0]); V[a[0]] = word(p, q) if {word(p, q), W} == {"THE PLACE", "NOT THE PLACE"} else W; say(f"      {a[0]} alone{'':15s} P {p:+.2f} +- {q:.2f} {word(p, q)}")
            x = np.r_[ra[2][:2], op[2][:2]]; ex = np.r_[ra[3][:2], op[3][:2]]; ch = lambda m: float((((x - m) / ex) ** 2).sum()); F = {"the place": [FULL[0], 0, FULL[1], 0], "the law as it stands": [0] * 4, **{f"halos, {n} {t_}": [H[n][f"radio|{t_}"]["lone"][0], H[n][f"radio|{t_}"]["step"][0], H[n][f"optical|{t_}"]["lone"][0], H[n][f"optical|{t_}"]["step"][0]] for n, t_ in (("um", "as the sky"), ("um", "least trimmed"), ("tng", "as the sky"))}}; say("   chi-square of the four numbers: " + "; ".join(f"{k} {ch(np.array(v)):.1f}" for k, v in F.items())); say(f"   check: radio slope of all {ra[2][2]:+.4f} against -0.0285: {abs(ra[2][2] + .0285) < .006}"); say(f"   WORD [{ft}]: {W}{', FRAGILE' if set(V.values()) != {W} else ''} / {step(ra[2][1], ra[3][1])}"); RES[ft] = dict(P=P, e=e, word=W, step=step(ra[2][1], ra[3][1]), radio=[ra[2].tolist(), ra[3].tolist()], optical=[op[2].tolist(), op[3].tolist()], variants=V)
        json.dump(RES, open(HERE + "/opc1_sky.json", "w"), indent=1); open(HERE + "/opc1_sky.out", "w").write("\n".join(L_) + "\n")
