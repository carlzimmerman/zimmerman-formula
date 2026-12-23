"""KWH1 step 4: lone pairs with the whole halo of the soft-where-held clock. WGH1's draws, rows and score, CLF5's runT; FROZEN_CRITERIA.md section 4, DEPARTURES.md. No lensing, no cluster.
All charge that light puts inside the pair's distance is pushed. What is left of the push at a distance is this lane's own clock outside a halo with X = 20: left = d^2 u(d)/((1 + X) G M_b/...) = pull of the clock over the pull of the whole halo, never above 1; inside the halo 1.
python3 -B kwh1_pairs.py known | run | [yuk] -> kwh1_pairs_*.json, .out. Pairs of the simulated universe from _external_data/ktp1/sc (made by MGP1's own program)."""
import os, sys, math, json; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP)
os.environ.setdefault("MGP1_SCRATCH", os.path.join(REPO, "_external_data", "ktp1", "sc")); os.environ.setdefault("WGH1_TREE", os.path.join(REPO, "_external_data", "kwh1", "tree", "closure_2026_12_22", "MGP1_many_galaxy_pairs"))
_a = sys.argv; sys.argv = ["x"]; sys.path[:0] = [os.path.join(UP, "CLF5_lone_galaxies_weigh_the_clock"), HERE]; import clf5_pairs as C5; sys.argv = _a
from clf5_pairs import *; import kwh1_table as K, kwh1_lib as K0; HERE = K.HERE; LG = []; BAD = 0; TH3 = (.8, .5, .95); MU7 = (2., 3.5, 5., 6.3, 8., 10., 16.); XL = 20.
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
NM_ = int((K.MT < 1).sum()); LMT = np.log(K.MT[:NM_]); LY = np.linspace(-9.5, 3., K.NL); _l = {}
def left(th):
    """what is left of the push, on ln m and ln y (y = mu d): the clock's own pull u outside the halo with X = 20, times r^2 over 1 + X; from the outside table, whose curves run through the halo's end"""
    if th in _l: return _l[th]
    f = f"{K.STORE}/left_{th:g}.npy"
    if os.path.exists(f): _l[th] = np.load(f); return _l[th]
    K0.outside(th); OU = K0._OU.reshape(K.NL, K.NA); o = np.zeros((NM_, K.NL)); y = np.exp(LY)
    for i in range(NM_):
        z = np.load(f"{K.STORE}/w_{th:g}_{i:03d}.npz")["o"]; j = int(np.nanargmin(abs(np.log(z[:, 6] / XL)))); X, R = z[j, 6], z[j, 1]; m = K.MT[i]; yR = m * R; uR = (1 + X) / R ** 2; q = np.interp(math.log(yR), LY, np.arange(K.NL)); k = min(int(q), K.NL - 2); w = q - k; row = (1 - w) * OU[k] + w * OU[k + 1]; a = np.interp(math.log(uR), row, np.arange(K.NA)); c = min(int(a), K.NA - 2); v = a - c; lu = (1 - v) * OU[:, c] + v * OU[:, c + 1]
        o[i] = np.where(y <= yR, 1., np.minimum(np.exp(lu) * (y / m) ** 2 / (1 + X), 1.))
    np.save(f + ".tmp.npy", o); os.replace(f + ".tmp.npy", f); _l[th] = o; return o
def lf(th, m, y):
    """bilinear in ln m, ln y"""
    T_ = left(th); a = np.clip(np.interp(np.log(m), LMT, np.arange(NM_)), 0, NM_ - 1.001); b = np.clip((np.log(y) + 9.5) / 12.5 * (K.NL - 1), 0, K.NL - 1.001); i, j = a.astype(int), b.astype(int); u, v = a - i, b - j; return (1 - u) * ((1 - v) * T_[i, j] + v * T_[i, j + 1]) + u * ((1 - v) * T_[i + 1, j] + v * T_[i + 1, j + 1])
def runW(T, t, mu, foot, th, ton=0., held=None, dt=.004, power=1.5, eps=5., yuk=False):
    """clf5_pairs.runT with every charge pushed and the push left over from this lane's clock"""
    b1, b2 = 1.3 * 10 ** T["l1"], 1.3 * 10 ** T["l2"]; h6 = (m6(b1, foot), m6(b2, foot)); r1, r2 = rM(b1, foot), rM(b2, foot); r, v = T["r"].copy(), T["v"].copy(); n = int(round(t / dt)); h = t / n * GYR
    def acc(r, i):
        d = np.sqrt((r * r).sum(1)); m1, m2 = np.maximum(menc(T["M1"], T["Rv1"], d), b1), np.maximum(menc(T["M2"], T["Rv2"], d), b2); p = m1 + m2
        if i * t / n >= ton - 1e-9:
            k = mu * (1 + Zt(i * t / n)) ** power / 1e3; Q1, Q2 = m1 - b1, m2 - b2
            if held is None: q1, q2 = np.minimum(h6[0], d * np.sqrt(A0K[foot] / (G * np.maximum(Q2, 1e6)))), np.minimum(h6[1], d * np.sqrt(A0K[foot] / (G * np.maximum(Q1, 1e6))))
            else: q1 = q2 = np.full(len(d), float(held))
            if yuk: l1 = l2 = (1 + k * d) * np.exp(-k * d)
            else: l1, l2 = lf(th, k * r1, k * d), lf(th, k * r2, k * d)
            p = p - (l1 * Q1 * q2 / (1 + q2) + l2 * Q2 * q1 / (1 + q1))
        return r * (-G * p / (d * d + eps * eps) / d + ML.OL * ML.H0 ** 2)[:, None]
    a = acc(r, 0)
    for i in range(n): v += .5 * h * a; r += h * v; a = acc(r, i + 1); v += .5 * h * a
    return dict(T, r=r, v=v)
def job(a):
    """widths in every draw for one row"""
    f, nm, mu, al, th, yuk = a; T = ML.truepairs(); T = dict(T, M1=T["M1"] * al, M2=T["M2"] * al, Rv1=T["Rv1"] * al ** (1 / 3), Rv2=T["Rv2"] * al ** (1 / 3)); o = dict(WS.FR[nm]); b = o.pop("back", False); T = ML.run(T, T8, dt=.004, back=True) if b else T; q = ML.run(T, T8, mu=None, foot=f, dt=.004) if mu is None else runW(T, T8, mu, f, th, yuk=yuk, **o); return [ML.widths(ML.project(q, seed=5 if k == 0 else 4 + k))[0][0].tolist() for k in WS.SD]
def saved(a):
    """job, kept on disk so that a restart loses nothing"""
    p = f"{K.STORE}/pair/" + "_".join(str(x).replace(" ", "-") for x in a) + ".json"
    if os.path.exists(p): return json.load(open(p))
    v = job(a); os.makedirs(os.path.dirname(p), exist_ok=True); json.dump(v, open(p + ".tmp", "w")); os.replace(p + ".tmp", p); return v
def grade(R, f, mu, th, yuk=False):
    """CLF5's score of a push: weakest row, published draw or the mean of the others, over both halo weights; the blind program of MGP1 is not run (criteria)"""
    z = np.load(os.path.join(EXT, "wgh1", "score.npz")); D, p0 = z["D"], np.log(z["p"]); i = FT.index(f); FRn, DRn = list(WS.FR), list(WS.DR); o0 = np.zeros(4); c = []
    for nm, al, er in ALPHA:
        a, s = .5 * math.log(al), .5 * er / al; X = []
        for k in WS.SD:
            lp = [np.log(R[f, n, mu, 1., th, yuk][k]) - p0[i, r, 0, k] for r, n in enumerate(FRn)]; q = np.log(R[f, "main", mu, al, th, yuk][k]) - np.log(R["canonical", "main", None, al, 0, False][k]); N = [WS.score(D[r, k, 0], D[r, k, 1], o0, a, s) for r in range(len(DRn))]
            X.append(pick({**{n: (WS.score(D[r, k, 0], D[r, k, 1], lp[0], a, s), N[r]) for r, n in enumerate(DRn)}, **{n: (WS.score(D[0, k, 0], D[0, k, 1], lp[r], a, s), N[0]) for r, n in enumerate(FRn) if r}, "halos times alpha": (WS.score(D[0, k, 0], D[0, k, 1], q, a, s), N[0])}))
        c += [(max(X[0][2], 0) ** .5, f"published draw, {X[0][0]}, {nm}"), (max(np.mean([x[2] for x in X[1:]]), 0) ** .5, f"other draws, {nm}")]
    return min(c), c
if __name__ == "__main__":
    mode = sys.argv[1]; from concurrent.futures import ProcessPoolExecutor; NP = int(os.environ.get("NPROC", 3))
    if mode == "known":
        z = np.load(os.path.join(EXT, "wgh1", "score.npz")); T = ML.truepairs(); q = WS.fc(("canonical", "main", 3.5, 1.)); w = np.abs(np.log(np.array(q)) - np.log(z["p"][0, 0, 6])).max(); ck(w < 1e-6, f"MGP1's replay at mu 3.5 on the saved pairs gives WGH1's stored widths: largest difference {w:.1e} in ln")
        a = runT(T, .8, 6.3, "alt", edge=False); b = runW(T, .8, 6.3, "alt", .8, yuk=True); w = np.abs(a["r"] - b["r"]).max(1); ck((w > 1e-4).sum() <= 2, f"runW with (1 + mu d) exp(-mu d) is CLF5's runT without an edge, 0.8 Gyr: {(w > 1e-4).sum()} of {len(w)} pairs differ by more than 1e-4 kpc (pairs caught inside the 5 kpc smoothing blow up rounding)")
        a = runT(T, .2, 6.3, "alt", edge=False); b = runW(T, .2, 6.3, "alt", .8, yuk=True); w = np.abs(a["r"] - b["r"]).max(); ck(w < 1e-9, f"the same after 0.2 Gyr, every pair: largest difference {w:.1e} kpc")
        y = np.array([.3, 1., 2., 4.])
        for th in TH3: P(f"    theta {th:g}: left of the push at mu d = 0.3, 1, 2, 4 for m 0.05: " + " ".join(f"{x:.3f}" for x in lf(th, np.full(4, .05), y)) + "; m 0.15: " + " ".join(f"{x:.3f}" for x in lf(th, np.full(4, .15), y)) + "; (1 + y) exp(-y): " + " ".join(f"{(1 + x) * math.exp(-x):.3f}" for x in y))
    else:
        yk = mode == "yuk"; ths = TH3 if not yk else (.8,); assert "ALL PASS" in open(HERE + "/kwh1_pairs_known.out").read(); [left(th) for th in TH3]
        J = [(f, n, m, 1., th, yk) for f in FT for m in MU7 for th in ths for n in WS.FR] + [(f, "main", m, al, th, yk) for _, al, _e in ALPHA for f in FT for m in MU7 for th in ths] + [("canonical", "main", None, al, 0, False) for _, al, _e in ALPHA]
        q_ = json.load(open(HERE + "/kwh1_light_real.json"))["light"]; J.sort(key=lambda j: 0 if j[2] is None else 1 + min(q_[f][f"{j[4]:g}"][MU7.index(j[2])] for f in FT))      # only the order: settings that light allows come first
        with ProcessPoolExecutor(NP) as ex: R = dict(zip(J, ex.map(saved, J)))
        out = {}; P("Pairs, " + ("the push with (1 + mu d) exp(-mu d)" if yk else "the push from this lane's clock") + "; score beyond no slow fall. mu: " + " ".join(f"{m:g}" for m in MU7))
        for f in FT:
            for th in ths: g = [grade(R, f, m, th, yk) for m in MU7]; out[f"{f}|{th:g}"] = [x[0][0] for x in g]; P(f"{f} theta {th:g}: " + " ".join(f"{x[0][0]:.2f}" for x in g) + "   (" + g[3][0][1] + "); all four at 6.3: " + " ".join(f"{c[0]:.2f}" for c in g[3][1]))
        json.dump(dict(mu=MU7, S=out), open(f"{HERE}/kwh1_pairs_{mode}.json", "w"), indent=0)
    P("ALL PASS" if not BAD else f"{BAD} FAIL"); P("Termination line: KWH1; " + K.END); open(f"{HERE}/kwh1_pairs_{mode}.out", "w").write("\n".join(LG) + "\n"); sys.exit(BAD > 0)
