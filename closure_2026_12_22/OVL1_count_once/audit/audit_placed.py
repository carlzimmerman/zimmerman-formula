#!/usr/bin/env python3
"""Audit of OVL1 light, fourth version with galaxies in their places. Own code; writes nothing.
   nice -n 5 python3 -W ignore -B audit_placed.py one | web | lens
one : one galaxy with its halo in two uniform outside pulls: axisymmetric finite elements (log r, angle), Newton steps on the convex energy, against own and the lane's formula
web : the web's pull on a 0.6 Mpc ball from linear and HMcode power, and from the kept particles with the matter inside the ball taken out
lens: the lane's lens step with other sizes of the outside pulls. kappa = 1/2 FITTED; footings never pooled"""
import os, sys, math, json, io, contextlib
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
MODE = sys.argv[1]; sys.argv = ["x"]
LANE = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); FN = os.path.join(LANE, "ovl1_placed.py"); C = os.path.join(LANE, "cache_light", "placed")
G, MS, MPC, CL = 6.6743e-11, 1.98847e30, 3.0856775814913673e22, 2.99792458e8
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
law = lambda b: b / 2 + np.sqrt(b * b / 4 + b)
src = open(FN).read(); LIB = {"__file__": FN, "__name__": "lib"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:src.index('if __name__ == "__main__" and ARG_')], FN, "exec"), LIB)


def state(N, P):
    """own point-by-point state. Stationary: (Fc'(y) + F'(T)) yhat = N, F'(T) uhat = P, T = y + u, F' = t^2/(1+t), Fc' = t/(1+t). N, P: (..., 3). Returns y + u"""
    n, p = np.linalg.norm(N, axis=-1), np.linalg.norm(P, axis=-1); T = law(p); q = np.clip(n - p, 0, None); y = np.where(q < 1, q / np.maximum(1 - q, 1e-9), 1e9); opened = T > n
    tot = y[..., None] * N / np.maximum(n, 1e-30)[..., None] + (T - y)[..., None] * P / np.maximum(p, 1e-30)[..., None]
    return np.where(opened[..., None], tot, N)


def own_formula(b, c, ev, pv, n=4000):
    mu = (np.arange(n) + .5) / n * 2 - 1; ph = math.pi * (1 + 5 ** .5) * np.arange(n); d = np.stack([np.sqrt(1 - mu ** 2) * np.cos(ph), np.sqrt(1 - mu ** 2) * np.sin(ph), mu], -1); o = []
    for bb, cc in zip(b, c): N = (bb + cc) * d + ev; o.append((((state(N, bb * d + pv)) - N) * d).sum(-1).mean())
    return np.array(o)


mn = lambda x: np.log1p(x) - x / (1 + x)


def galaxy(mb, foot, z=0.0):
    m = 10 ** float(np.interp(math.log10(mb), LIB["LB"], LIB["LM"])); H = 67.4e3 / MPC * math.sqrt(.315 * (1 + z) ** 3 + .685); R = (m * MS * G / (100 * H * H)) ** (1 / 3) / MPC; k = 5.71 * (m / (2e12 / .7)) ** -.084 * (1 + z) ** -.47; u = G * MS / MPC ** 2 / A0[foot]
    return (lambda r: u * mb / r ** 2), (lambda r: u * m * 5.41 / 6.41 * mn(np.minimum(r, R) * k / R) / mn(k) / r ** 2), m, R


def fem(bf, cf, e, p, m2, nr=130, nt=20, r0=.06, r1=12.):
    """total pull minus Newton's, radial part, mean over directions at the cell-centre radii. e, p: outside pulls along the axis (p signed)"""
    import scipy.sparse as sp; from scipy.sparse.linalg import splu
    t = np.linspace(math.log(r0), math.log(r1), nr); th = np.linspace(0, math.pi, nt + 1); nn = nr * (nt + 1); g = .5 - .5 / 3 ** .5; gp = [(x, y) for x in (g, 1 - g) for y in (g, 1 - g)]; I, J = np.meshgrid(np.arange(nr - 1), np.arange(nt), indexing="ij"); I, J = I.ravel(), J.ravel(); idx = np.stack([I * (nt + 1) + J, I * (nt + 1) + J + 1, (I + 1) * (nt + 1) + J, (I + 1) * (nt + 1) + J + 1], 1); dt, dh = t[1] - t[0], th[1] - th[0]; Q = []
    for x, y in gp:
        r = np.exp(t[I] + x * dt); a = th[J] + y * dh; S = np.array([(1 - x) * (1 - y), (1 - x) * y, x * (1 - y), x * y]); Dt = np.array([-(1 - y), -y, 1 - y, y]) / dt; Dh = np.array([-(1 - x), 1 - x, -x, x]) / dh
        B = np.stack([Dt[None] / r[:, None], Dh[None] / r[:, None]], 1); w = r ** 3 * np.sin(a) * dt * dh / 4; b, c = bf(r), cf(r); ax = np.stack([np.cos(a), -np.sin(a)], 1); rh = np.stack([np.ones_like(r), 0 * r], 1); Q.append((B, S, w, (b + c)[:, None] * rh + e * ax, b[:, None] * rh + p * ax))
    row = np.repeat(np.concatenate([idx, idx + nn], 1)[:, :, None], 8, 2); col = np.swapaxes(row, 1, 2); R_, H_ = np.meshgrid(np.exp(t), th, indexing="ij"); s0 = state(np.array([[0, 0, e]]), np.array([[0, 0, p]]))[0, 2] - e if p else 0.
    # unknown X = (Y - Newton's potential, E); outer edge: the uniform state
    q = max(e - abs(p), 0); yb = (q / (1 - q) if law(abs(p)) > e else e); ub = (law(abs(p)) - yb) * np.sign(p) if law(abs(p)) > e else 0.; X = np.concatenate([((yb - e) * R_ * np.cos(H_)).ravel(), (ub * R_ * np.cos(H_)).ravel()]); fix = np.zeros(2 * nn, bool); fix[nn - nt - 1:nn] = True; fix[-nt - 1:] = True; free = np.flatnonzero(~fix); lin = lambda x: x * x / (1 + x)
    def assemble(X, ep, hess):
        E = 0.; gr = np.zeros(2 * nn); Hs = 0.
        for B, S, w, N, P in Q:
            y = N + np.einsum("cij,cj->ci", B, X[:nn][idx]); u = np.einsum("cij,cj->ci", B, X[nn:][idx]); ph = X[nn:][idx] @ S; A = np.sqrt((y ** 2).sum(1) + ep ** 2); V = np.sqrt((u ** 2).sum(1) + ep ** 2); T = A + V - ep; f1 = lin(T); f2 = 1 - 1 / (1 + T) ** 2; g1 = A / (1 + A); g2 = 1 / (1 + A) ** 2
            E += (w * (T * T / 2 - T + np.log1p(T) + A - np.log1p(A) - (N * y).sum(1) - (P * u).sum(1) + m2 / 4 * ph ** 2)).sum(); Gy = ((g1 + f1) / A)[:, None] * y - N; Gu = (f1 / V)[:, None] * u - P
            v = np.concatenate([np.einsum("c,cij,ci->cj", w, B, Gy), np.einsum("c,cij,ci->cj", w, B, Gu) + (w * m2 / 2 * ph)[:, None] * S], 1); np.add.at(gr, np.concatenate([idx, idx + nn], 1), v)
            if hess:
                yh, uh = y / A[:, None], u / V[:, None]; o = lambda a_, b_: np.einsum("ci,cj->cij", a_, b_); e_ = np.eye(2)[None]; Hyy = (f2 + g2)[:, None, None] * o(yh, yh) + ((g1 + f1) / A)[:, None, None] * (e_ - o(yh, yh)); Huu = f2[:, None, None] * o(uh, uh) + (f1 / V)[:, None, None] * (e_ - o(uh, uh)); Hyu = f2[:, None, None] * o(yh, uh); K = np.zeros((len(w), 8, 8)); f = lambda h: np.einsum("c,cia,cij,cjb->cab", w, B, h, B); K[:, :4, :4] = f(Hyy); K[:, 4:, 4:] = f(Huu) + (w * m2 / 2)[:, None, None] * np.outer(S, S)[None]; K[:, :4, 4:] = f(Hyu); K[:, 4:, :4] = np.swapaxes(K[:, :4, 4:], 1, 2); Hs = Hs + K
        return E, gr, Hs
    for ep in 10. ** np.arange(-2, -6.1, -.5):
        for it in range(60):
            E, gr, H = assemble(X, ep, True); M = sp.csc_matrix((H.ravel(), (row.ravel(), col.ravel())), shape=(2 * nn, 2 * nn))[free][:, free]; dX = np.zeros(2 * nn); dX[free] = -splu(M.tocsc()).solve(gr[free]); sl = gr @ dX; s = 1.
            while assemble(X + s * dX, ep, False)[0] > E + 1e-4 * s * sl and s > 1e-6: s /= 2
            X = X + s * dX
            if -sl < 1e-13 * abs(E): break
    rm = np.exp((t[1:] + t[:-1]) / 2); Z = ((X[:nn] + X[nn:]).reshape(nr, nt + 1)); m_ = Z @ (np.sin(th) * dh) / (np.sin(th) * dh).sum(); return rm, np.diff(m_) / dt / rm


if MODE == "one":
    rng = np.random.default_rng(1); w = 0.
    for _ in range(30): b, c = 10 ** rng.uniform(-5, -1, 2); ev, pv = rng.normal(size=3) * .008, rng.normal(size=3) * 2e-4; q1, q2 = own_formula([b], [c], ev, pv)[0], float(LIB["formula"](b, c, ev, pv)); w = max(w, abs(q1 - q2) / max(law(b), 1e-3))
    print(f"formula, own derivation against the lane's, 30 random cases: largest difference {w:.1e} of law(b)", flush=True)
    R = np.array([.1, .15, .2, .3, .4, .5, .7, 1., 1.5]); m2 = 1000 * (3 * 67400 / CL) ** 2; J = json.load(open(os.path.join(C, "single.json"))); print("r, Mpc:", R)
    for foot in ("canonical", "alt"):
        for mb in (1e10, 1e11):
            bf, cf, m, Rv = galaxy(mb, foot); b, c = bf(R), cf(R); x0 = np.maximum(law(b) - b - c, 0); fm = lambda v: " ".join(f"{q:6.3f}" for q in np.where(x0 > .03 * law(b), v / np.maximum(x0, 1e-30), np.nan))
            for e, p in ((0., 0.), (.005, 0.), (.01, 0.), (.02, 0.), (.0136, 2.1e-4), (.0136, -2.1e-4), (.008, 2.1e-4)):
                if foot == "alt" and p == 0 and e != .01: continue
                r, X = fem(bf, cf, e, p, m2); own = np.interp(np.log(R), np.log(r), X); F = own_formula(b, c, np.array([0, 0, e]), np.array([0, 0, p])); k = f"{foot}|{mb:.0e}|{e}"; print(f"[{foot}] {mb:.0e} Msun, e {e}, settled {p:+.1e}: own solve {fm(own)} | formula {fm(F)}" + (f" | lane's solve {fm(np.interp(np.log(R), np.log(J[k]['r']), J[k]['box'], left=np.nan))}" if p == 0 and k in J else ""), flush=True)

if MODE == "web":
    z = .3; a = 1 / (1 + z); q = np.load(os.path.join(LANE, "cache_light", "hmcode.npz")); PT, DT = q["P"], q["D"]; SG = np.round(np.arange(.4, 1.101, .05), 2); ZT = np.r_[np.linspace(0, 1.2, 13), 1.5, 2., 2.7, 3.5]; KG = np.geomspace(1e-4, 200, 400); iz = int(np.argmin(abs(ZT - z))); lnP = lambda s, i: np.log(PT[int(np.argmin(abs(SG - s))), 3, i]); nl = np.exp(.78 * lnP(.8, iz) + .22 * lnP(.85, iz))
    k = np.geomspace(1e-4, 50, 4000); lin = LIB["W"].G["PK"](k) * float(LIB["D"](a)) ** 2; nl = np.exp(np.interp(np.log(k), np.log(KG), np.log(nl))); Rb = .6 / a; W = lambda x: 3 * (np.sin(x) - x * np.cos(x)) / x ** 3; grow = 1.5 * .315 * (67400 / MPC) ** 2 * MPC / a ** 2
    f = lambda P, lo=0, hi=99: math.sqrt(np.trapz(np.where((k >= lo) & (k < hi), P * W(k * Rb) ** 2, 0) * k, np.log(k)) / (2 * math.pi ** 2)) * grow
    for foot in A0: print(f"[{foot}] pull averaged over a ball of 0.6 Mpc, z 0.3, at a random place, a0 (rms; median of a Maxwell law is 0.888 of it): linear {f(lin) / A0[foot]:.4f}, HMcode {f(nl) / A0[foot]:.4f}; waves longer than 40 Mpc alone {f(lin, 0, 2 * math.pi / 40) / A0[foot]:.4f}, shorter, HMcode {f(nl, 2 * math.pi / 40) / A0[foot]:.4f}", flush=True)
    from scipy.spatial import cKDTree
    for sd, wv in ((11, "0.0625"), (14, "0.4375"), (12, "0.6875")):
        T = json.load(open(os.path.join(C, f"P_canonical_40_{sd}_0.3_{wv}_128_long.json"))); g = np.load(os.path.join(C, f"gal_40_{sd}_0.3.npz")); w = (g["cen"] >= 1e9) & (g["cen"] <= 3e11); p, mb, iso, ev = g["pos"][w], np.array(T["mb"]), np.array(T["iso"]), np.array(T["ev"]); ok = np.flatnonzero((mb >= 3e9) & (mb <= 2e11) & iso); x = np.load(os.path.join(C, f"x_40_{sd}_0.3.npy")).astype(float) % 1; tr = cKDTree(x, boxsize=1.); mp = LIB["RHM"] * 40. ** 3 / len(x); r = Rb / 40; out = []
        for i in ok:
            d = ((x[tr.query_ball_point(p[i], r)] - p[i] + .5) % 1 - .5) * 40 * a; inner = d.sum(0) * mp * G * MS / MPC ** 2 / .6 ** 3 / A0["canonical"]; out.append(ev[i] - inner)                    # sign: a pull vector here points along +grad of the potential, i.e. away from the mass, so the inner matter's own mean pull is -G m x / R^3
        out = np.array(out); n1, n2 = np.linalg.norm(ev[ok], axis=1), np.linalg.norm(out, axis=1); n3 = np.linalg.norm(2 * ev[ok] - out, axis=1); pc = lambda n: " / ".join(f"{np.percentile(n, q):.4f}" for q in (16, 50, 84)); print(f"[canonical] web {sd}, wave point {wv}, {len(ok)} isolated galaxies: lane's ball mean {pc(n1)}; matter inside the ball taken out {pc(n2)} (other sign convention {pc(n3)}); size of the inner part, median {np.median(np.linalg.norm(ev[ok] - out, axis=1)):.4f}", flush=True)

if MODE == "lens":
    LINES = lambda ev0, pv0, lg: (("as the lane", ev0, pv0), ("uniform settled part doubled", ev0, pv0 + lg), ("uniform settled part tripled", ev0, pv0 + 2 * lg), ("no settled pull of the web", ev0, 0 * pv0), ("web's pull of all matter x 0.9", .9 * ev0, pv0), ("x 0.8", .8 * ev0, pv0), ("x 0.7", .7 * ev0, pv0), ("x 0.6", .6 * ev0, pv0))
    i, j = src.index('MUT = "MUTATE"'), src.index('x = np.load(os.path.join(C, "x_120_11_0.3.npy"))'); k, l = src.index('from scipy.interpolate import interp1d; SS = {}'), src.index('LW = {}; say'); LIB["ARG_"] = []; code = src[i:j] + src[k:l]; m = code.index('P("\\n== 2b.'); n = code.index('s = open(os.path.join(HERE, "ovl1_where.py"))'); code = code[:m] + code[n:]
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(code, FN, "exec"), LIB)
    SS, lenses, say, TAB = LIB["SS"], LIB["lenses"], (lambda q: " ".join(f"{v:.1f}" for v in q[0]) + f" ({sum(v <= 30.58 for v in q[0])} of 6)"), LIB["TAB"]
    for foot in A0:
        S, SF, ev0, pv0 = SS[foot, True]; lg = []
        for sd, wv in LIB["LENS"]:
            T = LIB["galaxy"](foot, 40, sd, wv); q = (T["mb"] >= 3e9) & (T["mb"] <= 2e11) & T["iso"]; e = np.array(T["extv"]); lg.append(np.repeat((e / np.linalg.norm(e) * T["pl"])[None], q.sum(), 0))
        lg = np.concatenate(lg); print(f"[{foot}] long waves' settled pull before the range term, median {1e4 * np.median(np.linalg.norm(lg, axis=1)):.2f}e-4 a0, all settled {1e4 * np.median(np.linalg.norm(pv0, axis=1)):.2f}e-4", flush=True)
        for nm, ev, pv in LINES(ev0, pv0, lg):
            SS[foot, True] = (S, SF, ev, pv); TAB.clear(); print(f"[{foot}] formula, isolated, {nm}: {say(lenses(foot, True, True, how='formula'))}", flush=True)
        for nm, ev, pv, q in (("as the lane, share x 0.9", ev0, pv0, .9), ("uniform settled part doubled, share x 0.9", ev0, pv0 + lg, .9), ("web's pull x 0.9, share x 0.9", .9 * ev0, pv0, .9), ("web's pull x 0.9, share x 0.8", .9 * ev0, pv0, .8), ("web's pull x 0.8, share x 0.8", .8 * ev0, pv0, .8)):
            SS[foot, True] = (S, SF, ev, pv); TAB.clear(); LIB["table"](foot, True, 1.0); TAB[foot, True, 1.0, 1.0] = q * TAB[foot, True, 1.0, 1.0]; print(f"[{foot}] {nm} (own solves lie below the formula): {say(lenses(foot, True, True, how='formula'))}", flush=True)
        SS[foot, True] = (S, SF, ev0, pv0); TAB.clear(); a_ = np.zeros(2)
        for sd, wv in LIB["LENS"]:
            T = LIB["galaxy"](foot, 40, sd, wv); q = (T["mb"] >= 3e9) & (T["mb"] <= 2e11) & T["iso"]; x0 = LIB["alone"](T["mb"][q], T["m200"][q], .3, foot)[2]; r = LIB["RAD"]; u = (r >= .35) & (r <= 2); a_ += np.where(x0 == 0, T["X"][q], 0)[:, u].sum(), x0[:, u].sum()
        print(f"[{foot}] extra pull at places locked when alone, which the stack leaves out, over the rule's extra: {a_[0] / a_[1]:+.4f}")
