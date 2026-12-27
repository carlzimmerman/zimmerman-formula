"""WBM28: do the hidden stars that WBM21 A1 found in the motions ACROSS the sky also push their hosts ALONG the line of sight? See FROZEN_CRITERIA.md.
argv: lib LAW          made-up companions for every star, with the push along the line of sight -> _external_data/wbm28/lib_LAW.npz   LAW: old zones heavy few many (WBM20's variants, each with A1's own row; zones with A1's main row)
      plant LAW TIGHT REST FIRST LAST   made-up speed differences with known answers
      read             opens the locked speed differences: the reading, the checks, the rows
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, time; sys.dont_write_bytecode = True; ARG = sys.argv[1:]; sys.argv[1:] = ["none"]
from pathlib import Path
H28 = Path(__file__).resolve().parent; R_ = H28.parents[1]; O28 = R_ / "_external_data" / "wbm28"; D26 = R_ / "closure_2026_12_26"; sys.path.insert(0, str(D26 / "WBM25_do_the_two_readings_agree"))
from wbm25_world import *
from scipy.optimize import minimize
from scipy.special import ndtr as Phi
RC = 64; VIS = 33.; FLOOR = .113; QUIET = 1.3; KAPPA = 4.74047; LIM = 20.; TINY = (.02, .5)
NC = np.array([.6, .9, 1.2, 1.6, 2.2]); NG_ = np.array([5., 8., 10., 11.5, 13.]); A1J = A1 / "wbm21_a1_read_can.json"


def los(a, q, m, g, nv=40, T=5.5):
    """relative orbits seen for T years at nv moments: middle and scatter of the speed along the line of sight [km/s], motion a year on the sky [au/yr], distance on the sky at the middle [au]"""
    n = len(a); P = np.sqrt(a ** 3 / (m * (1 + q))); e = np.where(P < 12 / 365.25, 0, .95 * g.random(n) ** .7); ci, Om, om, M0 = g.uniform(-1, 1, n), *g.uniform(0, 2 * np.pi, (3, n)); si = np.sqrt(1 - ci ** 2); c, s, C, S = np.cos(om), np.sin(om), np.cos(Om), np.sin(Om); A_, B_, F_, G_ = c * C - s * S * ci, c * S + s * C * ci, -s * C - c * S * ci, -s * S + c * C * ci; t = np.sort(g.uniform(0, T, (n, nv)), 1); t = np.c_[t, np.full(n, T / 2)]
    M = np.mod(M0[:, None] + 2 * np.pi * t / P[:, None] + np.pi, 2 * np.pi) - np.pi; E = M + .85 * e[:, None] * np.sign(M)
    for _ in range(8): E = E - (E - e[:, None] * np.sin(E) - M) / (1 - e[:, None] * np.cos(E))
    r1 = np.sqrt(1 - e[:, None] ** 2); x, y = np.cos(E) - e[:, None], r1 * np.sin(E); w = 2 * np.pi / P[:, None] / (1 - e[:, None] * np.cos(E)); xd, yd = -np.sin(E) * w, r1 * np.cos(E) * w; vz = (KAPPA * a * si)[:, None] * (s[:, None] * xd + c[:, None] * yd); X, Y = a[:, None] * (B_[:, None] * x + G_[:, None] * y), a[:, None] * (A_[:, None] * x + F_[:, None] * y); tt = t[:, :nv] - t[:, :nv].mean(1)[:, None]; f = lambda Z: (tt * Z[:, :nv]).sum(1) / (tt ** 2).sum(1); return np.median(vz[:, :nv], 1), vz[:, :nv].std(1), f(X), f(Y), np.hypot(X[:, nv], Y[:, nv])


def wide(n, g, al=1.):
    """scale-free wide orbits, sizes even in ln a: speed along the line of sight and across the sky, over the circular speed at the separation seen"""
    e = np.minimum(g.random(n) ** (1 / (1 + al)), .995); M = g.uniform(0, 2 * np.pi, n); E = M + .85 * e * np.sign(np.sin(M))
    for _ in range(30): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    x, y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); w = 1 / (1 - e * np.cos(E)); xd, yd = -np.sin(E) * w, np.sqrt(1 - e * e) * np.cos(E) * w; ci, om = g.uniform(-1, 1, n), g.uniform(0, 2 * np.pi, n); si = np.sqrt(1 - ci * ci); u, v = x * np.cos(om) - y * np.sin(om), x * np.sin(om) + y * np.cos(om); ud, vd = xd * np.cos(om) - yd * np.sin(om), xd * np.sin(om) + yd * np.cos(om); s = np.hypot(u, v * ci); return vd * si * np.sqrt(s), np.hypot(ud, vd * ci) * np.sqrt(s)


main_ = lambda K: ~K["nss"] & (K["e"] < 1)


def table():
    K = dict(np.load(O28 / "sample.npz")); K["e"] = np.hypot(K["radial_velocity_error1"], K["radial_velocity_error2"]); K["q1"], K["q2"] = K["radial_velocity_error1"] / K["e01"], K["radial_velocity_error2"] / K["e02"]; K["quiet"] = (K["q1"] < QUIET) & (K["q2"] < QUIET); K["grp"] = np.where(K["old"] & (K["d"] < 250), 0, np.where(K["old"], 1, 3)); return K


def make(law):
    """companions of every star (RC each) with A1's weights: chance S of a hidden star, weight, push and what the visits' scatter does to the speed's error"""
    K = table(); n = len(K["d"]); g = np.random.default_rng([28, 1]); HD = PP.HD; t = lambda x: np.repeat(np.asarray(x, float).reshape(n, 2), RC, 1).ravel(); two = lambda x: np.stack([x, x], 1)
    if law == "zones": A = sys.argv; sys.argv = ["x", "none"]; sys.path.insert(0, str(D26 / "WBM27_heavy_or_light_seen_apart")); import wbm27_sky; sys.argv = A
    V = PP.VAR[{"old": "main", "zones": "zone"}.get(law, law)]; row = "hidden stars " + law if law in ("heavy", "few", "many") else "main"; p = json.load(open(A1J))[row]["p"]; d, s = t(two(K["d"])), t(two(K["sep"])); MG = t(np.stack([K["mg1"], K["mg2"]], 1)); G = t(np.stack([K["G1"], K["G2"]], 1)); keep = {}; old = HD.orbit

    def spy(a, q, m, g_):
        o = old(a, q, m, g_); k = los(a, q, m, g_); keep.setdefault("v", []).append(np.stack(k, 1)); return o
    HD.orbit = spy; L = HD.library(d, s, MG, G, g); HD.orbit = old; v = np.concatenate(keep["v"]); far = L["rho"] > .4; l = np.where(far, 0, 10 ** (-.4 * np.clip(np.nan_to_num(L["dG"], nan=20), -5, 20))); f = l / (1 + l) - L["q"] / (1 + L["q"]); O = {k: L[k].reshape(n, 2 * RC) for k in ("lP", "q", "a", "rho", "dG", "G2", "w2", "m")}; O["s"] = K["sep"][:, None]
    w = HD.rate(O, V["p"]) / RC; w = w * (O["q"] > V.get("qlo", 0)) * (O["q"] < V.get("qhi", 2)); ps, ru = HD.passes(O, V["p"], 1.01); h = w * ps * np.where((O["a"] > 3) & (O["a"] < 100), V["keep"], 1); F = np.clip(h.sum(1) / np.maximum(1 - (w - h).sum(1), .2), 0, .9); F = np.clip(F * np.exp(p[2] * np.log(K["sep"] / 2)), 0, .95)
    r = np.maximum(K["ruwe1"], K["ruwe2"]); c = np.digitize(r, REDGE) - 1; ld = np.log(K["d"] / 250); z = p[11:17]; br = np.maximum(K["G1"], K["G2"]); lo = np.array(p)[7 + K["grp"]] + z[2] * ld + z[5] * (br / 2 - 7.5) + np.where(c == 1, z[0] + z[3] * ld, 0) + np.where(c == 2, z[1] + z[4] * ld, 0); S = share(np.exp(np.clip(lo, -4, 4)), F)
    f = f.reshape(n, -1); vz, sc, mx, my = (v[:, i].reshape(n, -1) * f for i in range(4)); sc = np.abs(sc); up = L["up"].reshape(n, -1)
    # the finder's own limit on the motion across the sky, with the wide orbit's motion on top
    ow = wide(400000, g); y = ow[1][g.integers(0, 400000, h.shape)] * K["vc"][:, None]; an = g.uniform(0, 2 * np.pi, h.shape); vs = np.hypot(y * np.cos(an) + KAPPA * mx, y * np.sin(an) + KAPPA * my); ok = vs < (K["fin"] * KAPPA * K["d"] / 1e3)[:, None]
    # the scatter of the visits enters the speed's error for stars brighter than 11 in Gaia's velocity band
    j = np.repeat([[0] * RC + [1] * RC], n, 0); e0 = np.stack([K["e01"], K["e02"]], 1); g_ = np.stack([K["grvs1"], K["grvs2"]], 1); pick = lambda Q: np.take_along_axis(Q, j, 1); ec = np.sqrt(1 + np.where(pick(g_) < 11, np.pi / 2 / VIS * sc ** 2, 0) / pick(e0) ** 2); pq = Phi(np.log(QUIET / ec) / .15) / Phi(np.log(QUIET) / .15)
    np.savez(O28 / ("lib_%s.npz" % law), S=S, h=h.astype(np.float32), ok=ok, pq=pq.astype(np.float32), vz=vz.astype(np.float32), sc=sc.astype(np.float32), a=O["a"].astype(np.float32), q=O["q"].astype(np.float32), ru=ru.astype(np.float32), rho=O["rho"].astype(np.float32))
    if law == "old":                                                     # companions closer than the census goes: 0.02 to 0.5 au, by the same normal law of ln P carried inward
        a = np.exp(g.uniform(*np.log(TINY), n * 2 * RC)); q = g.uniform(.1, 1, len(a)); m = HD.mass(MG); vz_, sc_, _, _, _ = los(a, q, m, g); l = 10 ** (-.4 * np.clip(np.nan_to_num(HD.RC1.mg_of_mass_ext(q * m) - MG, nan=20), -5, 20)); f = l / (1 + l) - q / (1 + q); lP = np.log10(np.sqrt(a ** 3 / (m * (1 + q))) * 365.25); P_ = PP.P0; w = P_[0] * (m / .6) ** P_[1] * np.exp(-.5 * ((lP - P_[3]) / P_[4]) ** 2) / (P_[4] * np.sqrt(2 * np.pi)) * 1.5 / np.log(10) * np.log(TINY[1] / TINY[0]) / RC; w = w.reshape(n, -1); sc_ = np.abs(sc_ * f).reshape(n, -1); ec = np.sqrt(1 + np.where(pick(g_) < 11, np.pi / 2 / VIS * sc_ ** 2, 0) / pick(e0) ** 2); np.savez(O28 / "tiny.npz", S=w.sum(1), h=w.astype(np.float32), pq=(Phi(np.log(QUIET / ec) / .15) / Phi(np.log(QUIET) / .15)).astype(np.float32), vz=(vz_ * f).reshape(n, -1).astype(np.float32)); np.savez(O28 / "wide.npz", x=ow[0]); o3 = wide(400000, g, .3); np.savez(O28 / "wide03.npz", x=o3[0])
    k = main_(K); ti = (O["a"] >= 3) & (O["a"] < 100); w = h * ok; T_ = S * (w * ti).sum(1) / np.maximum(h.sum(1), 1e-12); print("law", law, "| pairs", int(k.sum()), "| A1's share with a hidden star %.3f; after the finder's limit %.3f, of them at 3 to 100 au %.4f" % (S[k].mean(), after(S, w, h)[k].mean(), T_[k].mean()), flush=True)


def after(S, hp, h): f = hp.sum(1) / np.maximum(h.sum(1), 1e-12); return S * f / (1 - S + S * f)


def resample(w, m, g):
    """m equally weighted draws of each row's candidates (systematic, so that every share is kept to 1/m)"""
    C = np.cumsum(w, 1); C = C / np.maximum(C[:, -1:], 1e-12); u = (g.random(len(w))[:, None] + np.arange(m)) / m; k = np.arange(len(w))[:, None]; return np.minimum(np.searchsorted((C + k).ravel(), (u + k).ravel()).reshape(u.shape) - k * w.shape[1], w.shape[1] - 1)


class Fit:
    """likelihood of the speed differences. Four kinds of pairs: nothing hidden; a hidden star at 3 to 100 au (times x); one closer or farther (times y); one inside the census's inner edge ("closest", times t). phi: x = y
    p: ln fe, ln sj (error scale, common extra scatter), 4 line shifts by colour, 4 by brightness, ln t (0 +- 0.7), logit of the share of unrelated pairs"""
    def __init__(s, law, K, k, quiet=False, wd="wide", cond=None, seed=5, core="gauss", tiny=True, m=(48, 40, 40, 24)):
        L = np.load(O28 / ("lib_%s.npz" % law)); T = np.load(O28 / "tiny.npz"); g = np.random.default_rng([28, seed]); i = np.flatnonzero(k); s.i = i; n = len(i); h = L["h"][i]; w = h * L["ok"][i] * (L["pq"][i] if quiet else 1); w = w if cond is None else w * cond(L, i); S = L["S"][i]; x = np.load(O28 / (wd + ".npz"))["x"]; X = lambda m: x[g.integers(0, len(x), (n, m))] * K["vc"][i][:, None]; ti = (L["a"][i] >= 3) & (L["a"][i] < 100); od = S / (1 - S) / np.maximum(h.sum(1), 1e-12); vz = L["vz"][i]
        s.O = np.stack([od * (w * ti).sum(1), od * (w * ~ti).sum(1)]); s.v = [X(m[0])] + [np.take_along_axis(vz, resample(w * z + 1e-12, q, g), 1) + X(q) for z, q in ((ti, m[1]), (~ti, m[2]))]; wt = T["h"][i] * (T["pq"][i] if quiet else 1); St = np.clip(T["S"][i], 0, .5) * tiny; s.Ot = St / (1 - St) * wt.sum(1) / np.maximum(T["h"][i].sum(1), 1e-12); s.v.append(np.take_along_axis(T["vz"][i], resample(wt + 1e-12, m[3], g), 1) + X(m[3])); s.v = [v.astype(np.float32) for v in s.v]
        s.e = K["e"][i].astype(np.float32); hat = lambda v, N: np.stack([np.interp(v, N, np.eye(len(N))[j]) for j in range(1, len(N))], 1); s.H = np.c_[hat(K["bp_rp1"][i], NC) - hat(K["bp_rp2"][i], NC), hat(K["grvs1"][i], NG_) - hat(K["grvs2"][i], NG_)]; s.core = core; s.p0 = np.r_[0, np.log(.15), np.zeros(8), 0, -5.]; s.sd = np.r_[.2, 1.5, np.full(8, .5), .7, 3.]

    def dens(s, p, dv):
        sg = np.sqrt((np.exp(p[0]) * s.e) ** 2 + np.exp(2 * p[1])).astype(np.float32)[:, None]; u = (dv - s.H @ p[2:10]).astype(np.float32)[:, None]; G = (lambda z: np.exp(-.5 * np.minimum(z * z, 80)) * (.39894 / sg)) if s.core == "gauss" else (lambda z: .37961 / .7746 / sg * (1 + (z / .7746) ** 2 / 5) ** -3); return [G((u - v) / sg).mean(1).astype(float) for v in s.v]

    def lnl(s, p, x, y, dv):
        a, b1, b2, t = s.dens(p, dv); O1, O2, Ot = x * s.O[0], y * s.O[1], np.exp(p[10]) * s.Ot; c = 1 / (1 + np.exp(-p[11])); f = (a + O1 * b1 + O2 * b2 + Ot * t) / (1 + O1 + O2 + Ot); return np.log((1 - c) * f + c * .39894 / 40 * np.exp(-.5 * (dv / 40) ** 2)).sum() - .5 * (((p - s.p0) / s.sd) ** 2).sum()

    def best(s, x, dv, p=None, tight=False):
        """tight: x scales the tight zone alone, the rest is free with 1 +- 0.3"""
        f = (lambda q: -s.lnl(q[:12], x, np.exp(q[12]), dv) + .5 * (q[12] / .3) ** 2) if tight else (lambda q: -s.lnl(q, x, x, dv)); r = minimize(f, (np.r_[s.p0, 0.] if tight else s.p0) if p is None else p, method="L-BFGS-B", options=dict(ftol=1e-7, eps=1e-3)); return -r.fun, r.x

    def curve(s, dv, grid, tight=False):
        """ln L with everything else at its best, along phi (or along the tight zone's share)"""
        L, p, Q = [], None, []
        for f in grid: v, p = s.best(f, dv, p, tight); L.append(v); Q.append(p)
        return np.array(L), Q

    def fake(s, x, y, g, p=None):
        p = s.p0 if p is None else p; n = len(s.e); W_ = np.stack([np.ones(n), x * s.O[0], y * s.O[1], np.exp(p[10]) * s.Ot], 1); C = np.cumsum(W_, 1); k = (C < (g.random(n) * C[:, -1])[:, None]).sum(1).clip(0, 3); V = np.stack([v[np.arange(n), g.integers(0, v.shape[1], n)] for v in s.v], 1); return V[np.arange(n), k] + s.H @ p[2:10] + g.normal(size=n) * np.sqrt((np.exp(p[0]) * s.e) ** 2 + np.exp(2 * p[1]))


PG = np.r_[0, .2, .4, .6, .8, 1, 1.3, 1.6, 2, 2.5, 3.2, 4.2]; PT = np.r_[0, .4, .8, 1.2, 1.6, 2, 2.5, 3.2, 4, 5, 6.5, 8]


def answer(L, grid):
    from scipy.interpolate import PchipInterpolator
    x = np.linspace(grid[0], grid[-1], 2001); y = PchipInterpolator(grid, L)(x); i = y.argmax(); a = x[y > y[i] - .5]; return float(x[i]), float((a[-1] - a[0]) / 2 if a[0] > 0 else a[-1] - x[i]), float(y[i] - y[0]), float(y[i] - np.interp(1, x, y))


if __name__ == "__main__" and ARG:
    t0 = time.time()
    if ARG[0] == "lib": make(ARG[1])
    if ARG[0] == "plant":                                                # plant LAW TRUTH_TIGHT TRUTH_REST FIRST LAST
        K = table(); A = Fit(ARG[1], K, main_(K), seed=77); F = Fit(ARG[1], K, main_(K)); x, y = float(ARG[2]), float(ARG[3])
        for i in range(int(ARG[4]), int(ARG[5])):
            dv = np.clip(A.fake(x, y, np.random.default_rng([28, 9, i, int(10 * x), int(10 * y)])), -LIM, LIM); r = answer(F.curve(dv, PG)[0], PG); q = answer(F.curve(dv, PT, True)[0], PT); print("planted tight %.1f rest %.1f sky %d: phi %.2f +- %.2f (ln L over 0 %.1f, over 1 %.1f) | tight %.2f +- %.2f (over 0 %.1f, over 1 %.1f) | %.0f s" % (x, y, i, *r, *q, time.time() - t0), flush=True)
