#!/usr/bin/env python3
"""WBM15 step 3: made-up near pairs whose hidden stars are followed over every star's own visits. No position and no real speed is read.
Speeds: Newton's skies without hidden stars (WBM5), orbit sizes and shapes as there. A hidden star adds false motion, mass, and a bend. Star, light and Gaia's checks as in WBM11 (record's population), but on the real times and angles.
Kinds: C, HI, LO (record's population; more, fewer unseen), slow (C, only periods over 30 years), none.   The law's sky without hidden stars: lawc, lawa.
python3 -B wbm15_sky.py KIND FIRST LAST [LINE]   (REAL=1: with the errors found in the real visits, files skyr_)   -> _external_data/wbm15/sky_KIND_FIRST.npz"""
import os, sys, time, warnings
for k_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k_] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "WBM13_without_the_double_looking_stars"))
from wbm13_model import *
from wbm13_dress import base
HERE = os.path.dirname(os.path.abspath(__file__)); O15 = os.path.join(EXT, "wbm15"); warnings.filterwarnings("ignore", message=".*matmul.*")
BASE = dict(lawc="B_canonical", lawa="B_alt"); K17 = .17 ** .5; REAL = os.environ.get("REAL") == "1"; NAME = "skyr" if REAL else "sky"


class Visits:
    """per star of the near list (row 2 i + n): its visits and the weights that turn positions into motion, bend and change of bend"""
    def __init__(s):
        G, P = dict(np.load(os.path.join(O15, "geometry.npz"))), dict(np.load(os.path.join(O15, "plan.npz"))); s.at = P["at"].ravel(); s.off = P["off"]; s.t, s.sn, s.cs, s.fw = G["t"], np.sin(G["th"]), np.cos(G["th"]), G["fw"]; s.W5, s.Wg, s.Wj = P["W5"], P["Wg"], P["Wj"]; s.Lg, s.Lj = (np.linalg.cholesky(np.where(np.isfinite(P[k]), P[k], np.eye(2)))[s.at] for k in ("Cg", "Cj")); s.Ig, s.Ij = (np.linalg.inv(np.where(np.isfinite(P[k]), P[k], np.eye(2)))[s.at] for k in ("Cg", "Cj")); s.have = s.at >= 0
        if REAL:                                                  # errors of the bends as found in the real visits: one factor per brightness bin (middle of real over planned)
            F = dict(np.load(os.path.join(O15, "found.npz"))); b, u = F["bin"], F["used"]; kk = [np.array([np.nanmedian(F[n][u & (b == i)]) / (2 * np.log(2)) for i in range(10)]) for n in ("D1", "D2")]; r = np.sqrt((F["Caa"] + F["Cdd"]) / np.trace(P["Cg"], axis1=1, axis2=2)); r = np.array([np.nanmedian(r[u & (b == i)]) for i in range(10)]); s.fac = r * np.sqrt(kk[0]); fg, fj = s.fac[b][s.at], (r * np.sqrt(kk[1]))[b][s.at]; s.Lg, s.Lj, s.Ig, s.Ij = s.Lg * fg[:, None, None], s.Lj * fj[:, None, None], s.Ig / fg[:, None, None] ** 2, s.Ij / fj[:, None, None] ** 2

    def rows(s, i):
        """flat visit numbers of stars i, and which star each belongs to"""
        a = s.off[s.at[i]]; n = s.off[s.at[i] + 1] - a; w = np.repeat(np.arange(len(i)), n); return np.repeat(a - np.r_[0, np.cumsum(n)[:-1]], n) + np.arange(n.sum()), w, np.r_[0, np.cumsum(n)[:-1]], n

    def follow(s, i, C, am):
        """motion, bend, change of bend, left-over (rms) of the light's path: orbit elements C, size am (mas, with sign)"""
        r, w, st, n = s.rows(i); t = s.t[r]; e = C["e"][w]; m = np.mod(C["M0"][w] + 2 * np.pi * t / C["Pyr"][w], 2 * np.pi); E = m + .85 * e * np.sign(np.sin(m))
        for _ in range(8): E = E - (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
        co, so, cO, sO, ci = np.cos(C["om"]), np.sin(C["om"]), np.cos(C["Om"]), np.sin(C["Om"]), C["ci"]; A, B, F, H = co * cO - so * sO * ci, co * sO + so * cO * ci, -so * cO - co * sO * ci, -so * sO + co * cO * ci
        x, y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); al = am[w] * ((B[w] * x + H[w] * y) * s.sn[r] + (A[w] * x + F[w] * y) * s.cs[r]); red = lambda W: np.stack([np.add.reduceat(v[r] * al, st) for v in W], 1); p = red(s.W5); f = s.sn[r] * p[w, 0] + s.cs[r] * p[w, 1] + t * s.sn[r] * p[w, 2] + t * s.cs[r] * p[w, 3] + s.fw[r] * p[w, 4]; return p[:, 2:4], red(s.Wg), red(s.Wj), np.sqrt(np.add.reduceat((al - f) ** 2, st) / n)


def star15(V, i, MG, G, d, sep, core, g, pop, slow):
    """WBM11's star() on the real visits; i = rows of V. Returns false motion, mass, whether, caught, bend, change of bend, RUWE"""
    n = len(i); o = dict(k=np.zeros((n, 2)), m=SL.mass(MG), has=np.zeros(n, bool), caught=np.zeros(n, bool), g=np.zeros((n, 2)), j=np.zeros((n, 2)), ruwe=core.copy(), P=np.zeros(n)); C = RC1.draw_companions(SL.mass(MG), sep, g, pop); h = np.flatnonzero(C["has"] & ((not slow) | (C["Pyr"] > 30)))
    if not len(h): return o
    C = {a: b[h] for a, b in C.items()}; m1g = SL.primary(MG[h], C["q"]); m1 = SL.mass(m1g); m2 = C["q"] * m1; mg2 = RC1.mg_of_mass_ext(m2); am = C["a"] * 1e3 / d[h]
    co, so, cO, sO, ci, e = np.cos(C["om"]), np.sin(C["om"]), np.cos(C["Om"]), np.sin(C["Om"]), C["ci"], C["e"]; m = np.mod(C["M0"], 2 * np.pi); E = m + .85 * e * np.sign(np.sin(m))
    for _ in range(8): E = E - (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    x, y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); rho = np.hypot((co * sO + so * cO * ci) * x + (-so * sO + co * cO * ci) * y, (co * cO - so * sO * ci) * x + (-so * cO - co * sO * ci) * y) * am / 1e3; res = rho >= RC1.RHO_RES; G2 = mg2 + 5 * np.log10(d[h] / 10)
    m1g = np.where(res, MG[h], m1g); m1 = SL.mass(m1g); m2 = np.where(res, C["q"] * m1, m2); l = np.where(res, 0, 10 ** (-.4 * np.where(np.isfinite(mg2), mg2 - m1g, 99))); f = l / (1 + l) - C["q"] / (1 + C["q"]); caught = ((rho >= RC1.RHO_IPD) & ~res & (G2 - G[h] < RC1.DG_IPD)) | (res & (G2 < 20.7)); o["has"][h] = True; o["m"][h] = m1 + m2; o["P"][h] = C["Pyr"]; o["caught"][h] = caught; u = np.flatnonzero(~caught & V.have[i[h]]); hu = h[u]
    if len(u): k, b, j, lo = V.follow(i[hu], {a: v[u] for a, v in C.items()}, (am * f)[u]); o["k"][hu], o["g"][hu], o["j"][hu] = k, b, j; o["ruwe"][hu] = np.sqrt(core[hu] ** 2 + lo ** 2 / SC15.sig_eff(G[hu]) ** 2); o["caught"][hu] = o["ruwe"][hu] > 1.4
    return o


SC15 = RC1.Scale()


def sky(kind, i, V, o, base_, line):
    """one sky. line: Gaia's own lists of bent paths and orbits took out stars whose bend (chi square) passes this. Returns speed, chi square of bend and of its change, whether hidden, the two false motions, bends with noise"""
    p = o["p"]; n = len(p["M"]); g = np.random.default_rng([15, i, ("C", "HI", "LO", "slow", "none", "lawc", "lawa").index(kind)]); bare = kind in ("none", "lawc", "lawa"); pop = RC1.pop_of(kind if kind in ("HI", "LO") else "C"); c = np.concatenate([p["st"]["ruwe" + a] for a in "12"]); cores = np.minimum(c[np.isfinite(c)], 1.05); sep = p["sep"] * 1e3; todo = np.arange(n); R = dict(v=np.full(n, np.nan), D1=np.zeros((n, 2)), D2=np.zeros((n, 2)), has=np.zeros((n, 2), bool), k=np.zeros((n, 2, 2)), g=np.zeros((n, 2, 2)), j=np.zeros((n, 2, 2)), P=np.zeros((n, 2)), ruwe=np.zeros((n, 2)), xy=np.zeros((n, 2))); lost = 0; first = 0
    for r in range(60):
        m = len(todo); X = []
        for j in (0, 1):
            x = star15(V, 2 * todo + j, o["M"][todo, j], o["G"][todo, j], p["d"][todo], sep[todo], g.choice(cores, m), g, pop, kind == "slow") if not bare else dict(k=np.zeros((m, 2)), m=SL.mass(o["M"][todo, j]), has=np.zeros(m, bool), caught=np.zeros(m, bool), g=np.zeros((m, 2)), j=np.zeros((m, 2)), ruwe=np.ones(m), P=np.zeros(m))
            for a, L_, I_, D in (("g", V.Lg, V.Ig, "D1"), ("j", V.Lj, V.Ij, "D2")): x[a] = x[a] + np.einsum("nij,nj->ni", L_[2 * todo + j], g.normal(size=(m, 2))); x[D] = np.einsum("ni,nij,nj->n", x[a], I_[2 * todo + j], x[a])
            X.append(x)
        tw, e1, e2 = g.random(m) * 2 * np.pi, g.normal(size=m), g.normal(size=m); up = np.sqrt((X[0]["m"] + X[1]["m"]) / p["M"][todo]) if not bare else 1.; ax = p["axis"][todo]; f = (X[1]["k"] - X[0]["k"]) * p["u"][todo][:, None]; v = base_[todo] * up
        x = v * np.cos(tw) + e1 * K17 * p["long"][todo] + f[:, 0] * np.cos(ax) + f[:, 1] * np.sin(ax); y = v * np.sin(tw) + e2 * K17 * p["short"][todo] - f[:, 0] * np.sin(ax) + f[:, 1] * np.cos(ax); s = np.hypot(x, y); al = np.sqrt((x * p["long"][todo]) ** 2 + (y * p["short"][todo]) ** 2) / np.maximum(s, 1e-9)
        ok = (s < p["lim"][todo] + 2 * al) & ~X[0]["caught"] & ~X[1]["caught"]; big = np.maximum(*[np.maximum(a["D1"], a["D2"]) for a in X]) > line; lost += (ok & big).sum(); first += ok.sum(); ok &= ~big; q = todo[ok]; R["v"][q] = s[ok]; R["xy"][q] = np.stack([x * np.cos(ax) - y * np.sin(ax), x * np.sin(ax) + y * np.cos(ax)], 1)[ok]
        for j in (0, 1): [R[a].__setitem__((q, j), X[j][a][ok]) for a in ("D1", "D2", "has", "k", "g", "j", "P", "ruwe")]
        todo = todo[~ok]
        if not len(todo): break
    return R, lost / max(first, 1), len(todo)


if __name__ == "__main__":
    t0 = time.time(); kind, a, b = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); line = float(sys.argv[4]) if len(sys.argv) > 4 else 1e9; tag = "" if line > 1e8 else "_L%g" % line; tr = track(); o = stars("U", np.load(os.path.join(EXT, "wbm11/stars.npz")), tr); V = Visits(); B = base("U", BASE.get(kind, "N"), a, b); D, T = {}, []
    for i in range(a, b): R, lost, left = sky(kind, i, V, o, B[i - a], line); T.append((lost, left)); [D.setdefault(k, []).append(v.astype(np.float32) if v.dtype != bool else v) for k, v in R.items()]
    D = {k: np.array(v) for k, v in D.items()}; np.savez(os.path.join(O15, NAME + "_%s%s_%03d.npz" % (kind, tag, a)), **D); h = V.have.reshape(-1, 2).all(1); M1 = D["D1"][:, h].max(2); f = D["v"][:, h] > 1.2
    print("%-5s%s %3d-%3d: pairs hiding a star %.3f, faster than 1.2: %.0f; bend over 13.8 in a pair: all %.4f, fast %.3f; taken out by the line %.4f; never passed %d; %.0f s" % (kind, tag, a, b, D["has"].any(2).mean(), f.sum(1).mean(), (M1 > 13.8).mean(), (M1 > 13.8)[f].mean(), np.mean([x[0] for x in T]), max(x[1] for x in T), time.time() - t0))
