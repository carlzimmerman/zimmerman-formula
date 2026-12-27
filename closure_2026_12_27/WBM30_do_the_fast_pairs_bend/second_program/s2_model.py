"""WBM30, second program (blind): orbits, weights, noise and likelihood. Written from FROZEN_CRITERIA.md alone.
argv: lib SET SEED PART PARTS   companions of every star with this program's own orbits (SET slow: speed under 1.2 circular; quick: 1.2 and over)
      check                     own orbits against WBM20's own (HD.library), and A1's shares. No change of motion of a real pair is opened here.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
from pathlib import Path
import json, time
import numpy as np
from scipy.optimize import minimize
from scipy.special import ndtr
H = Path(__file__).resolve().parent; REPO = H.parents[2]; EXT = REPO / "_external_data" / "wbm30_second"; IN = REPO / "_external_data" / "wbm30"
A1F = REPO / "closure_2026_12_25/WBM21_hidden_share_by_sign/wbm21_a1_read_can.json"
KMS = 4.74047e-3                      # km/s for 1 mas/yr at 1 pc
T4, T3 = 5.5, 34 / 12.; ALO, AHI = .5, 6000.; NK = {"slow": 96, "quick": 2400}
FIELDS = ("lP", "q", "a", "rho", "dG", "G2", "m", "w2", "up", "mx", "my", "bx", "by")


def hd():
    """WBM20's population (how many, how heavy, which ones Gaia's cuts leave)"""
    a = sys.argv; sys.argv = ["x", "none"]; sys.path.insert(0, str(REPO / "closure_2026_12_25/WBM20_companion_census")); import wbm20_pop as PP; sys.argv = a; return PP


def table():
    z = np.load(IN / "sample.npz"); S = {k: z[k] for k in z.files}; S["set"] = np.where(S["x"] < 1.2, 0, np.where(S["x"] < 1.7, 1, 2)); return S


def orbits(a, q, m, g, nv=42):
    """companion minus host in units of a, seen along the scan at nv random visits; five-parameter fits (place, parallax, motion) to all of 66 months and to the first 34"""
    n = len(a); P = np.sqrt(a ** 3 / (m * (1 + q))); e = np.where(P < .033, 0, .95 * g.random(n) ** .7)[:, None]; w, O, M0, lon = g.uniform(0, 2 * np.pi, (4, n)); ci = g.uniform(-1, 1, n)
    px, py = np.cos(w) * np.cos(O) - np.sin(w) * np.sin(O) * ci, np.cos(w) * np.sin(O) + np.sin(w) * np.cos(O) * ci; qx, qy = -np.sin(w) * np.cos(O) - np.cos(w) * np.sin(O) * ci, -np.sin(w) * np.sin(O) + np.cos(w) * np.cos(O) * ci
    t = np.c_[g.uniform(0, T3, (n, nv // 2)), g.uniform(T3, T4, (n, nv - nv // 2))]; t = np.c_[t, np.full(n, T4 / 2)]
    M = np.mod(M0[:, None] + 2 * np.pi * t / P[:, None], 2 * np.pi); lo, hi = np.zeros_like(M), np.full_like(M, 2 * np.pi); E = M + e * np.sin(M)
    for _ in range(9):                 # Newton kept inside a closing bracket
        f = E - e * np.sin(E) - M; lo = np.where(f < 0, E, lo); hi = np.where(f >= 0, E, hi); N = E - f / (1 - e * np.cos(E)); E = np.where((N >= lo) & (N <= hi), N, (lo + hi) / 2)
    X, Y = np.cos(E) - e, np.sqrt(1 - e ** 2) * np.sin(E); sx, sy = px[:, None] * X + qx[:, None] * Y, py[:, None] * X + qy[:, None] * Y; rho = np.hypot(sx[:, -1], sy[:, -1]); sx, sy, t = sx[:, :-1], sy[:, :-1], t[:, :-1]
    th = g.uniform(0, 2 * np.pi, (n, nv)); s, c = np.sin(th), np.cos(th); y = s * sx + c * sy; par = .7 * (np.cos(2 * np.pi * t + lon[:, None]) * s + .5 * np.sin(2 * np.pi * t + lon[:, None]) * c); out = []
    for k, t0 in ((slice(0, nv), T4 / 2), (slice(0, nv // 2), T3 / 2)):
        A = np.stack([s[:, k], c[:, k], par[:, k], (t[:, k] - t0) * s[:, k], (t[:, k] - t0) * c[:, k]], -1); z = np.linalg.solve(np.einsum("nki,nkj->nij", A, A) + 1e-7 * np.eye(5), np.einsum("nki,nk->ni", A, y[:, k])[..., None])[..., 0]; out.append(z[:, 3:])
        if t0 == T4 / 2: var = ((y - np.einsum("nki,ni->nk", A, z)) ** 2).sum(1) / (nv - 5)
    return var, out[0], out[1] - out[0], rho, P


def companions(d, MG, G, K, g, HD):
    """K companions for each star, even in ln a (one per slice) and in q"""
    RC = HD.RC1; n = len(d); r = lambda x: np.repeat(x, K); a = np.exp(np.log(ALO) + (np.arange(K) + g.random((n, K))) / K * np.log(AHI / ALO)).ravel(); q = g.uniform(.1, 1, n * K); D, MM, GG = r(d), r(MG), r(G); ml = HD.mass(MM); out = {k: np.empty(n * K, np.float32) for k in FIELDS}
    for c in range(0, n * K, 40000):
        k = slice(c, c + 40000); var, mu, dmu, rho, P = orbits(a[k], q[k], ml[k], g); am = a[k] * 1e3 / D[k]; rs = rho * a[k] / D[k]; H1 = MM[k].copy()
        for _ in range(12): l = np.where(rs > .4, 0, np.nan_to_num(10 ** (-.4 * (RC.mg_of_mass_ext(q[k] * HD.mass(H1)) - H1)), posinf=0)); H1 = MM[k] + 2.5 * np.log10(1 + l)
        m1 = HD.mass(H1); g2 = RC.mg_of_mass_ext(q[k] * m1); f = am * (l / (1 + l) - q[k] / (1 + q[k]))
        for nm, v in zip(FIELDS, (np.log10(P * 365.25), q[k], a[k], rs, g2 - H1, g2 + 5 * np.log10(D[k] / 10), ml[k], var * f ** 2 / HD.SC.sig_eff(GG[k]) ** 2, m1 * (1 + q[k]) / ml[k], mu[:, 0] * f, mu[:, 1] * f, dmu[:, 0] * f, dmu[:, 1] * f)): out[nm][k] = v
    return out


def make(name, seed, part, parts):
    S = table(); i = np.flatnonzero((S["set"] == 0) == (name == "slow"))[part::parts]; g = np.random.default_rng([30, 2, seed, part, len(name)]); K = NK[name]; o = companions(np.repeat(S["d"][i], 2), S["MG"][i].ravel(), S["G"][i].ravel(), K, g, hd().HD); np.savez(EXT / ("own_%s_%d_%d.npz" % (name, seed, part)), i=i, **{k: v.reshape(len(i), 2 * K) for k, v in o.items()})


def load(name, seed):
    Z = [np.load(f) for f in sorted(EXT.glob("own_%s_%d_*.npz" % (name, seed)))]; i = np.concatenate([z["i"] for z in Z]); o = np.argsort(i); return i[o], {k: np.concatenate([z[k] for z in Z])[o] for k in FIELDS}


# ---- speeds of bound Newton pairs -------------------------------------------------
SG = np.geomspace(.004, .3, 10); VE = np.linspace(0, 6, 601)


def widetab(n=3_000_000):
    """density on the sky (per unit area) of the wide orbit's velocity over the circular speed at the separation seen, for each size of the error"""
    f = EXT / "wide.npz"
    if f.exists(): return np.load(f)["F"]
    g = np.random.default_rng(301); e = np.minimum(np.sqrt(g.random(n)), .9995); M = g.uniform(-np.pi, np.pi, n); E = M + np.sign(M) * .85 * e
    for _ in range(12): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    b = np.sqrt(1 - e ** 2); D = 1 - e * np.cos(E); w = g.uniform(0, 2 * np.pi, n); c = g.uniform(-1, 1, n); rot = lambda X, Y: (X * np.cos(w) - Y * np.sin(w), (X * np.sin(w) + Y * np.cos(w)) * c); x, y = rot(np.cos(E) - e, b * np.sin(E)); u, v = rot(-np.sin(E) / D, b * np.cos(E) / D); s = np.sqrt(np.hypot(x, y)); u, v = u * s, v * s; F = []
    for sg in SG: h = np.histogram(np.hypot(u + sg * g.standard_normal(n), v + sg * g.standard_normal(n)), VE)[0] / n; F.append(h / (np.pi * np.diff(VE ** 2)))
    np.savez(f, F=np.array(F)); return np.array(F)


def speedchance(x, ex, kick, F, na=20):
    """density of the speed seen at x when a push of size kick is added to a wide orbit; all arrays of one shape"""
    j = np.clip(np.rint(np.log(ex / SG[0]) / np.log(SG[1] / SG[0])).astype(int), 0, len(SG) - 1); out = np.zeros(np.broadcast(x, kick).shape)
    for a in (np.arange(na) + .5) / na * np.pi: v = np.sqrt(np.maximum(x ** 2 + kick ** 2 - 2 * x * kick * np.cos(a), 0)); b = np.minimum((v * 100).astype(int), 599); out += np.where(v < 6, F[j, b], 0)
    return out / na * 2 * np.pi * x


# ---- weights -----------------------------------------------------------------------
def weights(S, i, L, cfg="main", KR=1.5, ruwe="full", norm=True):
    """A1's population on this library. Gives each companion's weight (sums to one over a pair) and the ODDS that the pair hides one, speed and RUWE seen counted in"""
    PP = hd(); HD = PP.HD; V = PP.VAR[cfg if cfg in ("heavy", "few", "many") else "main"]; p = np.array(V["p"], float); A = json.load(open(A1F)); P = np.array(A[{"heavy": "hidden stars heavy", "few": "hidden stars few", "many": "hidden stars many"}.get(cfg, "main")]["p"]); sep, d, x = S["sep"][i], S["d"][i], S["x"][i]; O = dict(L, s=sep[:, None]); K = L["a"].shape[1] // 2
    if cfg == "zone":
        w = 0.
        for (ga, tw), lo, hi in zip(json.load(open(REPO / "_external_data/wbm27/zones.json"))["zone"], (0, 30, 100), (30, 100, 1e9)): pz = p.copy(); pz[5:7] = ga, tw; w = w + HD.rate(O, pz) * ((L["a"] >= lo) & (L["a"] < hi))
    else: w = HD.rate(O, p)
    w = w / K * (L["q"] > V.get("qlo", 0)) * (L["q"] < V.get("qhi", 2)); ps, ru = HD.passes(O, p, 1.01, KR=KR); h = w * ps * np.where((L["a"] > 3) & (L["a"] < 100), V["keep"], 1); F = h.sum(1) / np.maximum(1 - (w - h).sum(1), .2); F = np.clip(F * np.exp(P[2] * np.log(sep / 2)), 1e-5, .95)
    r = S["ruwe"][i].max(1); k = np.digitize(r, (1.02, 1.05)); ld = np.log(d / 250); z = P[11:17]; lo = P[7 + S["grp"][i]] + z[2] * ld + z[5] * (S["G"][i].max(1) / 2 - 7.5) + np.where(k == 1, z[0] + z[3] * ld, 0) + np.where(k == 2, z[1] + z[4] * ld, 0); odds = np.exp(np.clip(lo, -4, 4)) * F / (1 - F)
    ro = np.repeat(S["ruwe"][i], K, 1); rt = np.sqrt(1 + KR * L["w2"]); SR = .032                    # scatter of RUWE of quiet stars
    if ruwe == "full": bell = lambda c, s: np.exp(-.5 * np.minimum(((ro - c) / s) ** 2, 60)) / s; R = (bell(rt, SR * rt) + .05) / (bell(1., SR) + .05)
    else: R = ndtr((1.10 - rt) / (SR * rt))
    hr = h * R; hr = hr * (h.sum(1) / np.maximum(hr.sum(1), 1e-12))[:, None] if norm else hr
    mass = P[3 + S["grp"][i]] * (1 + P[1] * np.log(S["M"][i] / 1.4)); mh = np.stack([S["M1"][i], S["M2"][i]], 1) / S["M"][i][:, None]; su = np.sqrt(mass[:, None] * (1 + (L["up"] - 1) * np.repeat(mh, K, 1))); s0 = np.sqrt(mass); kick = np.hypot(L["mx"], L["my"]) * (KMS * d / S["vc"][i])[:, None]; T = widetab(); ex = np.maximum(S["ex"][i], .002) * 1.08
    p0 = speedchance(x / s0, ex / s0, np.zeros(len(i)), T) / s0; pk = np.zeros(h.shape)
    for c in range(0, len(i), 2000): q = slice(c, c + 2000); pk[q] = speedchance((x[q, None] / su[q]), ex[q, None] / su[q], kick[q] / su[q], T) / su[q]
    W = hr * pk; tot = W.sum(1); return dict(W=(W / np.maximum(tot, 1e-300)[:, None]), odds=odds * tot / np.maximum(h.sum(1), 1e-12) / np.maximum(p0, 1e-6), prior=odds, kick=kick)


# ---- likelihood --------------------------------------------------------------------
RN = np.r_[np.arange(0, 6, .15), np.geomspace(6, 400, 45)]; NR = len(RN)


def bends(D, C, L, W, na=24, rng=None):
    """for every pair the spread of |D - bend| in stated errors, over the companions and over all directions, as weights on the nodes RN"""
    n, K = W.shape; I = np.linalg.inv(C); l11 = np.sqrt(I[:, 0, 0]); l21 = I[:, 0, 1] / l11; l22 = np.sqrt(I[:, 1, 1] - l21 ** 2); r0 = np.sqrt(np.einsum("ni,nij,nj->n", D, I, D)); H_ = np.zeros((n, NR)); keep = W > 1e-5; ii, kk = np.nonzero(keep); w = W[ii, kk] / na; b = np.hypot(L["bx"][ii, kk], L["by"][ii, kk]); H0 = np.arctan2(L["by"][ii, kk], L["bx"][ii, kk])
    for a in np.arange(na) * 2 * np.pi / na:
        x, y = D[ii, 0] - b * np.cos(H0 + a), D[ii, 1] - b * np.sin(H0 + a); r = np.minimum(np.hypot(l11[ii] * x + l21[ii] * y, l22[ii] * y), RN[-1] * .999); j = np.searchsorted(RN, r, "right") - 1; t = (r - RN[j]) / (RN[j + 1] - RN[j]); H_ += np.bincount(ii * NR + j, w * (1 - t), n * NR).reshape(n, NR) + np.bincount(ii * NR + j + 1, w * t, n * NR).reshape(n, NR)
    return r0, H_ / H_.sum(1)[:, None]


GE = (13.3, 14.8, 15.8, 16.5)          # five steps of the fainter star's magnitude


class Noise:
    """scale of the stated error: five steps of magnitude, a factor for the far list, a slope with RUWE; wings: Student, or two bell curves"""
    def __init__(self, G, far, ruwe, wings="t"): self.X = np.c_[np.eye(5)[np.digitize(G, GE)], far, (ruwe - 1.02) / .03]; self.w = wings; self.m = 9 if wings != "t" else 8
    def start(self): return np.r_[np.full(5, .1), 0, 0, np.log(8.) if self.w == "t" else [-3., np.log(1.5)]]
    def f(self, t, r):
        """density of a change r stated errors long (r: pairs, or pairs by nodes)"""
        s2 = np.exp(2 * self.X @ t[:7]); s2 = s2[:, None] if np.ndim(r) == 2 else s2; u = r * r / s2
        if self.w == "t": nu = np.exp(np.clip(t[7], .7, 6)); return np.exp(-(nu / 2 + 1) * np.log1p(u / nu)) / s2
        w, k = .5 / (1 + np.exp(-t[7])), 1 + np.exp(np.clip(t[8], -4, 4)); return ((1 - w) * np.exp(-u / 2) + w / k ** 2 * np.exp(-u / 2 / k ** 2)) / s2 + 1e-300
    def draw(self, t, C, g): n = len(C); z = g.standard_normal((n, 2)) * np.exp(self.X @ t[:7])[:, None] / np.sqrt(g.chisquare(np.exp(t[7]), n) / np.exp(t[7]))[:, None]; return np.einsum("nij,nj->ni", np.linalg.cholesky(C), z)
    def pick(self, q): N = Noise.__new__(Noise); N.X, N.w, N.m = self.X[q], self.w, self.m; return N


class Pair:
    """the pair's own change: chance without and with a hidden star, given the noise t"""
    def __init__(self, N, r0, B): self.N, self.r0, self.B = N, r0, B
    def p0(self, t): return self.N.f(t, self.r0)
    def p1(self, t): return np.einsum("nb,nb->n", self.B, self.N.f(t, RN[None, :]))
    def pick(self, q): return Pair(self.N.pick(q), self.r0[q], self.B[q])


class Two:
    """both stars one by one: the hidden star bends only its own host"""
    def __init__(self, N1, r1, B1, N2, r2, B2): self.a = (N1, r1, B1, N2, r2, B2); self.N = N1
    def p0(self, t): N1, r1, _, N2, r2, _ = self.a; return N1.f(t, r1) * N2.f(t, r2)
    def p1(self, t): N1, r1, B1, N2, r2, B2 = self.a; g = lambda N, B: np.einsum("nb,nb->n", B, N.f(t, RN[None, :])); return g(N1, B1) * N2.f(t, r2) + N1.f(t, r1) * g(N2, B2)
    def pick(self, q): return Two(*[x.pick(q) if isinstance(x, Noise) else x[q] for x in self.a])


def fitslow(Q, odds):
    """noise and phi together on the slow pairs; ln L along phi with the noise fitted anew"""
    N = Q.N
    def nll(t, ph): return -np.sum(np.log((Q.p0(t) + (ph * odds * Q.p1(t) if ph > 0 else 0)) / (1 + ph * odds)))
    pri = lambda t: 5e-4 * np.sum(t[5:7] ** 2) + 5e-4 * (t[7] - 2) ** 2 + (5e-4 * t[8] ** 2 if len(t) > 8 else 0)      # keeps an unused number in place, nothing more
    val = {}; keep = {}
    def at(q, t0):
        q = float(q); r = minimize(lambda v: nll(v, q) + pri(v), t0, method="L-BFGS-B", options=dict(maxiter=60)); val[q], keep[q] = -r.fun, r.x; return val[q]
    o = minimize(lambda v: nll(v[:-1], v[-1]) + pri(v), np.r_[N.start(), .5], method="L-BFGS-B", bounds=[(None, None)] * N.m + [(0, 15)], options=dict(maxiter=120)); ph = float(o.x[-1]); val[ph], keep[ph] = -o.fun, o.x[:-1]; at(0., keep[ph]); at(1., keep[ph])
    def edge(sg, best, top):
        a, h = best, .12
        for _ in range(14):
            b = float(max(best + sg * h, 0)); b in val or at(b, keep[a])
            if val[b] < top - .5 or b == 0: break
            a, h = b, h * 1.6
        if val[b] >= top - .5: return b
        u, v = np.sqrt(max(top - val[a], 0)), np.sqrt(top - val[b]); return a + (b - a) * (np.sqrt(.5) - u) / (v - u)
    for _ in range(3):
        best = max(val, key=val.get); top = val[best]; hi = edge(1, best, top); lo = edge(-1, best, top) if best > 0 else 0.
        if max(val.values()) <= top + .02: break
    return dict(phi=best, e=(hi - lo) / 2 if lo > 0 else hi - best, t=keep[best], over0=top - val[0.], over1=top - val[1.], share=float(np.mean(best * odds / (1 + best * odds))), a1share=float(np.mean(odds / (1 + odds))))


PG = np.linspace(0, 1, 401)


def fitshare(Q, t):
    """share of the pairs that hide a companion, with the error as the slow pairs give it"""
    a, b = Q.p0(t), Q.p1(t); L = np.log(np.maximum(a[:, None] * (1 - PG) + b[:, None] * PG, 1e-300)).sum(0); k = L.argmax(); q = np.flatnonzero(L > L[k] - .5); lo, hi = PG[q[0]], PG[q[-1]]; e = hi - PG[k] if q[0] == 0 else PG[k] - lo if q[-1] == 400 else (hi - lo) / 2; return dict(psi=float(PG[k]), e=float(max(e, .0025)), over0=float(L[k] - L[0]), over1=float(L[k] - L[-1]))


def noise(S, i, wings="t"): return Noise(S["G"][i].max(1), S["grp"][i], S["ruwe"][i].max(1), wings)


if __name__ == "__main__":
    a = sys.argv[1:]; t0 = time.time()
    if a[0] == "lib": make(a[1], *map(int, a[2:5]))
    if a[0] == "check":
        S = table(); g = np.random.default_rng(7); PP = hd(); HD = PP.HD; i = np.flatnonzero(S["set"] == 0)[::60]; d, MG, G = np.repeat(S["d"][i], 2), S["MG"][i].ravel(), S["G"][i].ravel(); K = 150; o = companions(d, MG, G, K, g, HD); r = lambda x: np.repeat(x, K); w = HD.library(r(d), r(np.repeat(S["sep"][i], 2)), r(MG), r(G), g); km = KMS * r(d)
        print("own orbits / WBM20's: by size of orbit, 25, 50, 75, 90 per cent of false motion (km/s), of the change (km/s), of the leftover w2"); f = lambda v: " ".join("%7.3f" % y for y in np.percentile(v, (25, 50, 75, 90)))
        for lo, hi in ((.5, 3), (3, 10), (10, 30), (30, 60), (60, 100), (100, 300)):
            A, B = (o["a"] >= lo) & (o["a"] < hi), (w["a"] >= lo) & (w["a"] < hi); print("%5.1f to %5.1f au own  " % (lo, hi), f(np.hypot(o["mx"], o["my"])[A] * km[A]), "|", f(np.hypot(o["bx"], o["by"])[A] * km[A]), "|", f(o["w2"][A])); print("                 WBM20", f(np.hypot(*w["mu"][B].T) * km[B]), "|", f(np.hypot(*w["dmu"][B].T) * km[B]), "|", f(w["w2"][B]))
        for nm in ("slow", "quick"):
            i, L = load(nm, 1)
            for cfg in ("main", "zone", "heavy", "few", "many"):
                W = weights(S, i, L, cfg); s = S["set"][i]; sh = W["odds"] / (1 + W["odds"]); bend = np.hypot(L["bx"], L["by"]) * 1; e = np.sqrt(np.einsum("nii->n", S["C"][i]) / 2)[:, None]
                for c, t in ((0, "slow"), (1, "middle"), (2, "fast")):
                    for gr in (0, 1):
                        q = (s == c) & (S["grp"][i] == gr)
                        if q.any(): am = np.average(np.sort(L["a"][q], 1) * 0 + L["a"][q], weights=W["W"][q]); srt = np.argsort(L["a"][q].ravel()); cw = np.cumsum(W["W"][q].ravel()[srt]); print("%-6s %-6s %-4s pairs %5d | A1's share %.3f before speed %.3f | middle orbit %.0f au | bend over 1, 2, 3, 5 stated errors %s | draws that count (least, middle) %.0f %.0f" % (cfg, t, ("near", "far")[gr], q.sum(), sh[q].mean(), (W["prior"] / (1 + W["prior"]))[q].mean(), L["a"][q].ravel()[srt][np.searchsorted(cw, cw[-1] / 2)], " ".join("%.2f" % ((W["W"] * (bend > z * e))[q].sum() / q.sum()) for z in (1, 2, 3, 5)), *np.quantile(1 / (W["W"][q] ** 2).sum(1), (0, .5))))
    print(*a, "%.0f s" % (time.time() - t0), flush=True)
