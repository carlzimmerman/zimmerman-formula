"""LTS1 (FROZEN_CRITERIA.md 421b9a5a22, addenda A1 232163f09b, A2 fffb717d4a): the two sets of rules left by CLO1, each run as one law. Part 1, galaxies inside clusters. Alt only.
python3 -W ignore -B lts1.py run SET GAL ORB N [name=value ...]    SET: P (slow parts pass) or B (what both sets share, no speed limit)
Units kpc, km/s, Msun; time in billion years. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, time, ctypes, subprocess; sys.dont_write_bytecode = True
ME = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(ME)); sys.path.insert(0, ROOT + "/closure_2026_12_27/GIC1_galaxies_in_clusters_all_rules")
import numpy as np; from concurrent.futures import ThreadPoolExecutor; from scipy.spatial import cKDTree; from scipy.linalg import solve_banded
import gic1 as g1; from gic1 import C, L3, G
BOX = ROOT + "/_external_data/lts1"; LIB = BOX + "/lts1.so"; NT = int(os.environ.get("NT", 3)); D0, ETA, A = C.D0, C.ETA, g1.A0["alt"]; B = .0752; KX = g1.KV / L3.TU; TU = L3.TU
if not os.path.exists(LIB) or os.path.getmtime(LIB) < os.path.getmtime(ME + "/lts1.c"): os.makedirs(BOX, exist_ok=True); subprocess.check_call(["cc", "-O3", "-ffast-math", "-mcpu=native", "-shared", "-o", LIB + ".%d" % os.getpid(), ME + "/lts1.c"]); os.replace(LIB + ".%d" % os.getpid(), LIB)
_ = ctypes.CDLL(LIB); P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p); I_, D_, N_ = ctypes.c_int, ctypes.c_double, ctypes.c_long; EX = ThreadPoolExecutor(NT)
END = "LTS1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
Epush = lambda D: L3.push(D, D0, ETA)
def wall(D): t = np.clip(2 * D / D0 - 1, 0., 1.); return B * 12 * t * (1 - t) / D0
# ---- class Shells: copied unchanged from slg1.py of lane SLG1 (as on 28 December 2026)
class Shells:
    """pull of all and of the calm charge, and the push in one of three forms. S: strength p(q) against the calm charge's own pull q, place by place, its mean taken off (GIC1, GIC2, GIC3, CLS1). Q: the slope of the potential y of OWH12's action, lap y = div(p(q) q/|q|). A: STA1's action, div D(E) = 4 pi G rho with E a slope, round part in full, the rest to first order"""
    def __init__(s, L=4, r0=.3, r1=4000., n=265, na=12): s.L, s.nr = L, n; s.K = (L + 1) ** 2; s.l0 = math.log(r0); s.dl = math.log(r1 / r0) / (n - 1); s.r = np.geomspace(r0, r1, n); s.l = np.concatenate([[l] * (2 * l + 1) for l in range(L + 1)]).astype(float); z, w = np.polynomial.legendre.leggauss(na); ph = (np.arange(2 * na) + .5) * math.pi / na; Z, H = np.meshgrid(z, ph, indexing="ij"); R = np.sqrt(1 - Z ** 2); u = np.stack([R * np.cos(H), R * np.sin(H), Z], -1).reshape(-1, 3).copy(); s.w = np.repeat(w * math.pi / na, 2 * na); s.S = np.zeros((len(u), s.K)); s.T = np.zeros((len(u), s.K, 3)); _.shapes(N_(len(u)), P_(u), I_(L), P_(s.S), P_(s.T)); s.u = u; s.W = 0.
    def cuts(s, n): q = np.linspace(0, n, NT + 1).astype(int); return list(zip(q[:-1], q[1:]))
    def drop(s, x, m):
        def f(ab): a, b = ab; o = np.zeros((s.nr, s.K)); y, w = x[a:b], m[a:b]; _.dep(N_(b - a), P_(y), P_(w), I_(s.L), D_(s.l0), D_(s.dl), I_(s.nr), P_(o)); return o
        return sum(EX.map(f, s.cuts(len(x))))
    def look(s, x, f, d):
        na = len(f); f, d = np.ascontiguousarray(f), np.ascontiguousarray(d); o = np.zeros((len(x), na, 3))
        def h(ab): a, b = ab; y, z = x[a:b], o[a:b]; _.ev(N_(b - a), P_(y), I_(s.L), D_(s.l0), D_(s.dl), I_(s.nr), I_(na), P_(f), P_(d), P_(z))
        list(EX.map(h, s.cuts(len(x)))); return o
    def pot(s, c):
        """value and radial slope of the potential (times 1/G) of shells with masses c"""
        q = math.exp(-s.dl); a = np.zeros_like(c); b = np.zeros_like(c); ql, qm = q ** s.l, q ** (s.l + 1)
        for k in range(1, s.nr): a[k] = (a[k - 1] + c[k - 1]) * ql
        for k in range(s.nr - 2, -1, -1): b[k] = (b[k + 1] + c[k + 1]) * qm
        r = s.r[:, None]; return -(a + b + c) / r, ((s.l + 1) * (a + c / 2) - s.l * (b + c / 2)) / r ** 2
    def slope(s, f, d, a0):
        """form Q from the calm charge's potential: value and radial slope of y"""
        r = s.r[:, None]; Fr = d @ s.S.T; Ft = np.einsum("kj,ijc->kic", f, s.T) / r[:, :, None]; q = np.sqrt(Fr ** 2 + (Ft ** 2).sum(2)) + 1e-30; D = G * q / a0; E = Epush(D); u = a0 * E / q
        s.W = a0 ** 2 / (4 * math.pi * G) * float(((s.energy(D) * s.w).sum(1) * s.r ** 3).sum() * s.dl)
        a = (u * Fr * s.w) @ s.S; b = np.einsum("kic,ijc->kj", u[:, :, None] * Ft * s.w[None, :, None], s.T); p, m = s.l * a + b, -(s.l + 1) * a + b; q = math.exp(-s.dl); ql, qm = q ** (s.l + 1), q ** s.l; h = .5 * s.dl; I1, I2 = np.zeros_like(a), np.zeros_like(a)      # I1 = r^-(l+1) int r'^(l+1) p dr', I2 = r^l int r'^-l m dr'
        z1, z2 = p * r, m * r; I1[0] = z1[0] / (s.l + 3)
        for k in range(1, s.nr): I1[k] = (I1[k - 1] + h * z1[k - 1]) * ql + h * z1[k]
        for k in range(s.nr - 2, -1, -1): I2[k] = (I2[k + 1] + h * z2[k + 1]) * qm + h * z2[k]
        return (I1 + I2) / (4 * math.pi), (-(s.l + 1) * I1 / r + s.l * I2 / r + (2 * s.l + 1) * a) / (4 * math.pi)
    _t = None
    def energy(s, D):
        if s._t is None: x = np.r_[0., np.geomspace(1e-4, 1e6, 60000)]; e = Epush(x); s._t = x, np.r_[0., np.cumsum(.5 * (e[1:] + e[:-1]) * np.diff(x))]
        return np.interp(D, *s._t)
    def action(s, c, d, a0):
        """form A: round part from the law, l >= 1 to first order: (r^2 kr chi')' - l (l + 1) kt chi = 4 pi G r^2 rho_lm / a0"""
        D = np.maximum(G * d[:, 0] / a0, 0.); E = Epush(D); on = np.flatnonzero(E > 0); f, o = np.zeros_like(c), np.zeros_like(c); o[:, 0] = a0 * E; k = min(on[-1] + 1, s.nr - 1) if len(on) else 0; e = np.maximum(E[:k], 1e-6); h = 1e-4 * e
        if k < 8: return f, o
        inv = lambda E_: np.maximum(D0, E_ / (1 + E_)) + ETA * E_; kr = (inv(e + h) - inv(e - h)) / (2 * h); kt = inv(e) / e; r = s.r[:k]; rm = np.sqrt(s.r[:-1] * s.r[1:])[:k]; km = np.sqrt(kr * np.r_[kr[1:], kr[-1]]); w = rm ** 2 * km / (s.r[1:k + 1] - r)
        for l in range(1, s.L + 1):
            j = np.flatnonzero(s.l == l); B = np.zeros((3, k)); t = l * (l + 1) * kt * r * s.dl; B[1] = -(w + np.r_[0., w[:-1]] + t); B[0, 1:] = w[:-1]; B[2, :-1] = w[:-1]; f[:k, j] = a0 * solve_banded((1, 1), B, (2 * l + 1) * G * c[:k, j] / a0)
        g = np.gradient(f[:k + 1], s.dl, axis=0) / s.r[:k + 1, None]; o[:k, 1:] = g[:k, 1:]; return f, o
    def pull(s, x, m, calm, a0, push):
        """pull on all points, push on the calm ones (km/s)^2/kpc; the net push before its mean is taken off, over its mean size"""
        cs, cc = s.drop(x, np.where(calm, 0., m)), s.drop(x, np.where(calm, m, 0.)); (f, d), (fc, dc) = s.pot(cs + cc), s.pot(cc); F, U = [f, fc], [d, dc]
        if push == "Q": z = s.slope(fc, dc, a0); F.append(z[0]); U.append(z[1])
        if push == "A": z = s.action(cc, dc, a0); F.append(z[0]); U.append(z[1])
        o = s.look(x, np.array(F), np.array(U)); a = -G * o[:, 0]; ge = -G * o[calm, 1]; q = np.sqrt((ge * ge).sum(1)) + 1e-30; h = -(a0 * Epush(q / a0) / q)[:, None] * ge if push == "S" else o[calm, 2] if push in "QA" else np.zeros_like(ge); s.phi = (cs + cc, f); return a, h, np.sqrt((h * h).sum(1))
# ---- this lane
nrm3 = lambda V: np.sqrt((V * V).sum(-1)) + 1e-30
def along(V, f): q = nrm3(V); return (f(q) / q)[..., None] * V
def tail(q, y): return np.r_[np.cumsum((.5 * (y[1:] + y[:-1]) * np.diff(q))[::-1])[::-1], 0.]      # summed from q outward
class Town:
    """the cluster of GIC1 (5e14 Msun, held still) with its cold charge by state. full: A1's shares from GRH6B's clusters, GIC2's beyond 700 kpc; else GIC2's at every radius, all loose"""
    GIC2 = dict(P=(.015, .049, .149, .270, .297, .371, .440, .611), B=(.022, .040, .165, .288, .275, .347, .463, .605))
    def __init__(s, set_, part=1., full=True, gal=.18, loosepush=True, allloose=False):
        S = g1.Sea(C.Cluster()); s.r, s.rho, s.sig, s.cl = S.r, S.cold * S.rho, S.sig, S.c; R2, g = np.array([.05, .15, .25, .35, .45, .6, .85, 1.25]) * 1600., Town.GIC2[set_]
        if full: s.lo = np.interp(s.r, np.r_[50., 150, 250, 400, 600, R2[4:]], np.r_[0., .0015, .0126, .0534, .2683, g[4:]]); s.se = np.interp(s.r, [50., 150, 250, 400, 600, 720], [.388, .2962, .0861, .0657, .0566, 0.])
        else: s.lo, s.se = np.interp(s.r, R2, g), 0. * s.r
        if allloose: s.lo, s.se, gal = np.ones_like(s.r), 0. * s.r, 0.
        s.lo, s.se, s.gal = part * s.lo, part * s.se, part * gal; M = lambda f: np.r_[0., np.cumsum(.5 * ((f * s.rho * s.r ** 2)[1:] + (f * s.rho * s.r ** 2)[:-1]) * np.diff(s.r))] * 4 * math.pi
        s.dl, s.ds = G * M(s.lo) / s.r ** 2 / A * (1. if loosepush else 0.), G * M(s.se) / s.r ** 2 / A; far = s.r < 3200.; E = Epush(s.dl + s.ds) * far
        s.yl = tail(s.r, A * E); s.H = tail(s.r, A * (E - wall(s.ds))); s.F2 = A * (E - wall(s.ds)); s.F1 = A * Epush(s.dl) * far; s.v = np.sqrt(G * S.c.M(s.r) / s.r); s.on = bool(loosepush)
    def at(s, X, *t): R = nrm3(X); return [np.interp(R, s.r, q) for q in t]
    def vec(s, X, t): R = nrm3(X); return (np.interp(R, s.r, t) / R)[..., None] * X
class Law(Shells):
    """GRH6's energy F in three dimensions. Its slope for settled charge: Laplace y = a0 div P, P = (strength) x (direction), the part that is there without the galaxy taken out and put on by itself"""
    def __init__(s, **k): super().__init__(**k); s.TT = s.T.transpose(0, 2, 1).reshape(-1, s.K); s.grid = s.r[:, None, None] * s.u; s.Wr = np.repeat(s.w, 3)
    def split(s, x, m, kd):
        x = np.ascontiguousarray(x)
        def f(ab): a, b = ab; o = np.zeros((3, s.nr, s.K)); y, w, k = x[a:b], m[a:b], kd[a:b]; _.depk(N_(b - a), P_(y), P_(w), P_(k), I_(s.L), D_(s.l0), D_(s.dl), I_(s.nr), P_(o)); return o
        return sum(EX.map(f, s.cuts(len(x))))
    def grad(s, f, d): return (G / A) * ((d @ s.S.T)[..., None] * s.u + (f @ s.TT.T).reshape(s.nr, -1, 3) / s.r[:, None, None])      # slope of the potential at the grid, in a0
    def back(s, P):
        """y and its radial slope from the field P (in a0)"""
        r = s.r[:, None]; a = A * ((P * s.u).sum(-1) * s.w) @ s.S; b = A * (P.reshape(s.nr, -1) * s.Wr) @ s.TT; p, m = s.l * a + b, -(s.l + 1) * a + b; q = math.exp(-s.dl); ql, qm = q ** (s.l + 1), q ** s.l; h = .5 * s.dl; I1, I2 = np.zeros_like(a), np.zeros_like(a); z1, z2 = p * r, m * r; I1[0] = h * z1[0]
        for k in range(1, s.nr): I1[k] = (I1[k - 1] + h * z1[k - 1]) * ql + h * z1[k]
        for k in range(s.nr - 2, -1, -1): I2[k] = (I2[k + 1] + h * z2[k + 1]) * qm + h * z2[k]
        return (I1 + I2) / (4 * math.pi), (-(s.l + 1) * I1 / r + s.l * I2 / r + (2 * s.l + 1) * a) / (4 * math.pi)
    def force(s, x, m, kd, form="Q", town=None, Xc=None, energy=False):
        """x from the galaxy's middle, kd 0, 1, 2. Accelerations of all, without the cluster's pull"""
        x = np.ascontiguousarray(x); kd = np.ascontiguousarray(kd, dtype=np.int64)
        c = s.split(x, m, kd); f, d = s.pot(c.sum(0)); s.cf = c.sum(0), f; F, U = np.zeros((3, s.nr, s.K)), np.zeros((3, s.nr, s.K)); F[0], U[0] = f, d; one, two = bool((kd == 1).any()), bool((kd == 2).any()); X = s.grid + Xc if town else None; L0 = town.vec(X, town.dl) if town and town.on else None; W = 0.
        if one:
            f1, d1 = s.pot(c[1]); V = s.grad(f1, d1); T = V if L0 is None else V + L0
            if form == "Q": P = along(T, Epush) - along(V, wall); P = P if L0 is None else P - along(L0, Epush); F[1], U[1] = s.back(P)
            if energy: W += s.stock(T, V) - (s.stock(L0, None) if L0 is not None else 0.)
        if two: f2, d2 = s.pot(c[2]); V = s.grad(f2, d2); S0 = town.vec(X, town.ds); T0 = S0 if L0 is None else S0 + L0; P = along(V + T0, Epush) - along(T0, Epush) - along(V + S0, wall) + along(S0, wall); F[2], U[2] = s.back(P); W += s.stock(V + T0, V + S0) - s.stock(T0, S0) if energy else 0.
        o = np.zeros((len(x), 3))
        def h(ab): a, b = ab; y, k, z = x[a:b], kd[a:b], o[a:b]; _.acck(N_(b - a), P_(y), P_(k), I_(s.L), D_(s.l0), D_(s.dl), I_(s.nr), P_(F), P_(U), D_(G), P_(z))
        list(EX.map(h, s.cuts(len(x)))); s.W = W
        if form == "S" and one: k = np.flatnonzero(kd == 1); V = (G / A) * s.look(x[k], f1[None], d1[None])[:, 0]; g = A * along(V, lambda D: Epush(D) - wall(D)); o[k] += g - g.mean(0)
        if town:
            if two: k = np.flatnonzero(kd == 2); o[k] += town.vec(x[k] + Xc, town.F2)
            if one and town.on: k = np.flatnonzero(kd == 1); o[k] += town.vec(x[k] + Xc, town.F1)
        return o
    def stock(s, T, V):
        """the energy F, less gravity: a0^2/(4 pi G) times the sum over space of U(|T|) - b S(|V|)"""
        e = s.energy(nrm3(T));
        if V is not None: t = np.clip(2 * nrm3(V) / D0 - 1, 0., 1.); e = e - B * t * t * (3 - 2 * t)
        return A ** 2 / (4 * math.pi * G) * float(((e * s.w).sum(1) * s.r ** 3).sum() * s.dl)
Q_ = np.geomspace(.3, 4000., 1200)
def spheres(r, k, m):
    """depth of push, and of push and wall, on spheres round the middle, of the bits k (distance r)"""
    D = G * m * np.searchsorted(np.sort(r[k]), Q_) / Q_ ** 2 / A; E = Epush(D); return tail(Q_, A * E), tail(Q_, A * (E - wall(D))), D
RULES = dict(wb=750., q=.15, lam=0., heal=1, pay=1, old=0, over=1, ten=0, line=1 / 6, still=1., hot=1.25)
def move(x, v, m, NS, orb=None, town=None, form="Q", T=5., dt=.0005, seed=1, L=4, Ms=1e11, Re=5., log=None, meets=True, **r_):
    """GIC1's leapfrog with GRH6's meetings. st: 0 broken, 1 settled in the galaxy, 2 settled in the cluster; stars stay 0"""
    o = {**RULES, **r_}; assert set(o) == set(RULES), set(o) - set(RULES); n = len(m); S = Law(L=L); st = np.zeros(n, np.int64); st[NS:] = 1; x, v = x.copy(), v.copy(); _.seed(N_(seed)); g = np.random.default_rng(1000 + seed); cnt = np.zeros(24); mb = m[-1]; K_ = np.arange(NS, n); EV = int(round(.004 / dt)); rest = np.zeros(n - NS); op = np.array([o[k] for k in "wb q lam heal pay old over".split()], float); rounds = 0
    if orb: X0, V0 = town.cl.start(*orb); x += X0; v += V0
    def mid(): c = np.median(x[:NS], 0); z = ((x[:NS] - c) ** 2).sum(1) < 100; return (x[:NS][z].mean(0), v[:NS][z].mean(0)) if z.any() else (c, np.median(v[:NS], 0))
    def acc(): c = mid()[0]; a = S.force(x - c, m, st, form, town if orb else None, c); return a + town.cl.pull(x) if orb else a
    def meet():
        nonlocal rounds, rest
        c, u = mid(); y = x[K_]; w = v[K_].copy(); s = st[K_].copy(); d = y - c; r = nrm3(d); rounds += 1; allr = np.sort(nrm3(x - c)); w_ = np.r_[0., np.cumsum(m[np.argsort(nrm3(x - c))])]; Mr = w_[np.searchsorted(allr, r)]
        y1, h1, D1 = spheres(r, s == 1, mb); u2 = ((w - u) ** 2).sum(1); rg = (u2 <= o["line"] ** 2 * G * Mr / r).astype(float); Hg, yg = np.interp(r, Q_, h1), np.interp(r, Q_, y1); rc, Hc, yc = np.zeros(len(r)), np.full(len(r), 1e30), np.zeros(len(r))
        if o["old"]: rg = ((u2 < o["line"] ** 2 * math.sqrt(G * A * Ms)) & (np.interp(r, Q_, D1) > D0)).astype(float)
        if orb:
            R = nrm3(y); y2 = np.interp(r, Q_, spheres(r, s == 2, mb)[0]) if (s == 2).any() else 0.; yl, hc, vc = town.at(y, town.yl, town.H, town.v); Hc, yc = hc + y2, yl + y2; rc = (nrm3(w) <= vc / 6).astype(float)
            if o["over"] and o["ten"] and rounds % 10 == 0: z = (s == 1) & (rg > .5) & (Hc < Hg); s[z] = 2; cnt[21] += z.sum()
        tr = cKDTree(y, balanced_tree=False, compact_nodes=False); e, nb = tr.query(y, 17, workers=NT); e = e[:, -1]; many = np.full(len(r), 16.); z = e < C.EPS
        if z.any(): many[z] = tr.query_ball_point(y[z], C.EPS, return_length=True, workers=NT) - 1.
        odds = 1 - np.exp(-KX * many * mb / (4 / 3 * math.pi * np.maximum(e, C.EPS) ** 3) * EV * dt); nb = np.ascontiguousarray(nb[:, 1:]).astype(np.int64); od = g.permutation(len(r)).astype(np.int64)
        _.own(N_(len(r)), P_(od), I_(16), P_(nb), P_(odds), P_(w), P_(s), P_(rg), P_(rc), P_(Hg), P_(Hc), P_(yg), P_(yc), P_(op), P_(cnt))
        if orb:
            rho, lo, se, sg, vc = (np.ascontiguousarray(q) for q in town.at(y, town.rho, town.lo, town.se, town.sig, town.v)); live = s > 0; ga = np.full(len(r), town.gal * live.mean()); od2 = 1 - np.exp(-KX * rho * EV * dt); ln = np.full(len(r), math.sqrt(math.sqrt(G * A * 5e14 / 7)) / 6) if o["old"] else vc / 6
            _.sea(N_(len(r)), P_(od2), P_(w), P_(s), P_(rg), P_(rc), P_(Hg), P_(Hc), P_(yg), P_(yc), P_(lo), P_(se), P_(ga), P_(sg), P_(ln), P_(yl), D_(1 - rg[s == 1].mean() if (s == 1).any() else 1.), D_(o["hot"]), D_(o["still"]), P_(op), P_(cnt))
        v[K_] = w; st[K_] = s; rest = np.where(s == 1, rg, 0.)
    RR = [4 / 3 * Re, 10., 30., 100., 300.]
    def book():
        c, u = mid(); r = nrm3(x - c); q = st[K_]; b = r[K_]; return dict(stars=[float(m[:NS][r[:NS] < z].sum()) for z in RR], g=[float(mb * ((b < z) & (q == 1)).sum()) for z in RR], c=[float(mb * ((b < z) & (q == 2)).sum()) for z in RR], b=[float(mb * ((b < z) & (q == 0)).sum()) for z in RR], share=[float((q == z).mean()) for z in (1, 2, 0)], rest=float(rest[q == 1].mean()) if (q == 1).any() else 0., at=float(np.linalg.norm(c)), half=float(np.median(np.sort(r[:NS]))), away=float(np.linalg.norm(x[K_][b < 60].mean(0) - c)) if (b < 60).any() else 0.)
    a = acc(); h = dt / TU; out = []; K = int(round(T / dt)); t0 = time.time(); Bk = int(round(.1 / dt))
    for k in range(K + 1):
        if k % Bk == 0:
            out.append(dict(t=k * dt, **book())); e = out[-1]
            if log and k % (Bk * 10) == 0: print("   %s %.1f Gyr, %.0f s: log mass in %.1f kpc %.4f, in the galaxy %.3f, in the cluster %.3f, broken %.3f, at rest %.2f" % (log, k * dt, time.time() - t0, RR[0], math.log10(sum(e[z][0] for z in ("stars", "g", "c", "b"))), *e["share"], e["rest"]), flush=True)
        if k < K:
            v += .5 * h * a; x += h * v; a = acc(); v += .5 * h * a
            if meets and (k + 1) % EV == 0: meet()
    return out, cnt.tolist()
def begin(gal, N, draw=2):
    Ms, Re = g1.GAL[gal]; old = C.NC; C.NC = N; x, v, m, i = C.build("alt", Ms, Re, seed=draw); C.NC = old; return x, v, m, C.NS
LAM = dict(P=.2, B=0.)
def one(set_, gal, orb, N=80000, tag="", draw=2, town={}, **k):
    global B
    if k.get("old"): B = 0.      # GIC3's rules know no wall
    p = "%s/%s_%s_%s_%d%s.json" % (BOX, set_, gal, orb, N, tag)
    if os.path.exists(p): return json.load(open(p))
    t = time.time(); x, v, m, NS = begin(gal, N, draw); Ms, Re = g1.GAL[gal]; out, c = move(x, v, m, NS, g1.ORB[orb], Town(set_, **town) if g1.ORB[orb] else None, seed=draw, Ms=Ms, Re=Re, log=os.path.basename(p)[:-5], **{"lam": LAM[set_], **k}); z = dict(set=set_, gal=gal, orb=orb, N=N, tag=tag, draw=draw, town=town, opts=k, out=out, count=c, sec=time.time() - t); json.dump(z, open(p + ".part", "w")); os.replace(p + ".part", p); return z
def last(z, w=("stars", "g", "c", "b"), j=0): return float(np.mean([math.log10(max(sum(e[k][j] for k in w), 1.)) for e in z["out"][-5:]]))
if __name__ == "__main__" and sys.argv[1] == "run":
    k = {a.split("=")[0]: eval(a.split("=", 1)[1], {}) for a in sys.argv[6:]}; one(sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), **k)
