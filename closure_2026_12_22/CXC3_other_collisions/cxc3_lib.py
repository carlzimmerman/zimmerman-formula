"""CXC3: two clusters collide, on the processor (FROZEN_CRITERIA.md section 3). Halo in balance as in ../CXC1_clocks_cannot_cross/cxc1_core.py; loops in cxc3_fluid.c.
Units: Mpc, 1000 km/s, 1e14 Msun; time unit 0.97779 Gyr. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, math, ctypes, subprocess, hashlib
for v in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np, scipy.fft as sf
from scipy.ndimage import gaussian_filter
HERE = os.path.dirname(os.path.abspath(__file__)); BIG = os.path.dirname(os.path.dirname(HERE)) + "/_external_data/cxc3"; os.makedirs(BIG, exist_ok=True); G0 = 0.430091; GYR = 0.97779; DS = 0.025; SMO = (0.05, 0.10, 0.15)
def lib():
    src = open(HERE + "/cxc3_fluid.c", "rb").read(); p = BIG + "/cxc3_fluid_%s.dylib" % hashlib.md5(src).hexdigest()[:8]
    if not os.path.exists(p): t = p + ".%d" % os.getpid(); subprocess.check_call(["cc", "-O3", "-ffast-math", "-mcpu=native", "-shared", "-o", t, HERE + "/cxc3_fluid.c"]); os.replace(t, p)
    L = ctypes.CDLL(p); L.speed.restype = ctypes.c_float; return L
_L = lib(); f_ = ctypes.c_float; d_ = ctypes.c_double; n_ = ctypes.c_long; P = lambda a: a.ctypes.data_as(ctypes.c_void_p)
def halo(n, R, Mc, rc, fgas=.17, Rg=1., G=G0, nr=6000):
    """clock rho = C h^n in balance in the common well of clock and gas; gas beta 2/3 with core rc, edge Rg, pressure from balance"""
    r = np.linspace(0, max(R, Rg), nr + 1); rm = .5 * (r[1:] + r[:-1]); dr = r[1]; vol = 4 * np.pi / 3 * (r[1:] ** 3 - r[:-1] ** 3); rg = np.where(rm < Rg, 1 / (1 + (rm / rc) ** 2), 0.); rg *= fgas * Mc / (rg * vol).sum(); y = np.pi * rm / R; rho = np.where(rm < R, np.sin(np.minimum(y, np.pi)) / y, 0.); rho *= Mc / (rho * vol).sum()
    for _ in range(400):
        M = np.r_[0, np.cumsum((rho + rg) * vol)]; g = np.zeros_like(r); g[1:] = G * M[1:] / r[1:] ** 2; h = np.r_[np.cumsum((.5 * (g[1:] + g[:-1]) * dr)[::-1])[::-1], 0.]; hh = np.clip(h - np.interp(R, r, h), 0, None); hm = .5 * (hh[1:] + hh[:-1]) * (rm < R); new = hm ** n; C = Mc / (new * vol).sum(); new *= C; d = (np.abs(new - rho) * vol).sum() / Mc; rho = .5 * (rho + new)
        if d < 1e-7: break
    Pg = np.r_[np.cumsum((rg * .5 * (g[1:] + g[:-1]) * dr)[::-1])[::-1], 0.]; return dict(r=rm, vol=vol, rho=rho, rhog=rg, Pg=.5 * (Pg[1:] + Pg[:-1]), h=hm, K=C ** (-1. / n) / (n + 1), n=n, R=R, Mc=Mc, Mg=fgas * Mc)
def lensmass(H, b=.3): return float(((H["rho"] + H["rhog"]) * H["vol"] * (1 - np.sqrt(np.clip(1 - (b / np.maximum(H["r"], 1e-9)) ** 2, 0, None)))).sum())
def halo_lens(n, R, M, rc, **k):
    lo, hi = .3 * M, 40 * M
    for _ in range(45):
        m = math.sqrt(lo * hi); lo, hi = (m, hi) if lensmass(halo(n, R, m, rc, nr=1500, **k)) < M else (lo, m)
    return halo(n, R, math.sqrt(lo * hi), rc, **k)
def good(n):
    n = int(math.ceil(n / 2) * 2)
    while True:
        m = n
        for p in (2, 3, 5):
            while m % p == 0: m //= p
        if m == 1: return n
        n += 2
class Gravity:
    """pull of a density on a grid with empty space around it, by Fourier transform"""
    def __init__(s, sh, dx, G):
        s.sh, s.PP = sh, [2 * q for q in sh]; ax = [np.minimum(np.arange(p), p - np.arange(p)) * dx for p in s.PP]; r = np.sqrt(ax[0][:, None, None] ** 2 + ax[1][None, :, None] ** 2 + ax[2][None, None] ** 2); r[0, 0, 0] = 1; k = -G * dx ** 3 / r; k[0, 0, 0] = -G * dx ** 2 * 2.3800774; s.K = sf.rfftn(k.astype(np.float32)).real.astype(np.float32); s.dx = dx; s.b = np.zeros(s.PP, np.float32)
    def acc(s, rho, g):
        n = s.sh; s.b[:n[0], :n[1], :n[2]] = rho.reshape(n); f = sf.rfftn(s.b); f *= s.K; p = np.ascontiguousarray(sf.irfftn(f, s=s.PP, overwrite_x=True)[:n[0], :n[1], :n[2]]).astype(np.float32); _L.grad(*n, P(p), f_(s.dx), P(g))
class Sim:
    """two halos (H, place, speed); cold: clock (no heat, mass and momentum kept) or bodies (pass through each other); mg: mass of the galaxies' point on each half"""
    def __init__(s, halos, box, dx, cold="clock", G=G0, mg=.03, npart=300000, seed=1):
        s.sh = tuple(good(b / dx) for b in box); s.dx, s.cold = dx, cold; s.N = N = int(np.prod(s.sh)); X = [(np.arange(n) + .5 - n / 2) * dx for n in s.sh]; dv = dx ** 3; rc, S, rg, Pg = [np.zeros(s.sh) for _ in range(4)]; mc, m_g = np.zeros((3,) + s.sh), np.zeros((3,) + s.sh); best = np.full(s.sh, np.inf); Kn = np.zeros(s.sh); rng = np.random.default_rng(seed); px, pv, pm = [], [], []; sub = (-.25 * dx, .25 * dx)
        for H, x0, v0 in halos:
            a, b, c = np.zeros(s.sh), np.zeros(s.sh), np.zeros(s.sh)
            for i in sub:
                for j in sub:
                    for k in sub: r = np.sqrt((X[0] + i - x0[0])[:, None, None] ** 2 + (X[1] + j - x0[1])[None, :, None] ** 2 + (X[2] + k - x0[2])[None, None] ** 2); a += np.interp(r, H["r"], H["rho"], right=0) / 8; b += np.interp(r, H["r"], H["rhog"], right=0) / 8; c += np.interp(r, H["r"], H["Pg"], right=0) / 8
            a *= H["Mc"] / (a.sum() * dv); b *= H["Mg"] / (b.sum() * dv); w = r < best; best = np.where(w, r, best); Kn = np.where(w, H["K"], Kn); rc += a; S += a * H["K"]; rg += b; Pg += c
            for i in range(3): mc[i] += a * v0[i]; m_g[i] += b * v0[i]
            if cold == "bodies":
                cm = np.cumsum(H["rho"] * H["vol"]); ra = np.interp(rng.random(npart) * cm[-1], cm, H["r"]); hv = np.interp(ra, H["r"], H["h"]); sp = np.sqrt(2 * hv * (rng.beta(1.5, H["n"] - .5, npart) if H["n"] > .5 else 1)); e = rng.normal(size=(2, npart, 3)); e /= np.linalg.norm(e, axis=2)[:, :, None]; px.append(e[0] * ra[:, None] + np.array(x0)); pv.append(e[1] * sp[:, None] + np.array(v0)); pm.append(np.full(npart, H["Mc"] / npart))
        n = halos[0][0]["n"]; f3 = lambda *a: np.concatenate([np.asarray(q).reshape(-1) for q in a]).astype(np.float32); s.fl = []; s.W = np.empty(6 * N, np.float32)
        if cold == "clock": rf = 1e-6 * rc.max(); r1 = np.maximum(rc, rf); K = np.where(rc > 0, S / np.maximum(rc, 1e-30), Kn); s.fl.append([f3(r1, mc, r1 * K), 1, 1 + 1. / n, rf, 1e-10 * (Kn.max() * rc.max() ** (1 + 1. / n))])
        rf = 1e-6 * rg.max(); pf = 1e-9 * Pg.max(); r1 = np.maximum(rg, rf); s.fl.append([f3(r1, m_g, np.maximum(Pg, pf) * 1.5 + .5 * (m_g ** 2).sum(0) / r1), 0, 5 / 3., rf, pf])
        s.x = np.array([h[1] for h in halos], float); s.v = np.array([h[2] for h in halos], float); s.mg = np.full(len(halos), mg); s.px, s.pv, s.pm = (np.concatenate(px), np.concatenate(pv), np.concatenate(pm)) if px else (None,) * 3; s.gr = Gravity(s.sh, dx, G); s.g = np.empty(3 * N, np.float32); s.t = 0.; s.n = 0; s.force(); s.M0, s.p0 = s.totals()
    def cold_rho(s):
        if s.cold == "clock": return s.fl[0][0][:s.N].copy()
        r = np.zeros(s.N, np.float32); _L.deposit(n_(len(s.px)), P(s.px), P(s.pm), *s.sh, d_(s.dx), P(r)); return r
    def at(s, x): o = np.empty_like(x); _L.readg(n_(len(x)), P(x), *s.sh, d_(s.dx), P(s.g), P(o)); return o
    def force(s):
        s.rc = s.cold_rho(); rho = s.rc + s.fl[-1][0][:s.N]
        if s.mg[0] > 0: _L.deposit(n_(len(s.x)), P(s.x), P(s.mg), *s.sh, d_(s.dx), P(rho))
        s.tot = rho; s.gr.acc(rho, s.g); s.a = s.at(s.x); s.pa = s.at(s.px) if s.px is not None else None
    def step(s, cfl=.55, dtmax=.01):
        sp = max(_L.speed(n_(s.N), P(U), m, f_(g), f_(rf), f_(pf)) for U, m, g, rf, pf in s.fl); dt = min(cfl * 1.7 * s.dx / sp, dtmax); h = .5 * dt
        if s.px is not None: dt = min(dt, .5 * s.dx / np.abs(s.pv).max()); h = .5 * dt
        for U, m, g, rf, pf in s.fl: _L.kick(n_(s.N), P(U), P(s.g), m, f_(rf), f_(h))
        s.v += s.a * h; s.x += s.v * dt
        if s.px is not None: s.pv += s.pa * h; s.px += s.pv * dt
        for U, m, g, rf, pf in s.fl: _L.step(*s.sh, P(U), m, f_(g), f_(rf), f_(pf), f_(dt / s.dx), P(s.W))
        s.force()
        for U, m, g, rf, pf in s.fl: _L.kick(n_(s.N), P(U), P(s.g), m, f_(rf), f_(h))
        s.v += s.a * h
        if s.px is not None: s.pv += s.pa * h
        s.t += dt; s.n += 1; return dt
    def totals(s):
        dv = s.dx ** 3; m = (s.rc.sum(dtype=float) + s.fl[-1][0][:s.N].sum(dtype=float)) * dv; p = (s.mg[:, None] * s.v).sum(0) + sum(U[s.N:4 * s.N].reshape(3, -1).sum(1, dtype=float) * dv for U, *_ in s.fl) + ((s.pm[:, None] * s.pv).sum(0) if s.px is not None else 0); return m, p
def peaks(m, dx):
    m = np.ascontiguousarray(m, float); o = np.empty((4000, 4)); k = _L.peaks(P(m), *m.shape, P(o), 4000); o = o[:k]; o = o[(o[:, 0] > 0) & (o[:, 1] > 0) & (o[:, 0] < m.shape[0] - 1) & (o[:, 1] < m.shape[1] - 1) & (o[:, 2] > .02 * m.max())]; r = []
    for i, j, h, w in o:
        i, j = int(i), int(j); q = []
        for a, b in ((m[i - 1, j], m[i + 1, j]), (m[i, j - 1], m[i, j + 1])): c = a - 2 * h + b; q.append(.5 * (a - b) / c if c < 0 else 0.)
        r.append(((i + q[0] + .5 - m.shape[0] / 2) * dx, (j + q[1] + .5 - m.shape[1] / 2) * dx, h, w / h))
    return np.array(r).reshape(-1, 4)
def look(s, straight=False):
    """for both halves: gas lag, and for each smoothing the lens peak's place on the line to the gas; first with peaks that stand out by a tenth, then with every maximum"""
    sh, dx = s.sh, s.dx; tot = s.tot.reshape(sh).sum(2, dtype=float) * dx; g = s.fl[-1][0][:s.N].reshape(sh).astype(float); X = peaks(gaussian_filter((g * g).sum(2) * dx, .03 / dx, mode="constant"), dx); L = [peaks(gaussian_filter(tot, q / dx, mode="constant"), dx) for q in SMO]; out = []
    for y in s.x[:, :2]:
        row = []
        for cut in (.1, 0.):
            Q = X[X[:, 3] >= cut]; q = Q[np.argmin(np.hypot(*(Q[:, :2] - y).T)), :2]; w = q - y; sm = np.hypot(*w); row.append(sm)
            for l in L: l = l[l[:, 3] >= cut]; z = l[np.argmin(np.hypot(*(l[:, :2] - y).T)), :2] - y; row.append(float(np.hypot(*z)) if straight else float(z @ w / max(sm, 1e-9)))
        out.append(row)
    return out
def scene(n, R, b, vf, ML, cold="clock", mg=.03, dx=None, fgas=.17, G=G0, stop=2.1, npart=300000):
    """start: centres 2 max(R, 1) Mpc apart along the line of flight"""
    dx = dx or min(.04, R / 10 if n <= 1 else R / 20); A, B = [halo_lens(n, R, M, c, fgas=fgas, G=G) for M, c in zip(ML, (.15, .10))]; MA, MB = A["Mc"] + A["Mg"], B["Mc"] + B["Mg"]; M = MA + MB; e = max(R, 1.); D = 2 * e; v0 = vf * math.sqrt(2 * G * M / math.hypot(D, b)); ha = (A, (-D * MB / M, -b * MB / M, 0.), (v0 * MB / M, 0., 0.)); hb = (B, (D * MA / M, b * MA / M, 0.), (-v0 * MA / M, 0., 0.)); half = max(D * MA / M, D * MB / M) + e + .3
    return Sim([ha, hb], (2 * half, 2 * (e + b * max(MA, MB) / M + .3), 2 * (e + .3)), dx, cold, G, mg, npart), v0
def run(n, R, b, vf, ML, cold="clock", tmax=6., nmax=8000, **k):
    """one look for every 25 kpc of change in the galaxies' distance, from the first closest approach to the third (or until they are 2.1 Mpc apart)"""
    s, v0 = scene(n, R, b, vf, ML, cold, **k); d = lambda: float(np.linalg.norm(s.x[1] - s.x[0])); fr = []; last = d(); prev = last; mt = 0; go = -1; vp = 0; seen = None; tp = None; ext = []     # go: -1 coming in, +1 moving apart, -2 falling back, ...
    while s.t < tmax and s.n < nmax:
        s.step(); q = d()
        if go < 0 and q > prev + 1e-6: mt += 1; go = 1; vp = float(np.linalg.norm(s.v[1] - s.v[0])); tp = tp or s.t; ext.append([s.t, prev]); seen = None
        elif go > 0 and q < prev - 1e-6: go = -2; ext.append([s.t, prev]); seen = None
        prev = q
        if mt >= 1 and (seen is None or abs(q - seen) >= DS): w = s.x[1] - s.x[0]; fr.append([s.t - tp, q, float(w @ (s.v[1] - s.v[0]) / q), mt, go] + sum(look(s), []) + [s.totals()[0] / s.M0]); seen = q
        if mt >= 3 or q > k.get("stop", 2.1) and mt: break
    m, p = s.totals(); return dict(n=n, R=R, b=b, vf=vf, ML=list(ML), cold=cold, mg=k.get("mg", .03), fgas=k.get("fgas", .17), dx=s.dx, v0=v0, near=ext[0][1] if ext else None, vpass=vp, ext=ext, steps=s.n, t=s.t, mass=m / s.M0, mom=float(np.abs(p - s.p0).max() / (s.M0 * v0 / 4)), frames=fr)
