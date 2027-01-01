"""lbl2b.py : bodies, driver and reading for the C core lbl2b.c.
usage:  python3 lbl2b.py NAME M FRACTION SEED [key=value ...]
keys:   nogo=1  tend=4.0  h=0.5  dt=0.5  nt=4  nc=4000  ns=2000  hsign=1
        departures and other readings (see set_readings in lbl2b.c): seq=1  opn=1  middle=1  near=1
writes NAME.txt (one line every 20 million years) and NAME.npz (states) to the data folder.
information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED"""
import os, sys, time
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
import ctypes as ct
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get("LBL2B_DATA", os.path.join(HERE, "..", "..", "_external_data", "lbl2b"))
G, A0, D0, EPS, BW, GYR = 4.30197e-6, 3490.54, 0.0740741, 0.003, 0.0752, 1.022712
E1 = D0 / (1 - D0)
D1 = D0 + EPS * E1
g1 = E1 - D1

# ---------------------------------------------------------------- the law
def law_E(g):
    """whole pull over a0 for ordinary pull g (over a0) inside the edge: E - D = g, D = E/(1+E) + eps E"""
    g = np.asarray(g, float)
    q = EPS + g
    return (q + np.sqrt(q * q + 4 * (1 - EPS) * g)) / (2 * (1 - EPS))
def law_D(g):
    return law_E(g) - g
def edge(M):
    return np.sqrt(G * M / (A0 * g1))
def half_mass_radius(M):
    return 2.0 if M < 3e9 else 4.0 if M < 3e10 else 8.0

# ---------------------------------------------------------------- one galaxy at rest
class Galaxy:
    def __init__(s, M, rh=None):
        s.M, s.R = M, edge(M)
        rh = rh or half_mass_radius(M)
        s.rh = rh
        s.a = s.R * rh * (np.sqrt(2) - 1) / (s.R - np.sqrt(2) * rh)
        s.cut = (s.R / (s.R + s.a)) ** 2
        s.r = np.geomspace(1e-4, 1, 6001) * s.R
        s.ms = s.Mstar(s.r)
        s.mc = s.Mcold(s.r)
        s.Mc = D1 * A0 * s.R ** 2 / G
    def Mstar(s, r):
        r = np.minimum(r, s.R)
        return s.M * (r / (r + s.a)) ** 2 / s.cut
    def Mcold(s, r):
        r = np.minimum(r, s.R)
        return law_D(G * s.Mstar(r) / r ** 2 / A0) * A0 * r ** 2 / G
    def eddington(s):
        """f(e) of the stars in the whole pull; the density is carried on past the cut for the formula only"""
        r = np.geomspace(1e-4 * s.a, 3e4 * s.R, 20001)
        m = s.Mstar(r) + s.Mcold(r)
        dpsi = -G * m / r ** 2
        psi = np.zeros_like(r)
        seg = 0.5 * (G * m[1:] / r[1:] + G * m[:-1] / r[:-1]) * np.diff(np.log(r))
        psi[:-1] = np.cumsum(seg[::-1])[::-1]
        psi += G * m[-1] / r[-1]
        rho = s.M / s.cut * s.a / (2 * np.pi * r * (r + s.a) ** 3)
        drho = rho * (-1 / r - 3 / (r + s.a))
        d1 = drho / dpsi
        d2 = np.gradient(d1, r) / dpsi
        o = np.argsort(psi)
        P, D2 = psi[o], d2[o]
        e = np.geomspace(P[0] * 1.01, P[-1] * 0.99999, 1500)
        t = (np.arange(400) + 0.5) / 400
        f = np.empty_like(e)
        for i, ee in enumerate(e):
            x = np.sqrt(ee) * np.sin(0.5 * np.pi * t)          # psi = e - x^2
            w = np.sqrt(ee) * np.cos(0.5 * np.pi * t) * 0.5 * np.pi / 400
            f[i] = 2 * np.sum(w * np.interp(ee - x * x, P, D2))
        f = np.maximum(f, 0) / (np.sqrt(8) * np.pi ** 2)
        s._r, s._psi, s._e, s._f = r, psi, e, f
        return e, f
    def draw(s, nc, ns, rng):
        """nc cold bits at rest on the law, ns star bits with isotropic speeds"""
        def angles(n):
            i = np.arange(n)
            o = rng.random(2)
            c = 2 * np.mod(i * 0.7548776662466927 + o[0], 1) - 1
            p = 2 * np.pi * np.mod(i * 0.5698402909980532 + o[1], 1)
            q = np.sqrt(1 - c * c)
            return np.c_[q * np.cos(p), q * np.sin(p), c]
        uc = (np.arange(nc) + 0.5) / nc
        rc = np.exp(np.interp(uc * s.mc[-1], s.mc, np.log(s.r)))
        xc = rc[:, None] * angles(nc)
        us = (np.arange(ns) + 0.5) / ns
        q = np.sqrt(us * s.cut)
        rs = s.a * q / (1 - q)
        xs = rs[:, None] * angles(ns)
        s.eddington()
        psi = np.interp(rs, s._r, s._psi)
        v = np.empty(ns)
        for i in range(ns):
            vg = np.linspace(0, np.sqrt(2 * psi[i]), 1001)
            p = vg ** 2 * np.interp(psi[i] - 0.5 * vg ** 2, s._e, s._f, left=0)
            c = np.r_[0, np.cumsum(0.5 * (p[1:] + p[:-1]))]
            v[i] = np.interp(rng.random() * c[-1], c, vg)
        d = rng.normal(size=(ns, 3))
        vs = v[:, None] * d / np.linalg.norm(d, axis=1)[:, None]
        vs -= vs.mean(0)
        return xc, xs, vs

def pair(M, frac, nc, ns, seed):
    """two galaxies, edges touching, closing like two point masses from far away; galaxy 1 is the larger"""
    rng = np.random.default_rng(seed)
    if frac == 0:
        ga = [Galaxy(M)]
    else:
        ga = [Galaxy((1 - frac) * M), Galaxy(frac * M)]
    Mc = sum(g.Mc for g in ga)
    X, V, m, lab, org = [], [], [], [], []
    tot = [g.M + g.Mc for g in ga]
    info = {"edges": [g.R for g in ga], "a": [g.a for g in ga], "Mcold": Mc}
    if len(ga) == 2:
        d = ga[0].R + ga[1].R
        vr = np.sqrt(2 * G * sum(tot) / d)
        z = [-tot[1] / sum(tot) * d, tot[0] / sum(tot) * d]
        vz = [tot[1] / sum(tot) * vr, -tot[0] / sum(tot) * vr]
        info.update(distance=d, closing=vr)
    else:
        z, vz = [0.0], [0.0]
    for k, g in enumerate(ga):
        a = int(round(nc * g.Mc / Mc)); b = int(round(ns * g.M / M))
        xc, xs, vs = g.draw(a, b, rng)
        off, vo = np.array([0, 0, z[k]]), np.array([0, 0, vz[k]])
        X += [xs + off, xc + off]; V += [vs + vo, np.zeros((a, 3)) + vo]
        m += [np.full(b, M / ns), np.full(a, Mc / nc)]
        lab += [np.zeros(b, int), np.full(a, k + 1)]
        org += [np.full(b, k + 1), np.full(a, k + 1)]
    info["z"] = z
    return np.vstack(X), np.vstack(V), np.concatenate(m), np.concatenate(lab).astype(np.int32), np.concatenate(org), info

# ---------------------------------------------------------------- the C core
class Core:
    def __init__(s, h, Rf, Ract, Zf, Zact, q1=1.03, dmax=1.5, far=4000.0):
        L = s.L = ct.CDLL(os.path.join(DATA, "liblbl2b.dylib"))
        D = ct.c_double
        L.setup.argtypes = [D] * 8
        L.touches.argtypes = [D]; L.advance.argtypes = [ct.c_int, D, ct.c_int]
        L.seed_rng.argtypes = [ct.c_uint64]; L.set_rules.argtypes = [ct.c_int, ct.c_int]; L.set_readings.argtypes = [ct.c_int] * 4
        for f in ("law_E", "law_U", "law_S", "law_dS"):
            getattr(L, f).argtypes = [D]; getattr(L, f).restype = D
        L.box_offset.restype = D
        L.setup(h, Rf, Ract, Zf, Zact, q1, dmax, far)
        o = np.zeros(10); L.grid_info(s.p(o)); s.grid = o
    @staticmethod
    def p(a):
        return a.ctypes.data_as(ct.c_void_p)
    def load(s, x, v, m, lab):
        x = np.ascontiguousarray(x, float); v = np.ascontiguousarray(v, float); m = np.ascontiguousarray(m, float); lab = np.ascontiguousarray(lab, np.int32)
        s.n = len(m); s.m = m.copy()
        s.L.load(s.n, s.p(x), s.p(v), s.p(m), s.p(lab))
    def state(s):
        x, v, a, l = np.zeros((s.n, 3)), np.zeros((s.n, 3)), np.zeros((s.n, 3)), np.zeros(s.n, np.int32)
        s.L.store(s.p(x), s.p(v), s.p(a), s.p(l))
        return x, v, a, l
    def energies(s):
        o = np.zeros(9); s.L.energies(s.p(o)); return o
    def at(s, x, field):
        x = np.ascontiguousarray(np.atleast_2d(x), float)
        v, a, b = np.zeros(len(x)), np.zeros(len(x)), np.zeros(len(x))
        s.L.eval_at(len(x), s.p(x), field, s.p(v), s.p(a), s.p(b))
        return v, a, b
    def frame(s, x, k, skip=-1):
        u = np.zeros(3); x = np.ascontiguousarray(x, float); s.L.frame(s.p(x), k, skip, s.p(u)); return u
    def counts(s):
        o = np.zeros(24); s.L.get_counts(s.p(o)); return o
    def mids(s):
        o = np.zeros(2); s.L.get_mid(s.p(o)); return o

def star_middle(x, least=100):
    c = np.median(x, 0); r = 50.0
    while True:
        k = np.linalg.norm(x - c, axis=1) < r
        if k.sum() < least:
            return c
        c = x[k].mean(0); r *= 0.9

def reading(x, m, lab, radii):
    st = lab == 0
    c = star_middle(x[st])
    r = np.linalg.norm(x - c, axis=1)
    ma = np.array([m[r < q].sum() for q in radii]); ms = np.array([m[st & (r < q)].sum() for q in radii])
    whole = G * ma / radii ** 2 / A0; law = law_E(G * ms / radii ** 2 / A0)
    return np.log10(whole / law), c, ma, ms

def run(name, M, frac, seed, nogo=0, tend=4.0, h=0.5, dt=0.5, nt=4, nc=4000, ns=2000, hsign=1, q1=1.03, dmax=1.5, rf=8.0, every=0.02, keep=0.1, quiet=0, seq=0, opn=0, middle=0, near=0):
    os.makedirs(DATA, exist_ok=True)
    X, V, m, lab, org, info = pair(M, frac, nc, ns, seed)
    Re = edge(M)
    zr = [abs(z) + 1.5 * e for z, e in zip(info["z"], info["edges"])]
    zf = max(abs(z) for z in info["z"]) + 10 if frac else 20.0
    S = Core(h, rf, 1.5 * Re + 3, zf, max(max(zr), 1.5 * Re) + 5, q1, dmax)
    S.L.set_rules(nogo, hsign); S.L.set_readings(seq, opn, middle, near); S.L.seed_rng(1000 + seed)
    S.load(X, V, m, lab); S.L.reset_counts(); S.L.forces()
    dtk = dt * 1e-3 * GYR
    per = int(round(every / (dt * 1e-3)))
    assert per % nt == 0
    nsnap = int(round(tend / every)); kk = int(round(keep / every))
    radii = np.geomspace(2, Re / 2, 10)
    out = open(os.path.join(DATA, name + ".txt"), "w")
    def say(*a):
        t = " ".join(str(q) for q in a)
        out.write(t + "\n"); out.flush()
        if not quiet: print(t, flush=True)
    say("# LBL2B", name, "M", M, "frac", frac, "seed", seed, "nogo", nogo, "h", h, "dt", dt, "nt", nt, "nc", nc, "ns", ns, "hsign", hsign, "q1", q1, "dmax", dmax, "seq", seq, "open", opn, "middle", middle, "near", near)
    say("# edges", np.round(info["edges"], 3), "scale", np.round(info["a"], 3), "start z", np.round(info["z"], 3), "distance", round(info.get("distance", 0), 3), "closing km/s", round(info.get("closing", 0), 2), "cold mass", "%.5g" % info["Mcold"], "cold bit", "%.4g" % (info["Mcold"] / nc))
    say("# grid: cells R %d z %d, active %d %d, to R %.1f z %.1f, far %.0f %.0f, offset %.4g" % tuple(S.grid[:9]))
    say("# radii", " ".join("%.3f" % r for r in radii))
    say("# columns: t[Gyr] motion gravity F1 F2 heat(letter) heat(exact) stray(letter) stray(exact) stray/gravity  n1 n2 broken  pz/(M v)  z1 z2 (mean of the stars of galaxy 1, 2)  rimD/D0  blocked done over12 over21 letgo  miss at ten radii")
    e0 = S.energies(); b0 = abs(e0[:4].sum()); w0 = abs(e0[1]); pv = m.sum() * max(info.get("closing", 0), 50.0)
    T0 = time.time(); keepx, keepv, keepl, keept = [], [], [], []; rows = []
    for k in range(nsnap + 1):
        if k: S.L.advance(per, dtk, nt)
        x, v, a, l = S.state(); e = S.energies(); c = S.counts()
        E = e[:4].sum(); st = (E + c[22] - e0[:4].sum()) / b0; sx = (E + c[23] - e0[:4].sum()) / b0
        miss, mid, ma, ms = reading(x, m, l, radii)
        z = [x[(org == q) & (lab == 0), 2].mean() if (org == q).any() else 0 for q in (1, 2)]
        n = [(l == q).sum() for q in (1, 2, 3)]
        row = [k * every, *e[:4], c[22], c[23], st, sx, st * b0 / w0, *n, (m * v[:, 2]).sum() / pv, *z, e[8] / D0, c[5], c[6], c[7], c[8], c[10], *miss]
        rows.append(row)
        say("%.3f %.5e %.5e %.5e %.5e %.5e %.5e %.5f %.5f %.5f %d %d %d %.2e %.2f %.2f %.3f %d %d %d %d %d " % tuple(row[:22]) + " ".join("%.4f" % q for q in miss))
        if k % kk == 0 or k == nsnap: keepx.append(x.astype(np.float32)); keepv.append(v.astype(np.float32)); keepl.append(l.astype(np.int8)); keept.append(k * every)
    c = S.counts()
    say("# counts", " ".join("%.6g" % q for q in c), "minutes %.2f" % ((time.time() - T0) / 60))
    out.close()
    np.savez_compressed(os.path.join(DATA, name + ".npz"), x=np.array(keepx), v=np.array(keepv), lab=np.array(keepl), t=np.array(keept), m=m, org=org, rows=np.array(rows), radii=radii, b0=b0, w0=w0, counts=c)
    return np.array(rows), radii, S

if __name__ == "__main__":
    name, M, frac, seed = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
    kw = {}
    for a in sys.argv[5:]:
        k, v = a.split("=")
        kw[k] = int(v) if k in ("nogo", "nt", "nc", "ns", "hsign", "quiet", "seq", "opn", "middle", "near") else float(v)
    run(name, M, frac, seed, **kw)
