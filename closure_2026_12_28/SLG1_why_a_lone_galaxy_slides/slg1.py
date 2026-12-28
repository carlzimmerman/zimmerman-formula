"""SLG1 (FROZEN_CRITERIA.md a56c0dbb31): why does a lone galaxy slide out of its halo? The meetings are GIC1's own, the pull is that of smooth shells round the stars' middle, so that no two charges pull each other singly.
python3 -W ignore -B slg1.py run SET PUSH N SIGN [name=value ...] | grade.   Units kpc, km/s, Msun; T in billion years. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, time, ctypes, subprocess; sys.dont_write_bytecode = True
ME = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(ME)); sys.path.insert(0, ROOT + "/closure_2026_12_27/GIC1_galaxies_in_clusters_all_rules")
import numpy as np; from concurrent.futures import ThreadPoolExecutor; from scipy.spatial import cKDTree; from scipy.linalg import solve_banded
import gic1 as g1; from gic1 import C, L3, A0, G
BOX = ROOT + "/_external_data/slg1"; LIB = BOX + "/slg1.so"; NT = int(os.environ.get("NT", 3)); D0, ETA = C.D0, C.ETA
if not os.path.exists(LIB) or os.path.getmtime(LIB) < os.path.getmtime(ME + "/slg1.c"): os.makedirs(BOX, exist_ok=True); subprocess.check_call(["cc", "-O3", "-ffast-math", "-mcpu=native", "-shared", "-o", LIB + ".%d" % os.getpid(), ME + "/slg1.c"]); os.replace(LIB + ".%d" % os.getpid(), LIB)
_ = ctypes.CDLL(LIB); P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p); I_, D_, N_ = ctypes.c_int, ctypes.c_double, ctypes.c_long; EX = ThreadPoolExecutor(NT); SETS = dict(canonical=("canonical", 0.), alt5=("alt", .2), alt4=("alt", 0.))
END = "SLG1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
Epush = lambda D: L3.push(D, D0, ETA)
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
def move(set_, x, v, m, NS, push="S", T=5., dt=.0005, seed=1, L=4, meets=True, mean=True, line=1 / 6, Ms=1e11, log=None, extra=0., nfw=False, wide=0.):
    """GIC1's leapfrog and meetings for a galaxy alone. at: the stars' middle against the middle of all mass"""
    f, lam = SETS[set_]; a0 = A0[f]; n = len(m); calm = np.arange(n) >= NS; S = Shells(L); law = g1.Rules(foot=f, lam=lam, hold=True, seed=seed); law.born(n); law.kind[calm] = 1; law.up(); law.kx = g1.KV / L3.TU; x, v = x.copy(), v.copy(); V2 = line ** 2 * math.sqrt(G * a0 * Ms); hp = np.zeros(n); net = [0., 0.]; EV = int(round(.004 / dt))
    def mid(): c = np.median(x[:NS], 0); z = ((x[:NS] - c) ** 2).sum(1) < 100; return x[:NS][z].mean(0), v[:NS][z].mean(0)
    def acc():
        c = mid()[0]; a, h, p = S.pull(x - c, m, calm, a0, "0" if nfw else push); net[:] = [float(np.linalg.norm(h.mean(0)) / max(p.mean(), 1e-30)), 0.]; a[calm] += h - (h.mean(0) if mean else 0.); hp[calm] = p
        if extra: a[:NS] += extra * (c - (m[:, None] * x).sum(0) / m.sum())
        return a
    def depth(c): k = np.flatnonzero(calm); r = np.sqrt(((x - c) ** 2).sum(1)); o = np.sort(r[k]); q = np.geomspace(.3, 2000, 600); p = a0 * Epush(G * m[-1] * np.searchsorted(o, q) / q ** 2 / a0); Y = np.r_[np.cumsum((.5 * (p[1:] + p[:-1]) * np.diff(q))[::-1])[::-1], 0.]; y = np.interp(r, q, Y); y[~calm] = 0.; return y
    def meet():
        c, u = mid(); k = np.flatnonzero(calm); law.rest[:] = False; law.rest[k] = (((v[k] - u) ** 2).sum(1) < V2) & (hp[k] > 0)
        if lam: law.y = depth(c)
        tr = cKDTree(x[k], balanced_tree=False, compact_nodes=False); d, nb = tr.query(x[k], 17, workers=NT); d = d[:, -1]; many = np.full(len(k), 16.); z = d < C.EPS
        if z.any(): many[z] = tr.query_ball_point(x[k[z]], C.EPS, return_length=True, workers=NT) - 1.
        law.meet(x, v, calm, m, k, many * m[-1] / (4 / 3 * math.pi * np.maximum(d, C.EPS) ** 3), k[nb[:, 1:]], EV * dt, None)
    def book():
        c, u = mid(); M = (m[:, None] * x).sum(0) / m.sum(); r = np.sqrt(((x - c) ** 2).sum(1)); K = .5 * float((m * (v * v).sum(1)).sum()); cc, f_ = S.phi; return dict(at=(c - M).tolist(), com=M.tolist(), rest=float(law.rest[calm].mean()), stars=float(m[:NS][r[:NS] < 4 / 3 * 5].sum()), calm=[float(m[-1] * (r[calm] < q).sum()) for q in (6.667, 10., 30., 100., 300.)], net=net[0], kin=K, pot=.5 * G * float((cc * f_).sum()), push=S.W)
    a = acc(); h = dt / L3.TU; out = []; K = int(round(T / dt)); t0 = time.time(); B = int(round(.1 / dt))
    for k in range(K + 1):
        if k % B == 0:
            out.append(dict(t=k * dt, **book()))
            if log and k % (B * 10) == 0: print("   %s %.1f Gyr, %.0f s" % (log, k * dt, time.time() - t0), flush=True)
        if k < K:
            v += .5 * h * a; x += h * v; a = acc(); v += .5 * h * a
            if meets and (k + 1) % EV == 0: meet()
    return out, dict(soft=float(law.n["soft"]), broke=float(law.n["broke"]), limit=float(law.n["limit"]))
def start(set_, N, seed=1, off=(1., 0., 0.), gal="1e11", nfw=False, mirror=True):
    """GIC1's galaxy; every point has its mirror image; then the stars alone are moved by off, and all is moved so that the middle of all mass stays"""
    f = SETS[set_][0]; Ms, Re = g1.GAL[gal]; old = C.NS, C.NC; C.NS, C.NC = NS, _n = max(8000, N // 10), N; x, v, m, i = C.build(f, Ms, Re, seed=seed, nfw=nfw); C.NS, C.NC = old
    if mirror:
        for a, b in ((0, NS), (NS, NS + N)): h = (b - a) // 2; x[a + h:b] = -x[a:a + h]; v[a + h:b] = -v[a:a + h]
    x[:NS] += off; x -= (m[:, None] * x).sum(0) / m.sum(); v -= (m[:, None] * v).sum(0) / m.sum(); return x, v, m, NS
def one(set_, push, N, sign, seed=1, tag="", off=1., gal="1e11", **k):
    p = "%s/%s_%s_%d_%+d_s%d%s.json" % (BOX, set_, push, N, sign, seed, tag)
    if os.path.exists(p): return json.load(open(p))
    t = time.time(); x, v, m, NS = start(set_, N, seed, (sign * off, 0., 0.), gal); o, c = move(set_, x, v, m, NS, push=push, seed=seed, log=os.path.basename(p)[:-5], Ms=g1.GAL[gal][0], **k); z = dict(set=set_, push=push, N=N, sign=sign, seed=seed, tag=tag, out=o, count=c, sec=time.time() - t); json.dump(z, open(p + ".part", "w")); os.replace(p + ".part", p); return z
if __name__ == "__main__" and sys.argv[1] == "run":
    k = {a.split("=")[0]: eval(a.split("=")[1], {}) for a in sys.argv[6:]}; one(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), **k)
