#!/usr/bin/env python3
"""PKW2: particle-mesh run, cold + ordinary matter (BLW2's code), with the peaked law's pull summed window by window. Information only.
mesh.py control [MUTATE]            -> mesh_control[_MUTATE].out (MUTATE: exit 1)
mesh.py run BOX NG AEND FOOTING LAW [tag=..] [dlr=..] [ns=..] [seed=..] [amp=..]  -> one file in runs/ ; LAW = none, m3, m4, m3J1, m3J2, m4J1, m4J2"""
from law import *
import ctypes, subprocess, tempfile, json, time
import scipy.fft as sf
def lib():
    so = os.path.join(tempfile.gettempdir(), "pkw2_pm.so"); src = os.path.join(HERE, "pm.c")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src): t = so + str(os.getpid()); subprocess.check_call(["cc", "-O3", "-ffast-math", "-shared", "-fPIC", "-o", t, src, "-lm"]); os.replace(t, so)
    return ctypes.CDLL(so)
L_ = lib(); L_.peak.restype = L_.peakJ.restype = ctypes.c_double; fp = lambda a: a.ctypes.data_as(ctypes.POINTER(ctypes.c_float)); dp = lambda a: a.ctypes.data_as(ctypes.POINTER(ctypes.c_double)); I6, F_, D_ = ctypes.c_int64, ctypes.c_float, ctypes.c_double
CU = 3 * Ob * H0 ** 2 * MPC / (8 * math.pi)            # u = CU Delta sigma / (a^2 a0), sigma comoving Mpc
SC = 2 / 3 if MUT else 1.                              # factor on e
FC = (1 - fb) / fb                                     # cold mean over ordinary mean
class Mesh:
    """n cells on each of d axes (d = 1 sheets, 2 threads, 3)"""
    def __init__(s, n, box, dlr=.2, d=3, smax=None):
        s.n, s.box, s.cell, s.dlr, s.d = n, box, box / n, dlr, d; k = 2 * math.pi / box * np.fft.fftfreq(n, 1 / n).astype(np.float32); kz = np.abs(k[:n // 2 + 1]).copy(); kz_ = 2 * math.pi / box * np.arange(n // 2 + 1); ax = [k] * (d - 1) + [kz]
        s.kd = [((8 * np.sin(q * s.cell) - np.sin(2 * q * s.cell)) / (6 * s.cell)).astype(np.float32) for q in [k] * (d - 1) + [kz_]]
        def total(f):
            o = 0
            for i, q in enumerate(ax): sh = [1] * d; sh[i] = -1; o = o + f(q).reshape(sh)
            return o.astype(np.float32)
        s.k2 = total(lambda q: q ** 2); s.k2.flat[0] = 1; s.kk = np.sqrt(s.k2); s.kh = total(lambda q: (2 - 2 * np.cos(q * s.cell)) / s.cell ** 2)      # windows spread by the 7-point heat flow: never negative, c <= 1
        smax = smax or box / 3; s.sig = s.cell * .7 * np.exp(dlr * np.arange(int(math.log(smax / (s.cell * .7)) / dlr) + 1)); s.lev = {}
    def fft(s, g): return sf.rfftn(g, workers=1)
    def ifft(s, g, n=None): return sf.irfftn(g, s=(n or s.n,) * s.d, workers=1).astype(np.float32)
    def level(s, sg):
        """coarser mesh for wide windows: at least 1.7 of its cells in sigma. Returns f, n, index of the kept modes"""
        f = 1
        while sg / (2 * f * s.cell) >= 1.7 and s.n // (2 * f) >= 16 and s.n % (4 * f) == 0: f *= 2
        if f not in s.lev:
            m = s.n // f; i = np.r_[0:m // 2, s.n - m // 2:s.n] if f > 1 else np.arange(s.n); ix = np.ix_(*([i] * (s.d - 1) + [np.arange(m // 2 + 1)])); s.lev[f] = (m, ix, s.kh[ix])
        return (f,) + s.lev[f]
    def extra(s, db, a, a0, law, dc=None, mode=0, energy=False):
        """db, dc: transforms of density over its own mean (mean 1) of ordinary and cold matter. Returns the extra potentials (ordinary, cold), (Mpc H0)^2, times a like BLW2's; energy: only the energy sum, same units per cell"""
        m = int(law[1]) if law[0] == "m" else 3; J = law[2:]; T = TAB(m); out = np.zeros_like(db); oc = np.zeros_like(db) if J else None; U = 0; ns = len(s.sig); sc = D_(SC); tb = (D_(T.L0), D_(T.DL), T.NT, dp(T.S), dp(T.S1))
        for i, sg in enumerate(s.sig):
            f, nn, ix, kh = s.level(sg); fac = f ** -s.d; v = sg * sg; E = np.exp(-v * kh / 2) * fac; q3 = v / 3 * kh; B = db[ix] * E; b = s.ifft(B, nn); p = s.ifft(B * q3, nn); cu = D_(CU * sg / a ** 2 / a0); wt = (.5 if i in (0, ns - 1) else 1) * s.dlr * 2 * v + (v if i == 0 and mode == 1 else 0)
            if J:
                Q = dc[ix] * E * FC; K = s.ifft(Q if J == "J1" else Q * q3, nn); on = K > 0; U += wt * f ** s.d * L_.peakJ(fp(b), fp(p), fp(K), I6(b.size), cu, m, sc, *tb, D_(T.Y0), D_(T.DY), T.NY, dp(T.inv), D_(T.ymax)); K *= on
            else: U += wt * f ** s.d * L_.peak(fp(b), fp(p), I6(b.size), cu, m, mode, sc, *tb)
            if energy: continue
            E2_ = wt * E / fac ** 2; out[ix] += E2_ * (s.fft(b) + q3 * s.fft(p))
            if J: kq = s.fft(K); oc[ix] += E2_ * (kq if J == "J1" else kq * q3)
        A = -.75 * Ob / a
        if energy: return A * U
        for o in (out, oc):
            if o is not None: o *= A; o.flat[0] = 0
        return out, oc
    def grad(s, ph, d): shp = [1] * s.d; shp[d] = -1; g = ph * (1j * s.kd[d].reshape(shp)).astype(np.complex64); return s.ifft(g)
    def newton(s, dk, a): p = -1.5 * Om * dk / (a * s.k2); p.flat[0] = 0; return p.astype(np.complex64)
_T = {}
def TAB(m):
    if m not in _T: _T[m] = Tab(m)
    return _T[m]
def plin():
    kv = np.geomspace(1e-4, 3e2, 4000); q = kv / (Om * h * h); T = np.log(1 + 2.34 * q) / (2.34 * q) * (1 + 3.89 * q + (16.1 * q) ** 2 + (5.46 * q) ** 3 + (6.71 * q) ** 4) ** -.25; P = kv ** .965 * T * T; x = kv * 8 / h
    P *= .81 ** 2 / (np.sum(P * (3 * (np.sin(x) - x * np.cos(x)) / x ** 3) ** 2 * kv ** 3) / (2 * math.pi ** 2) * math.log(kv[1] / kv[0])); return kv, P
def growthD(a):
    r = lambda x, y: [y[1], 1.5 * Om * math.exp(-3 * x) / (E2(math.exp(x))) * y[0] - (2 - (4 * Or * math.exp(-4 * x) + 3 * Om * math.exp(-3 * x)) / (2 * E2(math.exp(x)))) * y[1]]
    s = solve_ivp(r, (-7, 0), [1, 1], t_eval=[math.log(a), 0], rtol=1e-8).y; return s[0, 0] / s[0, 1], s[1, 0] / s[0, 0]
BANDS = {"0.05": (0, .09), "0.2": (.16, .25), "1": (.8, 1.2), "3": (2.6, 3.4)}; ZOUT = (10, 6, 4.2, 3, 2.2, 2, 1, 0)
def run(box, ng, aend, f, law, dlr=.2, ns=24, seed=1, ai=1 / 50, amp=1., quiet=False, delta=None, hook=None, zouts=ZOUT):
    """delta: own starting field (contrast at ai) instead of a random one; hook(a, xb, xc): called at every step"""
    M = Mesh(ng, box, dlr); a0 = FOOT[f]; Dg, fg = growthD(ai)
    if delta is None:
        kv, Pk = plin(); rng = np.random.default_rng(seed); wn = M.fft(rng.standard_normal((ng,) * 3).astype(np.float32)); dk = wn * np.sqrt(np.interp(M.kk, kv, Pk) * ng ** 3 / box ** 3).astype(np.float32) * (Dg * amp)
    else: dk = M.fft(delta.astype(np.float32))
    dk[0, 0, 0] = 0; psi = [-M.grad(dk / -M.k2, d) for d in range(3)]      # delta = -div psi
    lat = np.stack(np.meshgrid(*[np.arange(ng, dtype=np.float32)] * 3, indexing="ij"), -1).reshape(-1, 3); ps = np.stack([p.ravel() for p in psi], -1); xb = (lat + ps / M.cell) % ng; xb = xb.astype(np.float32); xb[xb >= ng] -= ng; pb = (ps * fg * ai ** 2 * math.sqrt(E2(ai)) / M.cell).astype(np.float32); xc, pc = xb.copy(), pb.copy(); del lat, ps, psi, dk
    np_ = I6(ng ** 3); outs = [1 / (1 + z) for z in zouts if 1 / (1 + z) <= aend * 1.0001] or [aend]; las = [math.log(ai)]
    for o in outs: m = max(1, int(math.ceil((math.log(o) - las[-1]) * ns - 1e-6))); las += list(np.linspace(las[-1], math.log(o), m + 1)[1:])
    def dens(x): g = np.zeros((ng,) * 3, np.float32); L_.deposit(fp(x), np_, ng, F_(1.), fp(g)); return g
    res = {}
    def kick(a, dt, meas):
        gb, gc = dens(xb), dens(xc); kb, kc = M.fft(gb), M.fft(gc); km = fb * kb + (1 - fb) * kc; ph = M.newton(km, a); hz = dt / M.cell
        for d in range(3): g = M.grad(ph, d); L_.kick(fp(xb), np_, ng, fp(g), d, F_(-hz), fp(pb)); L_.kick(fp(xc), np_, ng, fp(g), d, F_(-hz), fp(pc))
        if law != "none":
            px, pcx = M.extra(kb, a, a0, law, kc)
            for d in range(3):
                g = M.grad(px, d); L_.kick(fp(xb), np_, ng, fp(g), d, F_(-hz), fp(pb))
                if pcx is not None: g = M.grad(pcx, d); L_.kick(fp(xc), np_, ng, fp(g), d, F_(-hz), fp(pc))
        if meas:
            r = {"dense": float(gb[gb > 100].sum() / gb.size), "dense1000": float(gb[gb > 1000].sum() / gb.size), "maxb": float(gb.max())}; mult = np.full(M.k2.shape, 2., np.float32); mult[..., 0] = 1; mult[..., -1] = 1; z = round(1 / a - 1, 2); tb = {4.2: .39, 3.0: .70, 2.2: .84}.get(z); fk = ck = None
            if tb:
                y = (np.maximum(M.ifft(kb * np.exp(-M.k2 * .1 ** 2 / 2)), 1e-3)) ** 1.6; lo, hi = 1e-5, 1e3
                for _ in range(60): A = math.sqrt(lo * hi); lo, hi = (A, hi) if np.exp(-A * y).mean() > tb else (lo, A)
                fk = M.fft((np.exp(-A * y) / tb).astype(np.float32)); r["A"] = A; ck = M.fft(np.minimum(gb, 100))
            for b, (k0, k1) in BANDS.items():
                s_ = (M.kk >= k0) & (M.kk < k1); s_[0, 0, 0] = False
                if s_.sum() < 2 or k1 > math.pi / M.cell * .8: continue
                p = lambda q: float((mult[s_] * np.abs(q[s_]) ** 2).sum()); r[b] = [p(km), p(kb)] + ([p(fk), p(ck)] if fk is not None else [])
            res[z] = r
    t0 = time.time()
    for i in range(len(las)):       # leapfrog, kicks centred
        a = math.exp(las[i]); lo = las[i] if i == 0 else .5 * (las[i - 1] + las[i]); hi = las[i] if i == len(las) - 1 else .5 * (las[i] + las[i + 1]); dt = lambda p_, q_: (q_ - p_) / math.sqrt(E2(math.exp(.5 * (p_ + q_)))) if q_ > p_ else 0.
        if hook is not None and hook(a, xb, xc): break
        kick(a, dt(lo, hi), any(abs(a / o - 1) < 1e-6 for o in outs))
        if i < len(las) - 1:
            am = math.exp(.5 * (las[i] + las[i + 1])); f_ = dt(las[i], las[i + 1]) / am ** 2; [L_.drift(fp(x), fp(p), I6(3 * ng ** 3), ng, F_(f_)) for x, p in ((xb, pb), (xc, pc))]
        if not quiet and i % 20 == 0: print(f"  step {i}/{len(las)} z {1/a-1:.2f} cpu {time.process_time():.0f}s wall {time.time()-t0:.0f}s", flush=True)
    return res
if __name__ == "__main__" and "control" in sys.argv:
    OUT, BAD = [], []
    def P(s=""): print(s, flush=True); OUT.append(str(s))
    def control(n, ok, m):
        P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
        if not ok: BAD.append(n)
    P(f"PKW2 mesh controls{' MUTATE (e times 2/3)' if MUT else ''}")
    syn = {3: (1717.3, 168.12, 13.623, .28879, .0027174), 4: (2180.6, 211.60, 16.164, .30587, .0029021)}
    for m in syn: w = max(abs(TAB(m).e(u)[0] / x - 1) for u, x in zip((1e-6, 1e-4, 1e-2, 1, 100), syn[m])); control(f"e_table_m{m}", w < 2e-3, f"e(u) against SYN19's printed values at five u: worst {w:.1e}; y = u(2e+e') rises up to u = {TAB(m).upk:.2f}: {TAB(m).mono}")
    n = 64; rng = np.random.default_rng(3); M = Mesh(n, 32., .1); g = rng.standard_normal((n,) * 3).astype(np.float32); k = M.fft(g) * np.exp(-M.k2 / 2); k[0, 0, 0] = 0; g = M.ifft(k); k = M.fft((1 + .3 * g / g.std()).astype(np.float32)); px, _ = M.extra(k, 1., 1., "m3", mode=1); pn = -1.5 * Ob * k / M.k2; o = []
    for a_, b_ in ((.35, .7), (.7, 1.2)): s_ = (M.kk > a_) & (M.kk < b_); s_[0, 0, 0] = False; o.append(float((px[s_] * pn[s_].conj()).real.sum() / (np.abs(pn[s_]) ** 2).sum()))
    control("newton_from_windows", all(abs(x - 1) < .03 for x in o), "e = 1, w = 1 gives the ordinary self-pull; ratio for k 0.35 to 0.7 and 0.7 to 1.2, cell 0.5 Mpc: " + ", ".join(f"{x:.3f}" for x in o))
    n = 128
    for f, a0 in FOOT.items():
        for law in ("m3", "m4"):
            M = Mesh(n, 8., .2); g = np.zeros((n,) * 3, np.float32); Mb = 1e12; g[0, 0, 0] = Mb * MS / (RHOB * (M.cell * MPC) ** 3); px, _ = M.extra(M.fft(g), 1., a0, law); acc = M.grad(px, 0)[:, 0, 0]; o = []
            for i in (4, 5, 6, 8, 10, 12): d = i * M.cell; y = G * Mb * MS / (d * MPC) ** 2; o.append(acc[i] * MPC * H0 ** 2 / ((nu(y / a0) - 1) * y))
            control(f"point_mass_{f}_{law}", all(abs(x - 1) < .08 for x in o[:4]), f"1e12 Msun in empty space, mesh pull over the law's extra at {4*M.cell:.2f}, {5*M.cell:.2f}, {6*M.cell:.2f}, {8*M.cell:.2f} Mpc (and 0.62, 0.75; its periodic images take part of the pull further out): " + ", ".join(f"{x:.3f}" for x in o))
    n = 32; M = Mesh(n, 8.); mk = lambda: np.exp(1.2 * (lambda q: q / q.std())(M.ifft(M.fft(rng.standard_normal((n,) * 3).astype(np.float32)) * np.exp(-M.k2 * .4 ** 2 / 2)))).astype(np.float32); B, K, hb, hk = mk(), mk(), mk() - 1, mk() - 1; B /= B.mean(); K = .5 * B + .5 * K / K.mean(); hb -= hb.mean(); hk -= hk.mean(); ep = 3e-3
    for law in ("m3", "m4", "m3J1", "m3J2", "m4J2"):
        U = lambda x, y: M.extra(M.fft((B + x * hb).astype(np.float32)), .3, 1.1312e-10, law, M.fft((K + y * hk).astype(np.float32)), energy=True); pb_, pc_ = M.extra(M.fft(B), .3, 1.1312e-10, law, M.fft(K)); o = [(U(ep, 0) - U(-ep, 0)) / (2 * ep) / float((M.ifft(pb_).astype(float) * hb).sum())]
        if pc_ is not None: o.append((U(0, ep) - U(0, -ep)) / (2 * ep) / (float((M.ifft(pc_).astype(float) * hk).sum()) * FC))
        control(f"pull_is_slope_of_energy_{law}", all(abs(x - 1) < .01 for x in o), "energy difference over the potential's work (ordinary; cold): " + ", ".join(f"{x:.4f}" for x in o))
    SC, keep = 0., SC; A = run(20., 32, 1 / 5.2, "canonical", "none", quiet=True); B_ = [run(20., 32, 1 / 5.2, "canonical", l, quiet=True) for l in ("m3", "m3J2")]; SC = keep; control("no_law", all(x[4.2] == A[4.2] for x in B_), "e = 0, m3 and J2: the standard run, bit for bit")
    for amp in (1e-2, 1e-4):
        A = run(100., 32, 1 / 5.2, "canonical", "none", amp=amp, quiet=True); B_ = run(100., 32, 1 / 5.2, "canonical", "m3", amp=amp, quiet=True); r = [math.sqrt(B_[4.2][b][1] / A[4.2][b][1]) - 1 for b in ("0.05", "0.2")]
        P(f"     waves {amp:g} of their real size, m = 3, ordinary matter at z 4.2, k 0.05 and 0.2, over standard - 1: {r[0]:+.1e}, {r[1]:+.1e}")
    control("weak_waves_silent", max(map(abs, r)) < 1e-3, "at the smaller size the law changes nothing")
    P(f"controls failed: {BAD}"); open(os.path.join(HERE, f"mesh_control{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
if __name__ == "__main__" and "run" in sys.argv:
    i = sys.argv.index("run"); box, ng, aend, f, law = sys.argv[i + 1:i + 6]; kw = dict(x.split("=") for x in sys.argv[i + 6:]); tag = kw.pop("tag", ""); kw = {k: (float(v) if k in ("dlr", "amp") else int(v)) for k, v in kw.items()}; os.makedirs(HERE + "/runs", exist_ok=True)
    r = run(float(box), int(ng), float(aend), f, law, **kw); json.dump(r, open(f"{HERE}/runs/B{box}_N{ng}_{f}_{law}{tag}.json", "w"), indent=0); print("done", box, ng, f, law, tag, flush=True)
