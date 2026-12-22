#!/usr/bin/env python3
"""BRC5 section 3: particle-mesh run, cold + ordinary matter (PKW2's code), with the pull of sharp balls round the peaks of the blurred fields. Information only.
mesh.py control [MUTATE]            -> mesh_control[_MUTATE].out (MUTATE: exit 1)
mesh.py run BOX NG AEND FOOTING LAW [tag=..] [dlr=..] [ns=..] [seed=..] [amp=..] [sig=..] [x2=..] [rmin=..] [halos=1] -> one file in runs/ ; LAW = none, T1T2, T2, T1"""
from law import *
import json, time
import scipy.fft as sf
L_ = lib("pm"); L_.balls.restype = D_; RMIN, LV = 2., 4.
class Tb(ctypes.Structure): _fields_ = [("e", ctypes.POINTER(D_)), ("I", ctypes.POINTER(D_)), ("inv", ctypes.POINTER(D_)), ("l0", D_), ("dl", D_), ("nt", ctypes.c_int), ("le0", D_), ("de", D_), ("ne", ctypes.c_int)]
OFF = False                                              # controls: law off
_z = np.zeros(NT)
def tb(kind, sig):
    q = LAW(kind, sig); e, I = (_z, _z) if OFF else (q.e, q.I); return Tb(dp(e), dp(I), dp(q.inv) if kind == 1 else dp(_z), L0, DL, NT, getattr(q, "LE0", 0.), getattr(q, "DE", 1.), getattr(q, "NE", 2))
class Mesh:
    def __init__(s, n, box, dlr=.2, rmin=RMIN, rmax=None):
        s.n, s.box, s.cell, s.dlr = n, box, box / n, dlr; k = 2 * math.pi / box * np.fft.fftfreq(n, 1 / n).astype(np.float32); kz = np.abs(k[:n // 2 + 1]).copy(); kz_ = 2 * math.pi / box * np.arange(n // 2 + 1)
        s.kd = [((8 * np.sin(q * s.cell) - np.sin(2 * q * s.cell)) / (6 * s.cell)).astype(np.float32) for q in (k, k, kz_)]
        T = lambda f: (f(k)[:, None, None] + f(k)[None, :, None] + f(kz)[None, None, :]).astype(np.float32); s.k2 = T(lambda q: q ** 2); s.k2[0, 0, 0] = 1; s.kk = np.sqrt(s.k2)
        rmax = rmax or box / 3; s.r = s.cell * rmin * np.exp(dlr * np.arange(int(math.log(rmax / (s.cell * rmin)) / dlr) + 1)); s.lev = {}; s.top = {}
    def fft(s, g): return sf.rfftn(g, workers=1)
    def ifft(s, g, n=None): return sf.irfftn(g, s=(n or s.n,) * 3, workers=1).astype(np.float32)
    def level(s, r):
        """coarser mesh for wide balls: at least LV of its cells in r. Returns f, n, index of the kept modes, k^2 there"""
        f = 1
        while r / (2 * f * s.cell) >= LV and s.n // (2 * f) >= 16 and s.n % (4 * f) == 0: f *= 2
        return (f,) + s.modes(f)
    def modes(s, f):
        if f not in s.lev: m = s.n // f; i = np.r_[0:m // 2, s.n - m // 2:s.n] if f > 1 else np.arange(s.n); ix = np.ix_(i, i, np.arange(m // 2 + 1)); s.lev[f] = (m, ix, s.k2[ix])
        return s.lev[f]
    def ball(s, i, f):
        """transform of the sharp ball i sampled in real space on the mesh f times coarser (cells cut 4^3-fold), averaged over its step in r; sum of weights 1"""
        if (i, f) not in s.top:
            m = s.n // f; R = s.r[i] / (f * s.cell); ax = np.minimum(np.arange(m), m - np.arange(m)).astype(np.float32); sub = (np.arange(4) + .5) / 4 - .5; w = np.zeros((m,) * 3, np.float32); c = int(R * math.exp(s.dlr / 2)) + 3; c = min(c, m // 2); idx = np.r_[0:c + 1, m - c:m] if 2 * c + 1 < m else np.arange(m); a = np.where(np.arange(m) < m / 2, np.arange(m), np.arange(m) - m)[idx].astype(np.float32); g = np.zeros((len(idx),) * 3, np.float32); Rs = R * np.exp(s.dlr * ((np.arange(5) + .5) / 5 - .5))
            for x in sub:
                for y in sub:
                    for z in sub:
                        q = (a[:, None, None] + x) ** 2 + (a[None, :, None] + y) ** 2 + (a[None, None, :] + z) ** 2
                        for u in Rs: g += (q < u * u) / u ** 1.5
            w[np.ix_(idx, idx, idx)] = g; s.top[i, f] = s.fft(w / w.sum()).real.astype(np.float32)
        return s.top[i, f]
    def extra(s, kb, kc, a, a0, law, sig=SIG0, energy=False, x2=X2):
        """kb, kc: transforms of density over its own mean, ordinary and cold. Returns the extra potentials (ordinary, cold), (Mpc H0)^2; energy: only the energy, per mean density"""
        al = a0 / (H0 ** 2 * MPC); t1, t2 = "T1" in law, "T2" in law; ob = np.zeros_like(kb); oc = np.zeros_like(kb); U = 0.; N = I6(0); s.count = []; dV = s.cell ** 3; q1, q2 = (tb(1, sig) if t1 else None), (tb(2, sig) if t2 else None)
        for i, r in enumerate(s.r):
            f, m, ix, k2 = s.level(r); fac = f ** -3.; W = s.ball(i, f); g = np.exp(-r * r / 3 * k2 / 2) * fac; B, Kc = kb[ix].copy(), kc[ix].copy(); B[0, 0, 0] = Kc[0, 0, 0] = 0; wr = a * s.dlr * r * (.5 if i in (0, len(s.r) - 1) else 1.)
            kap = .5 * Om * r / (a * a * al); PP = D_(wr * al * 4 * math.pi / 3 * r ** 3); sc = D_((r / (f * s.cell)) ** 2 / 3); tbar = s.ifft(B * W * fac, m); tcar = s.ifft(Kc * W * fac, m); Z = lambda: np.zeros((m,) * 3, np.float32); Ab = Ac = Sb = Sc = None
            if t2:
                d = s.ifft((fb * B + (1 - fb) * Kc) * g, m); t = fb * tbar + (1 - fb) * tcar; A, S = Z(), Z(); U += L_.balls(m, 2, fp(d), fp(t), fp(t), ctypes.byref(q2), D_(kap), PP, sc, D_(x2), D_(fb), fp(A), fp(A), fp(S), ctypes.byref(N)); s.count.append((i, 2, N.value)); Ab, Ac, Sb, Sc = A, A, S, S
            if t1:
                d = s.ifft(B * g, m); A, A_, S = Z(), Z(), Z(); U += L_.balls(m, 1, fp(d), fp(tbar), fp(tcar), ctypes.byref(q1), D_(kap), PP, sc, D_(X1), D_(fb), fp(A), fp(A_), fp(S), ctypes.byref(N)); s.count.append((i, 1, N.value)); A /= fb; S /= fb; A_ /= 1 - fb
                Ab, Ac, Sb = (A, A_, S) if not t2 else (Ab + A, Ac + A_, Sb + S)
            if energy: continue
            G_ = g / fac / dV; fb_ = max(f // 2, 1); mb_, ixb, _ = s.modes(fb_); Wb = s.ball(i, fb_) / dV      # the balls' edges need a finer mesh than their peaks: same sources, one level finer
            def put(o, A, S):
                if f > 1: q = np.zeros((mb_,) * 3, np.float32); q[::2, ::2, ::2] = A; A = q
                o[ixb] -= Wb * s.fft(A)
                if S is not None: o[ix] -= G_ * s.fft(S)
            put(ob, Ab, Sb)
            if not (Ab is Ac and Sb is Sc): put(oc, Ac, Sc)
        if energy: return U
        if law == "T2": oc = ob
        ob[0, 0, 0] = oc[0, 0, 0] = 0; return ob, oc
    def grad(s, ph, d): shp = [1] * 3; shp[d] = -1; return s.ifft(ph * (1j * s.kd[d].reshape(shp)).astype(np.complex64))
    def newton(s, dk, a): p = -1.5 * Om * dk / (a * s.k2); p[0, 0, 0] = 0; return p.astype(np.complex64)
BANDS = {"0.05": (0, .09), "0.2": (.16, .25), "1": (.8, 1.2), "3": (2.6, 3.4)}; ZOUT = (10, 6, 4.2, 3, 2.2, 2, 1, .5, 0)
def fof(x, n, link, nmin):
    """friends of friends on particles x (cells, periodic n): list of (count, centre)"""
    from scipy.spatial import cKDTree; from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components
    x = np.mod(x.astype(np.float64), n); x[x >= n] = 0; p = cKDTree(x, boxsize=n).query_pairs(link, output_type="ndarray"); N = len(x); c, lab = connected_components(coo_matrix((np.ones(len(p), np.int8), (p[:, 0], p[:, 1])), shape=(N, N)), directed=False); cnt = np.bincount(lab); return lab, cnt
def run(box, ng, aend, f, law, dlr=.2, ns=24, seed=1, ai=1 / 50, amp=1., sig=SIG0, rmin=RMIN, x2=X2, halos=0, quiet=False, zouts=ZOUT):
    M = Mesh(ng, box, dlr, rmin); a0 = FOOT[f]; Dg, fg = growthD(ai); kv, Pk = plin(); rng = np.random.default_rng(seed); wn = M.fft(rng.standard_normal((ng,) * 3).astype(np.float32)); dk = wn * np.sqrt(np.interp(M.kk, kv, Pk) * ng ** 3 / box ** 3).astype(np.float32) * (Dg * amp)
    dk[0, 0, 0] = 0; psi = [-M.grad(dk / -M.k2, d) for d in range(3)]      # delta = -div psi
    lat = np.stack(np.meshgrid(*[np.arange(ng, dtype=np.float32)] * 3, indexing="ij"), -1).reshape(-1, 3); ps = np.stack([p.ravel() for p in psi], -1); xb = (lat + ps / M.cell) % ng; xb = xb.astype(np.float32); xb[xb >= ng] -= ng; pb = (ps * fg * ai ** 2 * math.sqrt(E2(ai)) / M.cell).astype(np.float32); xc, pc = xb.copy(), pb.copy(); del lat, ps, psi, dk
    np_ = I6(ng ** 3); outs = [1 / (1 + z) for z in zouts if 1 / (1 + z) <= aend * 1.0001] or [aend]; las = [math.log(ai)]
    for o in outs: m = max(1, int(math.ceil((math.log(o) - las[-1]) * ns - 1e-6))); las += list(np.linspace(las[-1], math.log(o), m + 1)[1:])
    def dens(x): g = np.zeros((ng,) * 3, np.float32); L_.deposit(fp(x), np_, ng, F_(1.), fp(g)); return g
    res = {}
    def kick(a, dt, meas):
        gb, gc = dens(xb), dens(xc); kb, kc = M.fft(gb), M.fft(gc); km = fb * kb + (1 - fb) * kc; ph = M.newton(km, a); hz = dt / M.cell; pc_ = ph
        if law != "none": eb, ec = M.extra(kb, kc, a, a0, law, sig, x2=x2); pc_ = ph + ec; ph = ph + eb
        for d in range(3): g = M.grad(ph, d); L_.kick(fp(xb), np_, ng, fp(g), d, F_(-hz), fp(pb)); g = g if law == "none" else M.grad(pc_, d); L_.kick(fp(xc), np_, ng, fp(g), d, F_(-hz), fp(pc))
        if meas:
            r = {"dense": float(gb[gb > 100].sum() / gb.size), "dense1000": float(gb[gb > 1000].sum() / gb.size), "maxb": float(gb.max())}; mult = np.full(M.k2.shape, 2., np.float32); mult[..., 0] = 1; mult[..., -1] = 1; z = round(1 / a - 1, 2); tb_ = {4.2: .39, 3.0: .70, 2.2: .84}.get(z); fk = ck = None
            if tb_:
                y = (np.maximum(M.ifft(kb * np.exp(-M.k2 * .1 ** 2 / 2)), 1e-3)) ** 1.6; lo, hi = 1e-5, 1e3
                for _ in range(60): A = math.sqrt(lo * hi); lo, hi = (A, hi) if np.exp(-A * y).mean() > tb_ else (lo, A)
                fk = M.fft((np.exp(-A * y) / tb_).astype(np.float32)); r["A"] = A; ck = M.fft(np.minimum(gb, 100))
            for b, (k0, k1) in BANDS.items():
                s_ = (M.kk >= k0) & (M.kk < k1); s_[0, 0, 0] = False
                if s_.sum() < 2 or k1 > math.pi / M.cell * .8: continue
                p = lambda q: float((mult[s_] * np.abs(q[s_]) ** 2).sum()); r[b] = [p(km), p(kb)] + ([p(fk), p(ck)] if fk is not None else [])
            if halos and z in (0., 1.):
                lab, cnt = fof(xc, ng, .2, 20); r["fof_counts"] = np.sort(cnt[cnt >= 20])[::-1].tolist(); np.savez_compressed(f"{HERE}/runs/F{halos}_z{z:g}.npz", lab=np.where(cnt[lab] >= 20, lab, -1).astype(np.int32), x=(xc * (65536 / ng)).astype(np.uint16))      # cold particles' group and place
            res[z] = r
    t0 = time.time()
    for i in range(len(las)):       # leapfrog, kicks centred
        a = math.exp(las[i]); lo = las[i] if i == 0 else .5 * (las[i - 1] + las[i]); hi = las[i] if i == len(las) - 1 else .5 * (las[i] + las[i + 1]); dt = lambda p_, q_: (q_ - p_) / math.sqrt(E2(math.exp(.5 * (p_ + q_)))) if q_ > p_ else 0.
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
    P(f"BRC5 mesh controls{' MUTATE (H and H2 times 2/3)' if MUT else ''}. Smallest ball {RMIN:g} cells")
    n = 128; keep = X1; X1 = 0.
    for f, a0 in FOOT.items():
        for lw, box in (("T2", .2), ("T1", 12.)):
            M = Mesh(n, box, .2); g = np.zeros((n,) * 3, np.float32); g[0, 0, 0] = n ** 3; k = M.fft(g); mt = Om * 3 * H0 ** 2 * (box * MPC) ** 3 / (8 * math.pi * G); a = 1.; zero = np.zeros_like(k); ob, oc = M.extra(k, k if lw == "T2" else zero, a, a0, lw, x2=0.) if lw == "T2" else M.extra(k, zero, a, a0, lw); acc = M.grad(ob, 0)[:, 0, 0]; o = []
            for i_ in (3, 4, 5, 6, 8): d = i_ * M.cell; y = G * mt * (1 if lw == "T2" else fb) * (1 - 4 * math.pi / 3 * (i_ / n) ** 3) / (d * MPC) ** 2; t = (law(SIG0 * y, a0) - y) if lw == "T2" else (law(y, a0) - y); o.append(acc[i_] * MPC * H0 ** 2 / t)
            control(f"lone_point_{f}_{lw}", all(abs(x - 1) < .10 for x in o[1:]), f"{mt*(1 if lw=='T2' else fb)/MS:.1e} Msun in empty space, extra pull on the mesh over the law's at 3, 4, 5, 6, 8 cells: " + ", ".join(f"{x:.3f}" for x in o))
    X1 = keep; n = 32; rng = np.random.default_rng(3); M = Mesh(n, 16.); mk = lambda s: (lambda q: q / q.std())(M.ifft(M.fft(rng.standard_normal((n,) * 3).astype(np.float32)) * np.exp(-M.k2 * s ** 2 / 2))); dV = M.cell ** 3; mis = {l: [] for l in ("T2", "T1", "T1T2")}; net = {l: [] for l in mis}
    for fld in range(7):
        B = np.exp(mk(.9)); K = .5 * B / B.mean() + .5 * np.exp(mk(.9)) / 1.6; B /= B.mean(); K /= K.mean(); ch = [(mk(1.2), mk(1.2)) for _ in range(3)]
        for lw in mis:
            pb, pc = M.extra(M.fft(B), M.fft(K), .5, 1.1312e-10, lw); o = []
            for hb, hk in ch: U = lambda e: M.extra(M.fft((B + e * hb).astype(np.float32)), M.fft((K + e * hk).astype(np.float32)), .5, 1.1312e-10, lw, energy=True); o.append(((U(3e-4) - U(-3e-4)) / 6e-4, -float((M.ifft(pb).astype(float) * hb).sum()) * dV * fb - float((M.ifft(pc).astype(float) * hk).sum()) * dV * (1 - fb)))
            q = np.array(o); mis[lw].append(float(np.abs(q[:, 0] - q[:, 1]).sum() / np.abs(q).max(1).sum())); fx = [fb * B * M.grad(pb, d) + (1 - fb) * K * M.grad(pc, d) for d in range(3)]; net[lw].append(float(max(abs(x.mean(dtype=float)) for x in fx) / np.sqrt(sum(x.astype(float) ** 2 for x in fx)).mean()))
    for lw, m in mis.items(): control(f"pull_is_slope_of_energy_{lw}", np.median(m) < .05, f"energy difference against the potential's work, miss in seven random fields, per cent: " + ", ".join(f"{100*x:.1f}" for x in m) + "; line: median 5. Large misses hold a peak about to die, where the slope is steep"); P("     net pull on everything over the mean size of the pull, per cent (0 = momentum kept): " + ", ".join(f"{100*x:.2f}" for x in net[lw]))
    A = run(20., 32, 1 / 5.2, "canonical", "none", quiet=True); OFF = True; B_ = run(20., 32, 1 / 5.2, "canonical", "T1T2", quiet=True); OFF = False; control("no_law", B_[4.2] == A[4.2], "brackets 0: the standard run, bit for bit")
    for amp in (1., 1e-2, 1e-4):
        A = run(100., 32, 1 / 5.2, "canonical", "none", amp=amp, quiet=True); B_ = run(100., 32, 1 / 5.2, "canonical", "T1T2", amp=amp, quiet=True); r = [math.sqrt(B_[4.2][b][1] / A[4.2][b][1]) - 1 for b in ("0.05", "0.2")]
        P(f"     waves {amp:g} of their real size, T1 + T2, ordinary matter at z 4.2, k 0.05 and 0.2, over standard - 1: {r[0]:+.1e}, {r[1]:+.1e}")
    control("weak_waves_silent", max(map(abs, r)) < 1e-3, "at the smallest size the law changes nothing")
    P(f"controls failed: {BAD}"); open(os.path.join(HERE, f"mesh_control{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
if __name__ == "__main__" and "run" in sys.argv:
    i = sys.argv.index("run"); box, ng, aend, f, law = sys.argv[i + 1:i + 6]; kw = dict(x.split("=") for x in sys.argv[i + 6:]); tag = kw.pop("tag", ""); kw = {k: (float(v) if k in ("dlr", "amp", "sig", "rmin", "x2") else int(v)) for k, v in kw.items()}; os.makedirs(HERE + "/runs", exist_ok=True); nm = f"B{box}_N{ng}_{f}_{law}{tag}"
    if os.path.exists(f"{HERE}/runs/{nm}.json"): print("there already", nm); sys.exit(0)
    try: os.close(os.open(f"{HERE}/runs/{nm}.claim", os.O_CREAT | os.O_EXCL))          # two run lists may hold the same run
    except FileExistsError: print("being run", nm); sys.exit(0)
    if kw.get("halos"): kw["halos"] = nm
    r = run(float(box), int(ng), float(aend), f, law, **kw); json.dump(r, open(f"{HERE}/runs/{nm}.json", "w"), indent=0); print("done", box, ng, f, law, tag, flush=True)
