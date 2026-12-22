#!/usr/bin/env python3
"""BLW2 part 2: particle-mesh run, cold + baryons, the window law's pull summed ball by ball. Information only.
mesh.py control            -> mesh_control.out (MUTATE: exit 1)
mesh.py run BOX NG AEND FOOTING D [tag=..] [dlr=..] [ns=..] [seed=..] -> one line in runs/ (D = none: the standard run, must exist first)"""
from law import *
import ctypes, subprocess, tempfile, json, time
import scipy.fft as sf
def lib():
    so = os.path.join(tempfile.gettempdir(), "blw2_pm.so"); src = os.path.join(HERE, "pm.c")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src): t = so + str(os.getpid()); subprocess.check_call(["cc", "-O3", "-ffast-math", "-shared", "-fPIC", "-o", t, src, "-lm"]); os.replace(t, so)
    return ctypes.CDLL(so)
L_ = lib(); L_.slope.restype = ctypes.c_int64; fp = lambda a: a.ctypes.data_as(ctypes.POINTER(ctypes.c_float)); I6, F_, D_ = ctypes.c_int64, ctypes.c_float, ctypes.c_double
CU = .5 * Ob * H0 ** 2 * MPC            # u = CU Delta r / (a^2 a0), r comoving Mpc
class Mesh:
    def __init__(s, n, box, dlr=.2):
        s.n, s.box, s.cell, s.dlr = n, box, box / n, dlr; k = 2 * math.pi / box * np.fft.fftfreq(n, 1 / n).astype(np.float32); s.k1 = k; s.kz = k[:n // 2 + 1].copy(); s.kz[-1] = abs(s.kz[-1]); kz_ = 2 * math.pi / box * np.arange(n // 2 + 1); s.kd = [((8 * np.sin(q * s.cell) - np.sin(2 * q * s.cell)) / (6 * s.cell)).astype(np.float32) for q in (k, k, kz_)]      # four-point difference: no ringing from peaks
        s.k2 = k[:, None, None] ** 2 + k[None, :, None] ** 2 + s.kz[None, None, :] ** 2; s.k2[0, 0, 0] = 1; s.kk = np.sqrt(s.k2); s.radii = s.cell * .75 * np.exp(dlr * np.arange(int(math.log(box / 2.2 / (s.cell * .75)) / dlr) + 1))
        s.W = {}
    def fft(s, g): return sf.rfftn(g, workers=1)
    def ifft(s, g): return sf.irfftn(g, s=(s.n,) * 3, workers=1).astype(np.float32)
    def win(s, r):
        """transform of a ball sampled in real space (cells at the edge partly covered, 6^3 points), so it is never negative and does not ring"""
        if r not in s.W:
            n, q = s.n, r / s.cell; m = int(q + 2); t = np.arange(-m, m + 1); u = (np.arange(6) + .5) / 6 - .5; X2 = ((t[:, None] + u[None]) ** 2); o = np.zeros((len(t),) * 3)
            for a in range(6):
                for b in range(6):
                    for c in range(6): o += (X2[:, a][:, None, None] + X2[:, b][None, :, None] + X2[:, c][None, None, :]) < q * q
            g = np.zeros((n,) * 3, np.float32); ix = t % n; np.add.at(g, np.ix_(ix, ix, ix), (o / o.sum()).astype(np.float32)); s.W[r] = s.fft(g).real.astype(np.float32)
        return s.W[r]
    def extra(s, db, a, a0, D, mode=0, mean=1.):
        """db: FFT of the baryon contrast 1+delta (mean 'mean'); returns FFT of the extra potential, (Mpc H0)^2; and the largest radius that is on, cells on"""
        out = np.zeros_like(db); D = Dof(D, a) if D else -1.; rmax = 0; non = 0
        for i, r in enumerate(s.radii):
            w = s.win(r); g = s.ifft(db * w); on = L_.slope(fp(g), I6(g.size), D_(D), D_(CU * r / a ** 2 / a0), mode, D_(2 / 3 if MUT else 1))
            if on == 0:
                if i > 2: break
                continue
            rmax = r; non = max(non, on); wt = (.5 if i in (0, len(s.radii) - 1) else 1) * s.dlr + ((1 / 1.5 if mode == 0 else .5) if i == 0 else 0); out += wt * r * r * w * s.fft(g)
        out *= -(2 / 3) * Ob / a; out[0, 0, 0] = 0; return out, rmax, non
    def grad(s, ph, d): shp = [1, 1, 1]; shp[d] = -1; g = ph * (1j * s.kd[d].reshape(shp)).astype(np.complex64); return s.ifft(g)
    def newton(s, dk, a): p = -1.5 * Om * dk / (a * s.k2); p[0, 0, 0] = 0; return p.astype(np.complex64)
def plin():
    kv = np.geomspace(1e-4, 3e2, 4000); q = kv / (Om * h * h); T = np.log(1 + 2.34 * q) / (2.34 * q) * (1 + 3.89 * q + (16.1 * q) ** 2 + (5.46 * q) ** 3 + (6.71 * q) ** 4) ** -.25; P = kv ** .965 * T * T; x = kv * 8 / h
    P *= .81 ** 2 / (np.sum(P * (3 * (np.sin(x) - x * np.cos(x)) / x ** 3) ** 2 * kv ** 3) / (2 * math.pi ** 2) * math.log(kv[1] / kv[0])); return kv, P
def growthD(a):
    r = lambda x, y: [y[1], 1.5 * Om * math.exp(-3 * x) / (E2(math.exp(x))) * y[0] - (2 - (4 * Or * math.exp(-4 * x) + 3 * Om * math.exp(-3 * x)) / (2 * E2(math.exp(x)))) * y[1]]
    s = solve_ivp(r, (-7, 0), [1, 1], t_eval=[math.log(a), 0], rtol=1e-8).y; return s[0, 0] / s[0, 1], s[1, 0] / s[0, 0]
BANDS = {"0.05": (0, .09), "0.2": (.16, .25), "3": (2.6, 3.4)}
def run(box, ng, aend, f, D, dlr=.2, ns=None, seed=1, ai=1 / 50, amp=1., name=None, sub=1, quiet=False):
    M = Mesh(ng, box, dlr); a0 = FOOT.get(f, 1.); kv, Pk = plin(); Dg, fg = growthD(ai); rng = np.random.default_rng(seed); wn = M.fft(rng.standard_normal((ng,) * 3).astype(np.float32))
    dk = wn * np.sqrt(np.interp(M.kk, kv, Pk) * ng ** 3 / box ** 3).astype(np.float32) * (Dg * amp); dk[0, 0, 0] = 0; psi = []
    for d in range(3): psi.append(-M.grad(dk / -M.k2, d))      # delta = -div psi
    lat = np.stack(np.meshgrid(*[np.arange(ng, dtype=np.float32)] * 3, indexing="ij"), -1).reshape(-1, 3); ps = np.stack([p.ravel() for p in psi], -1); xb = (lat + ps / M.cell) % ng; xb = xb.astype(np.float32); xb[xb >= ng] -= ng; pb = (ps * fg * ai ** 2 * math.sqrt(E2(ai)) / M.cell).astype(np.float32); xc, pc = xb.copy(), pb.copy(); del lat, ps, psi, wn, dk
    np_ = I6(ng ** 3); outs = [o for o in (1 / 5.2, .25, 1 / 3.2, 1 / 3, 1 / 2, 1.) if o <= aend * 1.0001]; ns = ns or 24; las = [math.log(ai)]
    for o in outs: m = max(1, int(math.ceil((math.log(o) - las[-1]) * ns - 1e-6))); las += list(np.linspace(las[-1], math.log(o), m + 1)[1:])
    def dens(x): g = np.zeros((ng,) * 3, np.float32); L_.deposit(fp(x), np_, ng, F_(1.), fp(g)); return g
    res = {}; st = {"rmax": 0, "on": {}}
    def kick(a, dt, meas):
        gb, gc = dens(xb), dens(xc); kb, kc = M.fft(gb), M.fft(gc); km = fb * kb + (1 - fb) * kc; ph = M.newton(km, a); hz = dt / M.cell
        for d in range(3): g = M.grad(ph, d); L_.kick(fp(xb), np_, ng, fp(g), d, F_(-hz), fp(pb)); L_.kick(fp(xc), np_, ng, fp(g), d, F_(-hz), fp(pc))
        if D is not None:
            px, rm, non = M.extra(kb, a, a0, D)
            if non:
                for d in range(3): g = M.grad(px, d); L_.kick(fp(xb), np_, ng, fp(g), d, F_(-hz), fp(pb))
            st["rmax"], st["last"] = max(st["rmax"], rm), (rm, non / ng ** 3); st.setdefault("first", round(1 / a - 1, 2) if non else None) if non else None
        if meas:
            z = round(1 / a - 1, 2); r = {}; mult = np.full(M.k2.shape, 2., np.float32); mult[..., 0] = 1; mult[..., -1] = 1
            tb = {4.2: .39, 3.0: .70, 2.2: .84}.get(z); fk = None
            if tb:
                y = (np.maximum(M.ifft(kb * np.exp(-M.k2 * .1 ** 2 / 2)), 1e-3)) ** 1.6; lo, hi = 1e-5, 1e3       # gas smoothed by 0.1 Mpc comoving
                for _ in range(60): A = math.sqrt(lo * hi); lo, hi = (A, hi) if np.exp(-A * y).mean() > tb else (lo, A)
                fk = M.fft((np.exp(-A * y) / tb).astype(np.float32)); r["A"] = A
            for b, (k0, k1) in BANDS.items():
                s_ = (M.kk >= k0) & (M.kk < k1); s_[0, 0, 0] = False
                if s_.sum() < 2 or k1 > math.pi / M.cell * .8: continue
                p = lambda q: float((mult[s_] * np.abs(q[s_]) ** 2).sum()); r[b] = [p(km), p(kb)] + ([p(fk)] if fk is not None else [])
            r["maxb"] = float(gb.max()); r["on"] = st.get("last"); res[z] = r
    for i in range(len(las)):       # leapfrog, kicks centred
        a = math.exp(las[i]); lo = las[i] if i == 0 else .5 * (las[i - 1] + las[i]); hi = las[i] if i == len(las) - 1 else .5 * (las[i] + las[i + 1]); dt = lambda p_, q_: (q_ - p_) / math.sqrt(E2(math.exp(.5 * (p_ + q_)))) if q_ > p_ else 0.
        kick(a, dt(lo, hi), any(abs(a / o - 1) < 1e-6 for o in outs) )
        if i < len(las) - 1:
            am = math.exp(.5 * (las[i] + las[i + 1])); f_ = dt(las[i], las[i + 1]) / am ** 2; [L_.drift(fp(x), fp(p), I6(3 * ng ** 3), ng, F_(f_)) for x, p in ((xb, pb), (xc, pc))]
        if not quiet and i % 20 == 0: print(f"  step {i}/{len(las)} z {1/a-1:.2f} {st.get('last')} {time.process_time():.0f}s", flush=True)
    res["st"] = st; return res
if __name__ == "__main__" and "control" in sys.argv:
    OUT, BAD = [], []
    def P(s=""): print(s, flush=True); OUT.append(str(s))
    def control(n, ok, m):
        P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
        if not ok: BAD.append(n)
    P(f"BLW2 mesh controls{' MUTATE' if MUT else ''}"); n = 96; rng = np.random.default_rng(3)
    M = Mesh(n, 48., .15); g = rng.standard_normal((n,) * 3).astype(np.float32); k = M.fft(g); k *= np.exp(-M.k2 * 2.0 ** 2 / 2); k[0, 0, 0] = 0; g = M.ifft(k); g = 1 + .3 * g / g.std() ; k = M.fft(g.astype(np.float32))
    px, _, _ = M.extra(k, 1., 1., None, mode=1); pn = -1.5 * Ob * k / M.k2; o = []
    for a_, b_ in ((.4, .7), (.7, 1.2)): s_ = (M.kk > a_) & (M.kk < b_); s_[0, 0, 0] = False; o.append(float((px[s_] * pn[s_].conj()).real.sum() / (np.abs(pn[s_]) ** 2).sum()))
    control("newton_from_balls", all(abs(x - 1) < .03 for x in o), "slope 1 in every ball gives the ordinary pull, ratio for k 0.4 to 0.7 and 0.7 to 1.2, cell 0.5 Mpc: " + ", ".join(f"{x:.3f}" for x in o))
    for f, a0 in FOOT.items():
        for dlr in (.1, .2):
            M = Mesh(n, 6., dlr); g = np.zeros((n,) * 3, np.float32); Mb = 1e12; g[0, 0, 0] = Mb * MS / (RHOB * (M.cell * MPC) ** 3); D = 20; px, rm, _ = M.extra(M.fft(g), 1., a0, D); acc = M.grad(px, 0)[:, 0, 0]; o = []
            for i in (4, 6, 8, 12, 16): d = i * M.cell; o.append((acc[i] / (MPC * H0 ** 2) * (MPC * H0 ** 2) ** 2 * 1.0) / ((nu(G * Mb * MS / (d * MPC) ** 2 / a0) - 1) * G * Mb * MS / (d * MPC) ** 2) / 1.0 / max(frac(Mb, d, D, 1, a0), 1e-9))
            control(f"point_mass_{f}_dlr{dlr}", all(abs(x - 1) < .08 for x in o), f"1e12 Msun, D 20, mesh pull over the exact cut law at {4*M.cell:.2f} to {16*M.cell:.2f} Mpc: " + ", ".join(f"{x:.3f}" for x in o))
    from growth_lin import boostP
    a0 = FOOT["canonical"]; A = run(64., 64, 1 / 5.2, "canonical", None, amp=.05, quiet=True); B = run(64., 64, 1 / 5.2, "canonical", 0, amp=.05, quiet=True, dlr=.15)
    BANDS2 = "0.2"; r = math.sqrt(B[4.2][BANDS2][1] / A[4.2][BANDS2][1]); kc = .2
    def lin(k, on):
        r_ = lambda x, y: [y[1], (lambda a, e: 1.5 * Om / a ** 3 / e * ((1 - fb) * y[2] + fb * y[0] * (1 + (boostP(k, a, a0) if on else 0))) - (2 - (4 * Or / a ** 4 + 3 * Om / a ** 3) / (2 * e)) * y[1])(math.exp(x), E2(math.exp(x))), y[3], (lambda a, e: 1.5 * Om / a ** 3 / e * ((1 - fb) * y[2] + fb * y[0]) - (2 - (4 * Or / a ** 4 + 3 * Om / a ** 3) / (2 * e)) * y[3])(math.exp(x), E2(math.exp(x)))]
        return solve_ivp(r_, (math.log(.02), math.log(1 / 5.2)), [1, 1, 1, 1], rtol=1e-6).y[0, -1]
    l = lin(kc, 1) / lin(kc, 0); control("weak_waves_P", abs((r - 1) / (l - 1) - 1) < .15, f"weak waves under P, k near 0.2, gas at z 4.2 over standard: mesh {r:.4f}, linear {l:.4f}")
    A = run(64., 64, 1 / 5.2, "canonical", DTA, amp=.05, quiet=True); B = run(64., 64, 1 / 5.2, "canonical", None, amp=.05, quiet=True); control("silent", all(A[4.2][b] == B[4.2][b] for b in A[4.2] if b in BANDS), "T(5.55) with weak waves: identical to the standard run, bit for bit")
    P(f"controls failed: {BAD}"); open(os.path.join(HERE, f"mesh_control{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
if __name__ == "__main__" and "run" in sys.argv:
    i = sys.argv.index("run"); box, ng, aend, f, D = sys.argv[i + 1:i + 6]; kw = dict(x.split("=") for x in sys.argv[i + 6:]); tag = kw.pop("tag", ""); kw = {k: (float(v) if k == "dlr" else int(v)) for k, v in kw.items()}
    D_v = None if D == "none" else D if D == "crit" else DTA if D == "5.55" else float(D); r = run(float(box), int(ng), float(aend), f, D_v, **kw); os.makedirs(HERE + "/runs", exist_ok=True)
    json.dump(r, open(f"{HERE}/runs/B{box}_N{ng}_{f}_D{D}{tag}.json", "w"), indent=0); print("done", box, ng, f, D, {k: v.get("on") for k, v in r.items() if k != "st"}, r["st"].get("first"))
