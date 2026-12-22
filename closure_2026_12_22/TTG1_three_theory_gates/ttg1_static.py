#!/usr/bin/env python3
"""TTG1 G8, H2b and H2c: the law's static energy E = Int 2 W_Q(|D K phi|) when the filter length follows the field, K = exp((1/2) D l^2(X) D), X = |D C phi| / a0.
Layered fields phi0(x), waves a(x) cos(k y) on them, exact second variation (flow in s from 0 to 1, adjoint for the second order part), periodic, spectral derivatives. Lengths in pc, pulls in a0.
    python3 -B ttg1_static.py check                 -> the formula against automatic differentiation (small grids)
    python3 -B ttg1_static.py scan [MUTATE] [jobs=8] -> ttg1_static_scan.out / .json   (MUTATE: sign of the law's energy turned, exit 1)
    python3 -B ttg1_static.py packed [jobs=6]        -> ttg1_static_packed.out        (the dense mixtures of the trial that came before the scan: 20 equal sheets of 15 or 30 pc in 6 kpc; H2c is missed there, exit 1)
mu = lowest eigenvalue of (second variation, the same with the key frozen);  growth = largest (1 + lambda), growth rate squared over 4 pi G rho_b, key live over key frozen.
W'' is averaged over each grid cell in scan and packed (DEPARTURES.md D14); check compares point values, as the automatic derivative does.
Information only; footings never pooled. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math, json, time
sys.dont_write_bytecode = True
from ttg1_lib import *
from scipy.linalg import cho_factor, cho_solve, eigh
from scipy.sparse.linalg import eigsh, LinearOperator
KAU = 1000 / 206264.806                                                       # pc
LO = {"canonical": 6.978 * KAU, "alt": 7.234 * KAU}; HI, XC, LC = 30.0, 0.12, 1000.0
wq = lambda y: 0.5 * (y + 2) * np.sqrt(y * y + 4 * y) - 2 * np.log((y + 2 + np.sqrt(y * y + 4 * y)) / 2) - y * y / 2
wq1 = lambda y: np.sqrt(y * y + 4 * y) - y                                       # = twice the law's extra pull
wq2 = lambda y: (y + 2) / np.sqrt(y * y + 4 * y) - 1
wqp = lambda y: np.sqrt(y * y + 4 * y) + 4 * np.arcsinh(np.sqrt(y) / 2) - y             # integral of W'/y from 0
def cells(g, q, dx, sub=8):
    """W'' and W'/g averaged over each grid cell (in sub parts, pull between them by Fourier): both are infinite, but integrable, on the planes where the pull changes sign, so their value AT a grid point is a matter of luck there"""
    h = np.fft.fft(g); e = [np.real(np.fft.ifft(h * np.exp(1j * q * dx * (j / sub - 0.5)))) for j in range(sub + 1)]; F1, P1 = (lambda t: np.sign(t) * wq1(abs(t))), (lambda t: np.sign(t) * wqp(abs(t))); c2 = c1 = 0
    for a, b in zip(e[:-1], e[1:]): d = b - a; f = abs(d) < 1e-9; d = np.where(f, 1, d); m = np.maximum(abs(a + b) / 2, 1e-9); c2 = c2 + np.where(f, wq2(m), (F1(b) - F1(a)) / d) / sub; c1 = c1 + np.where(f, wq1(m) / m, (P1(b) - P1(a)) / d) / sub
    return c2, c1
class Lam:
    """l^2(X) with two derivatives"""
    def __init__(s, lo, hi, xc): s.a, s.b, s.x = lo ** 2, hi ** 2 - lo ** 2, xc
    def __call__(s, X): e = s.b * np.exp(-(X / s.x) ** 2); return s.a + e, -2 * X / s.x ** 2 * e, e * (4 * X ** 2 / s.x ** 4 - 2 / s.x ** 2)
def nodes(J=72):
    """s in [0,1], crowded at both ends (fast decay of short waves from either side)"""
    t = np.linspace(-1, 1, J + 1); e = 9.0; return 0.5 * (1 + np.sign(t) * (1 - np.power(10.0, -e * abs(t) / 2 * 0.62)) / (1 - 10.0 ** (-e / 2 * 0.62)))
class Layer:
    """background pull gN(x) = mean + periodic part, on N points over a box L"""
    def __init__(s, gN, L, lam, Lc, J=72, sign=1.0, sub=0):
        s.N = len(gN); s.L = L; s.q = 2 * np.pi * np.fft.fftfreq(s.N, L / s.N); s.lam, s.Lc, s.sg = lam, Lc, sign; qd = s.q.copy()
        if s.N % 2 == 0: qd[s.N // 2] = 0
        s.D = np.real(np.fft.ifft(1j * qd[:, None] * np.fft.fft(np.eye(s.N), axis=0), axis=0)); s.Xm = gN.mean(); p = gN - s.Xm; ph = np.fft.fft(p); s.p0 = np.real(np.fft.ifft(np.where(qd != 0, ph / np.where(qd != 0, 1j * qd, 1), 0))); s.G0 = s.Xm + s.sm(s.D @ s.p0, 0); s.X0 = np.maximum(abs(s.G0), 1e-12); s.l0, s.l1, s.l2 = lam(s.X0); s.tau = nodes(J)
        s.w0, s.V0 = np.linalg.eigh(0.5 * s.D @ (s.l0[:, None] * s.D)); s.w0 = np.minimum(s.w0, 0); b = s.V0.T @ (0.5 * s.D @ (s.l0 * s.Xm)); ph0 = s.V0.T @ s.p0
        s.g = np.array([s.Xm + s.D @ (s.V0 @ (np.exp(t * s.w0) * ph0 + t * phi1(t * s.w0) * b)) for t in s.tau])      # pull along the flow
        g1 = s.g[-1]; s.g1 = g1; y = np.maximum(abs(g1), 1e-9); s.fl = wq1(y) * np.sign(g1); s.c2, s.c1 = cells(g1, s.q, L / s.N, sub) if sub else (wq2(y), wq1(y) / y); ch = s.V0.T @ (-s.D @ s.fl); s.dchi = np.array([s.D @ (s.V0 @ (np.exp((1 - t) * s.w0) * ch)) for t in s.tau])
    def sm(s, f, k): return np.real(np.fft.ifft(np.exp(-0.5 * s.Lc ** 2 * (s.q ** 2 + k ** 2)) * np.fft.fft(f, axis=0).T).T)
    def forms(s, k, cut=1e-8, live=True):
        """second-order energy per length along y, as matrices over beta (a = V exp(-w) beta, waves the filter leaves above cut): frozen H0, live H, and |grad a|^2 as G; for k = 0 the wave is a(x) itself (times 1/2 to join k > 0)"""
        w, V = np.linalg.eigh(0.5 * s.D @ (s.l0[:, None] * s.D) - 0.5 * k * k * np.diag(s.l0)); w = np.minimum(w, 0); r = np.exp(w) > cut; w, V = w[r], V[:, r]; DV = s.D @ V; dx = s.L / s.N
        S = 0.5 * (DV.T @ (s.c2[:, None] * DV) + k * k * (V.T @ (s.c1[:, None] * V)))                         # 2 { (1/4) W'' psi1'^2 + (1/4) (W'/g) k^2 psi1^2 }
        G = 0.5 * (DV.T @ DV + k * k * (V.T @ V)); ew = np.exp(-w); G = G * ew[:, None] * ew[None]
        if not live: return S * dx, S * dx, G * dx, w, V
        m = np.arange(s.N // 2); m = m[0.5 * s.Lc ** 2 * (s.q[m] ** 2 + k * k) < 20]; x = np.arange(s.N) * dx; F = np.column_stack([np.ones(s.N) / math.sqrt(s.N)] + [f(s.q[i] * x) * math.sqrt(2 / s.N) for i in m[1:] for f in (np.cos, np.sin)]); CF = F * np.array([math.exp(-0.5 * s.Lc ** 2 * k * k)] + [math.exp(-0.5 * s.Lc ** 2 * (s.q[i] ** 2 + k * k)) for i in m[1:] for _ in (0, 1)])
        Lb = (F.T @ V) * ew[None]                                                                            # long-wave amplitudes c = Lb beta
        dC = s.D @ CF; lam1 = (s.l1 * np.sign(s.G0))[:, None] * dC; nT = len(s.tau); f = lambda j: 0.5 * (-DV.T) @ (s.g[j][:, None] * lam1)      # V^T (1/2) D ( g lam1 ), D antisymmetric
        Rh = np.zeros((len(w), CF.shape[1])); fj = f(0); B = np.zeros_like(Rh); Gm = np.zeros((CF.shape[1],) * 2); l2 = lambda j: s.dchi[j] * s.g[j]; prev = None; tw = np.zeros(nT); h_ = np.diff(s.tau); tw[:-1] += h_ / 2; tw[1:] += h_ / 2
        K2 = np.zeros(s.N)
        for j in range(nT):
            if j:
                h = s.tau[j] - s.tau[j - 1]; fn = f(j); z = h * w; Rh = np.exp(z)[:, None] * Rh + h * (phi1(z)[:, None] * fj + phi2(z)[:, None] * (fn - fj)); fj = fn
            u = DV.T @ (s.dchi[j][:, None] * lam1)                                                            # Int chi' lam1 psi1'
            B += tw[j] * np.exp((s.tau[j] - 1) * w)[:, None] * u                                              # with a = V exp(-w) beta: exp(tau w) exp(-w)
            Gm += tw[j] * (Rh.T @ u); K2 += tw[j] * l2(j)
        # E2 = |psi1(1)|_S with psi1(1) = V(beta + Rh c) + 2 * [ -(1/2) Int chi' ( (1/2) lam1 psi1' + (1/2)(l2a + l2b) psi0' ) ]
        A = -0.5; quad = dC.T @ ((K2 * 0.5 * s.l2)[:, None] * dC) + k * k * CF.T @ ((K2 * s.l1 / (2 * s.X0))[:, None] * CF)
        M = np.eye(len(w)) + Rh @ Lb; H = M.T @ S @ M + A * (B @ Lb + Lb.T @ B.T) * 0.5 * 1.0 + A * Lb.T @ ((Gm + Gm.T) * 0.5 + quad) @ Lb
        return S * dx, 0.5 * (H + H.T) * dx, G * dx, w, V
def phi1(z): return np.where(abs(z) < 1e-5, 1 + z / 2 + z * z / 6, np.expm1(z) / np.where(z == 0, 1, z))
def phi2(z): return np.where(abs(z) < 1e-3, 0.5 + z / 6 + z * z / 24, (np.expm1(z) - z) / np.where(z == 0, 1, z * z))
def grade(y, k, cut=1e-8, sign=1.0):
    """lowest eigenvalue mu of (live, frozen); lowest and largest lambda of (live, |grad a|^2), largest of (frozen, |grad a|^2)"""
    H0, H, G, w, V = y.forms(k, cut); H = sign * H; n = len(w) - (1 if not k and abs(w[-1]) < 1e-12 else 0); sc = np.exp(w[:n]); H0, H, G = H0[:n, :n], H[:n, :n], (G[:n, :n] * sc[:, None] * sc[None])          # for k = 0 the constant wave has no energy
    ev = lambda A, B, **q: eigh(A, B, eigvals_only=True, check_finite=False, overwrite_a=True, **q); mu = float(ev(H.copy(), H0.copy(), subset_by_index=[0, 0])[0]); a = ev(H * sc[:, None] * sc[None], G.copy()); b = float(ev(sign * H0 * sc[:, None] * sc[None], G.copy(), subset_by_index=[n - 1, n - 1])[0]); a = 0.5 * a; b = 0.5 * b
    return dict(mu=mu, live=float(a[-1]), frozen=b, growth=(1 + float(a[-1])) / (1 + b), low=float(a[0]), n=n)
if __name__ == "__main__" and sys.argv[1:2] == ["check"]:
    import torch
    torch.set_default_dtype(torch.float64); bad = []
    def energy2d(phi, Xm, Nx, Ny, Lx, Ly, lam, Lc):
        """E on a small 2-D grid, everything live, for automatic differentiation"""
        def dm(n, L): q = 2 * np.pi * np.fft.fftfreq(n, L / n); q[n // 2 if n % 2 == 0 else 0] = 0; return np.real(np.fft.ifft(1j * q[:, None] * np.fft.fft(np.eye(n), axis=0), axis=0))
        Dx, Dy = torch.tensor(np.kron(dm(Nx, Lx), np.eye(Ny))), torch.tensor(np.kron(np.eye(Nx), dm(Ny, Ly))); qx, qy = 2 * np.pi * np.fft.fftfreq(Nx, Lx / Nx), 2 * np.pi * np.fft.fftfreq(Ny, Ly / Ny); cm = lambda q: np.real(np.fft.ifft(np.exp(-0.5 * Lc ** 2 * q ** 2)[:, None] * np.fft.fft(np.eye(len(q)), axis=0), axis=0)); Cm = torch.tensor(np.kron(cm(qx), cm(qy)))
        s = Cm @ phi; X = torch.sqrt((Xm + Dx @ s) ** 2 + (Dy @ s) ** 2 + 1e-30); l = lam.a + lam.b * torch.exp(-(X / lam.x) ** 2); A = 0.5 * (Dx @ (l[:, None] * Dx) + Dy @ (l[:, None] * Dy)); b = 0.5 * Dx @ (l * Xm); n = len(phi); big = torch.zeros(n + 1, n + 1); big = torch.cat([torch.cat([A, b[:, None]], 1), torch.zeros(1, n + 1)], 0); K = torch.linalg.matrix_exp(big); psi = K[:n, :n] @ phi + K[:n, n]; g = torch.sqrt((Xm + Dx @ psi) ** 2 + (Dy @ psi) ** 2 + 1e-30); r = torch.sqrt(g * g + 4 * g)
        return (2 * (0.5 * (g + 2) * r - 2 * torch.log((g + 2 + r) / 2) - g * g / 2)).sum() * (Lx / Nx) * (Ly / Ny)
    rng = np.random.default_rng(3)
    for case, (Xm, amp, lo, hi, xc, Lc) in enumerate([(0.5, 0.25, 0.05, 0.35, 0.45, 0.5), (0.8, 0.5, 0.1, 0.6, 0.7, 0.4), (0.3, 0.12, 0.02, 0.8, 0.3, 0.8)]):
        L, Nx, Ny = 2 * np.pi, 25, 7; x = np.arange(Nx) * L / Nx; gN = Xm + amp * (np.cos(x - 0.3) + 0.5 * np.sin(2 * x) + 0.4 * np.cos(4 * x + 1)); lam = Lam(lo, hi, xc); Y = Layer(gN, L, lam, Lc, J=400); Ly = 2 * np.pi / 1.3
        for k in (0.0, 1.3):
            H0, H, G, w, V = Y.forms(k, cut=1e-13); be = rng.standard_normal((3, len(w))) * np.exp(w); mine = [float(b @ H @ b) for b in be]; froz = [float(b @ H0 @ b) for b in be]; auto = []
            for b in be:
                a = V @ (np.exp(-w) * b); yy = np.arange(Ny) * Ly / Ny; d = torch.tensor(np.outer(a, np.cos(k * yy)).ravel()); p0 = torch.tensor(np.repeat(Y.p0, Ny)); t = torch.zeros((), requires_grad=True); e = energy2d(p0 + t * d, Y.Xm, Nx, Ny, L, Ly, lam, Lc); g1 = torch.autograd.grad(e, t, create_graph=True)[0]; h = torch.autograd.grad(g1, t)[0]; auto.append(0.5 * float(h) / Ly * (0.5 if k == 0 else 1.0))
            err = max(abs(m / q - 1) for m, q in zip(mine, auto)); ok = err < 2e-3; bad += [] if ok else [(case, k)]
            print(f"{'PASS' if ok else 'FAIL'} case {case}, k {k}: second variation by formula " + ", ".join(f"{m:.6f}" for m in mine) + " | automatic " + ", ".join(f"{q:.6f}" for q in auto) + f" | key frozen " + ", ".join(f"{q:.6f}" for q in froz) + f"; worst difference {err:.1e}", flush=True)
    sys.exit(1 if bad else 0)
# ---- real sizes
BOX = 6000.0; KK = (0.0, 2 * math.pi / 3000, 2 * math.pi / 1000); TMIN = {f: 4 * T4(1.0, f, 8) * 1e-12 for f in FOOT}      # T_eta_eta today, 1/pc^2. It grows with the expansion rate, so today is the BEST case for the full operator: every 'full operator' line of this program speaks of today only (DEPARTURES.md D19; every epoch: ttg1_early.py, ttg1_two.py)
def field(kind, X, N):
    """pull of ordinary matter on the grid; kind = ('wave', A, m) | ('clump', size, pull) | ('mix', count, pull, seed): sizes 10 to 300 pc, equal odds in the logarithm"""
    x = np.arange(N) * BOX / N; per = lambda c: (x - c + BOX / 2) % BOX - BOX / 2
    if kind[0] == "wave": return X * (1 + kind[1] * np.cos(2 * np.pi * kind[2] * x / BOX))
    if kind[0] == "clump": return X + kind[2] * np.exp(-0.5 * (per(BOX / 3) / kind[1]) ** 2)
    if kind[0] == "pack":                                                      # ('pack', size, pull, count, seed): equal sheets, random places and signs
        r = np.random.default_rng(kind[4]); g = np.full(N, X)
        for _ in range(kind[3]): c = r.uniform(0, BOX); g = g + kind[2] * r.choice([-1, 1]) * np.exp(-0.5 * (per(c) / kind[1]) ** 2)
        return g
    r = np.random.default_rng(kind[3]); g = np.full(N, X)
    for _ in range(kind[1]): c, z, sg = r.uniform(0, BOX), 10 * 30 ** r.uniform(), r.choice([-1, 1]); g = g + kind[2] * sg * np.exp(-0.5 * (per(c) / z) ** 2)
    return g
def strength(y, lam):
    """S = l1^2 < W'' (g''/2)^2 > / W''(X): what the clumps take from a long wave through the key, over the wave's own energy; g after the filter"""
    X = abs(y.Xm); l1 = lam(X)[1]; g = y.g1; d2 = y.D @ (y.D @ g); return float(l1 ** 2 * np.mean(wq2(np.maximum(abs(g), 1e-3)) * (0.5 * d2) ** 2) / wq2(X))
def one(job):
    foot, X, kind, ks, N, cut, sign, J = job; lam = Lam(LO[foot], HI, XC); y = Layer(field(kind, X, N), BOX, lam, LC, J, sub=8); S_ = strength(y, lam); o = []
    for k in ks: r = grade(y, k, cut, sign); r["S"] = S_; r["full"] = 8 * max(2 * math.pi / BOX, k) ** 2 / TMIN[foot] + 2 * min(r["low"], 0.0); o.append(dict(foot=foot, Xm=X, kind=list(kind), k=k, N=N, cut=cut, J=J, X=(float(y.X0.min()), float(y.X0.max())), l=(float(np.sqrt(y.l0.min())), float(np.sqrt(y.l0.max()))), **r))
    return o
if __name__ == "__main__" and sys.argv[1:2] == ["scan"]:
    import multiprocessing as mp
    MUT = "MUTATE" in sys.argv; J = int(next((q[5:] for q in sys.argv if q.startswith("jobs=")), 8)); OUT, BAD = [], []; sign = -1.0 if MUT else 1.0; t0 = time.time()
    def P(s=""): print(s, flush=True); OUT.append(str(s))
    def check(n, ok, m):
        P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
        if not ok: BAD.append(n)
    Xs = (0.01, 0.03, 0.06, 0.085, 0.12, 0.17, 0.25, 0.4, 1.0, 3.0); waves = [("wave", A, m) for A in (0.5, 0.9) for m in (1, 3)]; clumps = [("clump", s, g) for s in (15, 30, 100, 300) for g in (0.1, 0.3, 1.0, 3.0)]; mixes = [("mix", n, g, sd) for n, g in ((10, 0.03), (10, 0.1), (10, 0.3), (10, 1.0), (40, 0.1), (40, 0.3), (40, 1.0)) for sd in (1, 2)]
    if MUT: Xs, waves, clumps, mixes = (0.12, 1.0), waves[:1], clumps[1:3], mixes[4:5]
    jobs = [(f, X, k_, KK, 801, 1e-8, sign, 72) for f in (FOOT if not MUT else FOOT[:1]) for X in Xs for k_ in waves + clumps + mixes if f == "canonical" or (k_[0] != "clump" and X in (0.06, 0.12, 0.25, 1.0))]
    conv = [] if MUT else [("canonical", 0.12, k_, (k,), N, cut, sign, J_) for k_ in (("clump", 30, 1.0), ("mix", 10, 0.1, 1), ("mix", 40, 0.3, 1), ("mix", 40, 1.0, 2)) for k in KK[:2] for N, cut, J_ in ((801, 1e-6, 72), (801, 1e-8, 144), (1201, 1e-10, 72))]
    with mp.get_context("fork").Pool(J) as pool:
        R = []
        for i, o in enumerate(pool.imap(one, jobs + conv, chunksize=2)):
            R += o
            if i % 60 == 0: print(f"   {i} of {len(jobs + conv)} fields, {time.time() - t0:.0f} s", file=sys.stderr, flush=True)
    C_ = R[len(jobs) * len(KK):]; R = R[:len(jobs) * len(KK)]
    P(f"TTG1 H2b, H2c{' MUTATE (sign of the law energy turned)' if MUT else ''}: the law's energy with its filter length following the field, layered fields {BOX / 1000:g} kpc long, waves of any length on them ({len(R)} cases, both footings; {time.time() - t0:.0f} s). Information only; kappa = 1/2 FITTED")
    P("mu = lowest eigenvalue of the second variation, key live over key frozen; growth = largest growth rate squared, live over frozen; S = what small clumps take from a long wave through the key, over the wave's own energy")
    grp = {"smooth waves": lambda r: r["kind"][0] == "wave", "single clumps": lambda r: r["kind"][0] == "clump", "mixtures": lambda r: r["kind"][0] == "mix"}
    for nm, sel in grp.items():
        for f in FOOT:
            q = [r for r in R if sel(r) and r["foot"] == f]
            if not q: continue
            a, b = min(q, key=lambda r: r["mu"]), max(q, key=lambda r: r["growth"]); P(f"[{f}] {nm}, {len(q)} cases: lowest mu {a['mu']:+.4f} (mean X {a['Xm']}, {a['kind']}, wave across {a['k']:.4f}/pc, S {a['S']:.3f}); largest growth ratio {b['growth']:.4f} (mean X {b['Xm']}, {b['kind']}, S {b['S']:.3f}); below zero in {sum(r['mu'] <= 0 for r in q)}, above 1.05 in {sum(r['growth'] > 1.05 for r in q)}")
    if not MUT:
        m = [r for r in R if r["kind"][0] != "wave"]; P("\nWhere it turns, all clumpy cases sorted by S:"); e = [0, 1e-3, 1e-2, 0.03, 0.1, 0.3, 1, 3, 1e9]
        for lo, hi in zip(e[:-1], e[1:]):
            q = [r for r in m if lo <= r["S"] < hi]
            if q: P(f"   S {lo:g} to {hi:g}: {len(q)} cases, mu from {min(r['mu'] for r in q):+.3f} to {max(r['mu'] for r in q):+.3f}, growth ratio up to {max(r['growth'] for r in q):.4f}, {sum(r['mu'] <= 0 for r in q)} below zero")
        P("\nResolution (mean X 0.12): " + "; ".join(f"{c['kind'][1:]} k {c['k']:.4f} N {c['N']} cut {c['cut']:.0e} steps {c['J']}: mu {c['mu']:+.4f} growth {c['growth']:.4f}" for c in C_))
    s1 = [r for r in R if r["kind"][0] != "mix"]; mx = [r for r in R if r["kind"][0] == "mix"]; lowS = [r for r in R if r["S"] < 0.03]
    check("H2b_smooth_and_single", min(r["mu"] for r in s1) > 0, f"lowest eigenvalue {min(r['mu'] for r in s1):+.4f} in {len(s1)} cases (line: above 0)")
    check("H2b_mixtures", min(r["mu"] for r in mx) > 0, f"lowest eigenvalue {min(r['mu'] for r in mx):+.4f} in {len(mx)} cases (line: above 0)")
    check("H2b_full_operator", min(r["full"] for r in R) > 0, f"with the range term: smallest (8 k^2 / T + lowest) {min(r['full'] for r in R):.2e} per |grad|^2 (law's part alone at its lowest {2 * min(r['low'] for r in R):+.3f})")
    check("H2c_growth_smooth_and_single", max(r["growth"] for r in s1) <= 1.05, f"largest ratio {max(r['growth'] for r in s1):.4f} (line 1.05)")
    check("H2c_growth_mixtures", max(r["growth"] for r in mx) <= 1.05, f"largest ratio {max(r['growth'] for r in mx):.4f} (line 1.05)")
    if lowS and not MUT: check("limit_S", min(r["mu"] for r in lowS) > 0 and max(r["growth"] for r in lowS) <= 1.05, f"every field with S below 0.03 ({len(lowS)} cases): lowest mu {min(r['mu'] for r in lowS):+.3f}, growth ratio at most {max(r['growth'] for r in lowS):.4f}")
    if C_:
        d = max(abs(a["growth"] - b["growth"]) for a, b in zip(C_[0::3], C_[2::3])); check("resolution", d < 5e-3 and max(abs(a["mu"] - b["mu"]) for a, b in zip(C_[1::3], C_[2::3])) < 0.05, f"growth ratio moves by {d:.1e} from the coarsest to the finest grid, mu by {max(abs(a['mu'] - b['mu']) for a, b in zip(C_[1::3], C_[2::3])):.1e} between the two finest")
    P(f"checks failed: {BAD}"); t = "_MUTATE" if MUT else ""; open(os.path.join(HERE, f"ttg1_static_scan{t}.out"), "w").write("\n".join(OUT) + "\n"); json.dump(R + C_, open(os.path.join(SCR or HERE, f"ttg1_static_scan{t}.json"), "w")); sys.exit(1 if BAD else 0)
if __name__ == "__main__" and sys.argv[1:2] == ["packed"]:
    import multiprocessing as mp
    J = int(next((q[5:] for q in sys.argv if q.startswith("jobs=")), 6)); OUT, BAD = [], []
    def P(s_=""): print(s_, flush=True); OUT.append(str(s_))
    kinds = [("pack", sz, am, 20, sd) for sz, am in ((30, 0.3), (30, 1.0), (15, 1.0)) for sd in (1, 2, 3)]; job = [(f, 0.12, k_, KK[:2], N, 1e-8, 1.0, 72) for f in FOOT for k_ in kinds for N in ((801, 1201, 1601, 2401) if f == "canonical" and k_ == ("pack", 15, 1.0, 20, 1) else (801, 1201) if f == "canonical" else (801,))]
    with mp.get_context("spawn").Pool(J) as pool: R = [r for q in pool.map(one, job, chunksize=1) for r in q]
    P("TTG1 H2c, dense mixtures: 20 equal sheets of matter, random places and signs, in 6 kpc where the mean X is 0.12 (the switch). Information only; footings never pooled; kappa = 1/2 FITTED")
    for r in R: P(f"   [{r['foot']}] {r['kind'][1]} pc, {r['kind'][2]} a0, draw {r['kind'][4]}, wave k {r['k']:.4f}/pc, {r['N']} points: growth with the key live over frozen {r['growth']:.4f}, lowest mu {r['mu']:+.3f}, full operator {r['full']:+.2e}, S {r['S']:.4f}")
    for f in FOOT:
        g = [r for r in R if r["foot"] == f]; w = max(g, key=lambda r: r["growth"]); ok = w["growth"] <= 1.05
        P(f"{'PASS' if ok else 'FAIL'} H2c_packed_{f}: growth ratio at most {w['growth']:.4f} ({w['kind'][1]} pc, {w['kind'][2]} a0, draw {w['kind'][4]}; line 1.05), at least {min(r['growth'] for r in g):.4f}; the full operator is positive in every case: {all(r['full'] > 0 for r in g)}"); BAD += [] if ok else [f]
    P("   resolution of the worst case (canonical, 15 pc, 1 a0, draw 1, k 0): growth ratio " + ", ".join(f"{r['growth']:.4f} at {r['N']} points" for r in R if r["foot"] == "canonical" and tuple(r["kind"]) == ("pack", 15, 1.0, 20, 1) and not r["k"]))
    P(f"checks failed: {BAD}"); open(os.path.join(HERE, "ttg1_static_packed.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
