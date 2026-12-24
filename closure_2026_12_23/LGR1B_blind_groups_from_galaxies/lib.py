"""LGR1B: groups out of galaxies under the law of meetings, in three dimensions. See PLAN.md. Units: kpc, Gyr, 1e12 Msun."""
import os, sys, time, subprocess, ctypes as C
sys.dont_write_bytecode = True
for q in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ[q] = '2'
import numpy as np, mlx.core as mx
from scipy.spatial import cKDTree
from scipy.integrate import quad
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.join(HERE, '..', '..'); EXT = os.path.join(REPO, '_external_data', 'lgr1b')
SO = os.path.join(EXT, 'meet.so'); CS = os.path.join(HERE, 'meet.c')
if not os.path.exists(SO) or os.path.getmtime(SO) < os.path.getmtime(CS): subprocess.check_call(['/usr/bin/clang', '-O2', '-shared', '-o', SO, CS])
CL = C.CDLL(SO)
KPC, GYR, MS = 3.0856776e19, 3.15576e16, 1.98841e30
G = 6.6743e-11 * MS * 1e12 / KPC ** 3 * GYR ** 2; VK = GYR / KPC * 1e3        # 1 km/s in kpc/Gyr
A0 = {f: a * GYR ** 2 / KPC for f, a in (('canonical', 9.3603e-11), ('alt', 1.1312e-10))}
h = .674; H0 = 100 * h / KPC * GYR; Ob = .0224 / h ** 2; Om = 6.41 * Ob; OL = 1 - Om; RC = 3 * H0 ** 2 / (8 * np.pi * G); FC = 5.41 / 6.41; RHO = RC * Om
H = lambda z: H0 * np.sqrt(Om * (1 + z) ** 3 + OL)
age = lambda z: 2 / (3 * H0 * np.sqrt(OL)) * np.arcsinh(np.sqrt(OL / Om) * (1 + z) ** -1.5)
zof = lambda t: (np.sinh(1.5 * H0 * np.sqrt(OL) * t) / np.sqrt(OL / Om)) ** (-2 / 3) - 1
grow = lambda z: H(z) / H0 * quad(lambda a: (a * H(1 / a - 1) / H0) ** -3, 0, 1 / (1 + z))[0]
RATE = 200 * 2.0891e-10 * 1e12 * 200 * VK                                     # k x 200 km/s, kpc^3/Gyr per 1e12 Msun
WB = 800 * VK; ZOBS = .02; Y0 = .08; EPS = .003
RAD = np.array([50, 100, 150, 200, 300, 500, 700, 1000.]); Klaw = lambda b: 2 * b / (b + np.sqrt(b * b + 4 * b))

# ---------- the two bodies and the groups (as GWP1, GWP13B)
_s = open(os.path.join(REPO, 'closure_2026_11_06', 'QX5_cluster_terms', 'qx5.py')).read(); _Q = dict(os=os, DATA=os.path.join(REPO, 'real_research', 'data')); exec(_s[_s.index('def groups():'):_s.index('XC, SP, EL, LE, GR = ')], _Q)
GR = sorted(_Q['groups'](), key=lambda g: g['M5']); gm = lambda x: float(np.exp(np.mean(np.log(x))))
def body(st):
    r1, r2 = gm([g['R25'] for g in GR]), gm([g['R5'] for g in GR]); m1, m2 = [gm([g['pts'][k]['M_gas'] for g in GR]) * st / 1e12 for k in (0, -1)]; s = np.log(m2 / m1) / np.log(r2 / r1)
    return dict(st=st, Mt=m2 * 2000 / r2, r2=r2, s=s, f=lambda u: np.where(u <= r2, (np.maximum(u, 1e-9) / r2) ** s, u / r2) * r2 / 2000)
def miss(foot, q, st, less=1.):
    a, d = A0[foot], []
    for g in GR:
        for p in g['pts']:
            u = a * p['r_kpc'] ** 2 / G; b = p['M_gas'] * st / 1e12 / u
            d.append(np.log10(p['M_obs'] * less / 1e12 / u / (b + np.exp(np.interp(np.log(p['r_kpc']), np.log(RAD), np.log(np.maximum(q, 1e-3)))) * Klaw(b))))
    return float(np.mean(d))

# ---------- the push
def Epush(D, D0, e=EPS, xp=np):
    y = D0 / (1 - D0) if D0 < 1 else 1e30
    E = xp.maximum(D - D0, 0) / e; B = 1 + e - D; s = xp.sqrt(B * B + 4 * e * D)
    E2 = xp.where(B > 0, 2 * D / (xp.abs(B) + s), (s - B) / (2 * e)); return xp.where(E > y, E2, E)

SRC = """
uint i = thread_position_in_grid.x; float3 p = float3(T[4*i],T[4*i+1],T[4*i+2]); float e = T[4*i+3]; const device float4* X=(const device float4*)xm;
float3 a = 0, b = 0; int n = nn[0];
for (int j=0;j<n;j++){ float4 q=X[j]; float3 d=q.xyz-p; float k=rsqrt(dot(d,d)+e+s[2*j]); k=k*k*k; d*=k; a+=q.w*d; b+=s[2*j+1]*d; }
o[6*i]=a.x;o[6*i+1]=a.y;o[6*i+2]=a.z;o[6*i+3]=b.x;o[6*i+4]=b.y;o[6*i+5]=b.z;
"""
KER = mx.fast.metal_kernel(name='lgr1b', input_names=['T', 'xm', 's', 'nn'], output_names=['o'], source=SRC)
def pull(xt, et, x, m, mc, eps, c):
    """pull of all sources, and of the calm ones alone, at xt. eps per source, et per target: softening^2 = half the sum of both squares"""
    X = mx.array(np.c_[x - c, m].astype(np.float32)); S = mx.array(np.c_[.5 * eps ** 2, mc].astype(np.float32)); n = mx.array([len(x)], dtype=mx.int32); A = []
    T = np.c_[xt - c, .5 * np.broadcast_to(et, len(xt)) ** 2].astype(np.float32)
    for i in range(0, len(T), 8192):
        t = T[i:i + 8192]; o = KER(inputs=[mx.array(t), X, S, n], grid=(len(t), 1, 1), threadgroup=(min(64, len(t)), 1, 1), output_shapes=[(len(t), 6)], output_dtypes=[mx.float32])[0]; mx.async_eval(o); A.append(o)
    A = [np.array(o) for o in A]
    A = G * np.concatenate(A).astype(float); return A[:, :3], A[:, 3:]

# ---------- nested meshes: C (the part of P that is no gradient) and the depth y
NM, NL, SM = 96, 7, 1.
class Mesh:
    def __init__(s, cell=6.):
        s.cell = cell; N = NM; s.K = {}
        for n in (N, 2 * N):
            k = 2 * np.pi * np.fft.fftfreq(n); kz = 2 * np.pi * np.fft.rfftfreq(n); kx, ky, kq = np.meshgrid(k, k, kz, indexing='ij'); k2 = kx ** 2 + ky ** 2 + kq ** 2; k0 = lambda a: np.where(np.isclose(np.abs(a), np.pi), 0, a); f = lambda w: np.exp(-k2 * w * w); i2 = np.where(k2 > 0, 1 / np.where(k2 > 0, k2, 1), 0)
            F = f(SM) - f(2 * SM) if n == N else f(SM); s.K[n] = [mx.array(q.astype(np.float32)) for q in (k0(kx), k0(ky), k0(kq), F, F * i2, 1 / (np.sinc(kx / 2 / np.pi) * np.sinc(ky / 2 / np.pi) * np.sinc(kq / 2 / np.pi)) ** 2, f(2 * SM), f(2 * SM) * i2)]
        g = np.minimum(np.arange(2 * N), 2 * N - np.arange(2 * N)).astype(float); r = np.sqrt(g[:, None, None] ** 2 + g[None, :, None] ** 2 + g[None, None, :] ** 2)
        from scipy.special import erf
        gr = np.where(r > 0, erf(r / (2 * SM)) / np.where(r > 0, r, 1), 1 / (SM * np.sqrt(np.pi))) / (4 * np.pi); s.green = mx.fft.rfftn(mx.array(gr.astype(np.float32)))   # solves -lap u = source, cells of 1
        i = (np.arange(N) - N / 2 + .5) / 2 + N / 2 - .5; s.lo = mx.array(np.floor(i).astype(np.int32)); s.fr = mx.array((i - np.floor(i)).astype(np.float32))
        u = np.arange(N) - N / 2 + .5; q = np.abs(u) < N / 4; s.inn = mx.array((q[:, None, None] & q[None, :, None] & q[None, None, :]).astype(np.float32)); s.u = mx.array(u.astype(np.float32))
    def up(s, a):                                  # a field of the coarser mesh on the finer one
        for ax in range(3):
            f = s.fr.reshape([-1 if q == ax else 1 for q in range(3)]); w = (-f * (f - 1) * (f - 2) / 6, (f + 1) * (f - 1) * (f - 2) / 2, -(f + 1) * f * (f - 2) / 2, (f + 1) * f * (f - 1) / 6)
            a = sum(mx.take(a, s.lo + j - 1, axis=ax) * w[j] for j in range(4))
        return a
    def deposit(s, x, m, hh):
        N = NM; u = x / hh + N / 2 - .5; ok = ((u > 0) & (u < N - 1)).all(1); u = u[ok]; w = m[ok]; i = u.astype(np.int64); f = u - i; o = np.zeros(N ** 3)
        for a in (0, 1):
            for b in (0, 1):
                for c in (0, 1): o += np.bincount((i[:, 0] + a) * N * N + (i[:, 1] + b) * N + i[:, 2] + c, w * np.abs(1 - a - f[:, 0]) * np.abs(1 - b - f[:, 1]) * np.abs(1 - c - f[:, 2]), N ** 3)
        return mx.array((o / hh ** 3).reshape(N, N, N).astype(np.float32))
    def solve(s, x, m, cen, a0, D0, mean, Rball, cell=None):
        """x, m: calm points; mean: 4 pi G/3 x mean cold density; no push beyond Rball from the middle"""
        s.cell = cell or s.cell; s.cen = np.array(cen); N = NM; s.Y, s.Cf = [None] * NL, [None] * NL; gt = P = None
        for l in range(NL - 1, -1, -1):
            hh = s.cell * 2 ** l; top = l == NL - 1; n = 2 * N if top else N; kx, ky, kz, F, F2, cic, Fc, Fc2 = s.K[n]; kk = (kx, ky, kz); pad = lambda a: mx.pad(a, [(0, N)] * 3) if top else a; cut = lambda a: a[:N, :N, :N]
            inv = lambda a: cut(mx.fft.irfftn(a, s=(n, n, n), axes=(0, 1, 2))); f = cic * mx.fft.rfftn(pad(s.deposit(x - s.cen, m, hh)))
            pk = -(4 * np.pi * G * hh * hh) * f * (s.green if top else F2)          # potential
            g = [inv(-1j * k * pk) / hh for k in kk]
            if not top: g = [s.up(a) + b * s.inn for a, b in zip(gt, g)]
            gt = g; X = [s.u.reshape([-1 if q == ax else 1 for q in range(3)]) * hh + float(s.cen[ax]) for ax in range(3)]
            q = [a + mean * b for a, b in zip(g, X)]; qq = mx.sqrt(q[0] ** 2 + q[1] ** 2 + q[2] ** 2) + 1e-20; E = a0 * Epush(qq / a0, D0, xp=mx) / qq
            if Rball: E = E * (X[0] ** 2 + X[1] ** 2 + X[2] ** 2 < Rball ** 2)
            P = [E * a for a in q]; p = [mx.fft.rfftn(pad(a)) for a in P]; dv = lambda p: 1j * (kx * p[0] + ky * p[1] + kz * p[2]); yk = -dv(p) * (s.green if top else F2); Fp = [F * a for a in p]      # lap y = div P
            if not top: d = [mx.fft.rfftn((a - s.up(b)) * s.inn) for a, b in zip(P, Pc)]; yk = yk - dv(d) * Fc2; Fp = [a + Fc * b for a, b in zip(Fp, d)]      # what the coarser mesh had not seen
            Pc = P; y = inv(yk) * hh; c = [inv(a - 1j * k * yk) for a, k in zip(Fp, kk)]
            if not top: y = s.up(s.Y[l + 1]) + y * s.inn; c = [s.up(a) + b * s.inn for a, b in zip(s.Cf[l + 1], c)]
            s.Y[l], s.Cf[l] = y, c
        mx.eval(s.Y, s.Cf); i, j = N // 4 - 2, N - N // 4 + 2; s.off = i; cu = lambda a: a[i:j, i:j, i:j]; s.Yn = [np.array(cu(a) if l < NL - 1 else a) for l, a in enumerate(s.Y)]; s.Cn = [np.stack([np.array(cu(b) if l < NL - 1 else b) for b in a], -1) for l, a in enumerate(s.Cf)]
    def level(s, d):
        r = np.abs(d).max(1) / s.cell / (NM / 4 - .5); return np.clip(np.ceil(np.log2(np.maximum(r, 1e-9))), 0, NL - 1).astype(int)
    def at(s, x, cen, what):
        """what: 'y' or 'c'; cen: where the meshes' middle is now"""
        d = x - cen; L = s.level(d); o = np.zeros((len(x), 3) if what == 'c' else len(x))
        for l in np.unique(L):
            q = np.where(L == l)[0]; A = (s.Cn if what == 'c' else s.Yn)[l]; u = np.clip(d[q] / (s.cell * 2 ** l) + NM / 2 - .5, 0, NM - 1.001); i = u.astype(int); f = u - i; i = i - (s.off if l < NL - 1 else 0); t = 0
            for a in (0, 1):
                for b in (0, 1):
                    for c in (0, 1):
                        w = np.abs(1 - a - f[:, 0]) * np.abs(1 - b - f[:, 1]) * np.abs(1 - c - f[:, 2]); v = A[i[:, 0] + a, i[:, 1] + b, i[:, 2] + c]; t = t + (w[:, None] * v if what == 'c' else w * v)
            o[q] = t
        return o

# ---------- the run
KMAX = 6; NT = 2 ** KMAX
class Run:
    """x, v, m: cold points first (nc), light ones before heavy ones; then ordinary. foot None: no push, no meetings."""
    def __init__(s, x, v, m, nc, t, B, foot=None, cosmo=True, bodym=None, eps=5., seed=1, meetings=True, mesh=True, k=1., wb=1., dtmax=.02, nohand=0, half=0, D0=None):
        s.x, s.v, s.m, s.nc, s.t, s.B = x.copy(), v.copy(), m.copy(), nc, t, B; s.a0 = A0[foot] if foot else None; s.cosmo, s.eps0, s.dtmax = cosmo, eps, dtmax; s.D0f = D0
        s.rng = np.random.default_rng(seed); s.meetings, s.usemesh = meetings and foot is not None, mesh; s.rate, s.wb = k * RATE, wb * WB; s.nohand, s.half, s.near = nohand, half, .8
        s.ml = m[0]; s.far = np.arange(len(m)) < nc; s.far &= m > 7 * np.unique(m[:nc])[-2] if len(np.unique(m[:nc])) > 1 else False; s.heavy = m > 1.5 * m[0]; s.heavy[nc:] = False; s.es = np.where(s.heavy, 2., 1.); s.es[:nc][s.far[:nc]] = 4.; s.es[nc:][m[nc:] > 1.5 * m[nc:].min(initial=1e30)] = 2.; s.calm = np.ones(nc, np.uint8); s.rho = np.full(nc, 1e30); s.tm = np.full(nc, t); s.led = np.zeros(6); s.n = 0; s.nact = 0; s.missed = 0
        s.xb, s.vb, s.mb = (np.zeros(3), np.zeros(3), bodym) if bodym else (None, None, 0.); s.id = np.arange(len(x)); s.cen = np.zeros(3); s.Mball = m.sum(); s.mesh = Mesh(); s.brk = []
        s.recen(); s.domesh(); s.acc_all()
    def z(s): return zof(s.t) if s.cosmo else 0.
    def fac(s): return min(1, 3 / (1 + s.z()))
    def Rb(s): return 2000. if not s.cosmo else 2000 * (max(s.mb, .01 * s.B['Mt']) / s.B['Mt']) ** (1 / 3) * (H(ZOBS) / H(s.z())) ** (2 / 3)
    def recen(s):
        if s.xb is not None: s.cen = s.xb.copy(); s.vcen = s.vb.copy(); return
        x = s.x[:s.nc][~s.heavy[:s.nc]]; v = s.v[:s.nc][~s.heavy[:s.nc]]
        if not len(x): x, v = s.x[:s.nc], s.v[:s.nc]
        r = 2 * np.sqrt((x ** 2).sum(1).mean()); c = np.zeros(3)
        while True:
            q = ((x - c) ** 2).sum(1) < r * r
            if q.sum() < 200: break
            c = x[q].mean(0); vc = v[q].mean(0); r *= .8
        s.cen, s.vcen = c, vc
    def D0(s): return s.D0f if s.D0f is not None else Y0 / (1 + Y0) * H(s.z()) / H0
    def meanc(s): return 4 * np.pi * G / 3 * RHO * FC * (1 + s.z()) ** 3 if s.cosmo else 0.
    def domesh(s):
        if s.a0 is None or not s.usemesh: return
        q = s.calm > 0; R = .95 * (3 * s.Mball / (4 * np.pi * RHO)) ** (1 / 3) / (1 + s.z()) if s.cosmo else None
        s.mesh.solve(s.x[:s.nc][q], s.m[:s.nc][q], s.cen, s.a0, s.D0(), s.meanc(), R, 6. * s.fac())
    def P(s, g, x):                                # the page's push, turned round: a0 E along g_c
        g = g + s.meanc() * x; q = np.sqrt((g * g).sum(1)) + 1e-30; return (s.a0 * Epush(q / s.a0, s.D0()) / q)[:, None] * g
    def mc(s): return np.r_[s.m[:s.nc] * s.calm, np.zeros(len(s.m) - s.nc)]
    def acc(s, i):
        """acceleration of the points i, their push, the size of their peculiar pull"""
        x = s.x[i]; e = s.eps0 * s.fac(); a, gc = pull(x, e * s.es[i], s.x, s.m, s.mc() if s.a0 else 0 * s.m, e * s.es, s.cen); p = np.zeros_like(a)
        if s.a0:
            q = np.where(i < s.nc)[0]; q = q[s.calm[i[q]] > 0]; p[q] = -s.P(gc[q], x[q])
            if s.usemesh: p[q] += s.mesh.at(x[q], s.cen, 'c')
        pec = a.copy()
        if s.xb is not None: f = s.fbody(x); a += f; pec += f
        if s.cosmo: a += OL * H0 ** 2 * x; pec += 4 * np.pi * G / 3 * RHO * (1 + s.z()) ** 3 * x
        return a, p, np.sqrt(((pec + p) ** 2).sum(1))
    def fbody(s, x):
        d = x - s.xb; r2 = (d * d).sum(1) + 25. * s.fac() ** 2; r = np.sqrt(r2); return -(G * s.mb * s.B['f'](np.minimum(r * 2000 / s.Rb(), 2000)) / (r2 * r))[:, None] * d
    def acc_body(s): s.ab = -(s.m[:, None] * s.fbody(s.x)).sum(0) / s.mb + (OL * H0 ** 2 * s.xb if s.cosmo else 0)
    def acc_all(s):
        s.a, s.p, s.pa = s.acc(np.arange(len(s.x)))
        if s.xb is not None: s.acc_body()
    def want(s, i, dt):                            # how often the large step is halved
        w = .25 * np.sqrt(s.eps0 * s.fac() * s.es[i] / (s.pa[i] + 1e-30)); r = np.where(i < s.nc, s.rho[np.minimum(i, s.nc - 1)], 0); w = np.where((r > 0) & (r < 1e29), np.minimum(w, .04 / np.sqrt(G * np.maximum(r, 1e-30))), w)
        return np.clip(np.ceil(np.log2(np.maximum(dt / w, 1e-9))), 0, KMAX).astype(int)
    def step(s, tend):
        s.recen(); s.domesh(); dt = min(s.dtmax, .02 * s.t if s.cosmo else 1); left = tend - s.t; dt = left / np.ceil(left / dt - 1e-9); n = len(s.x); al = np.arange(n); u = dt / NT
        per = NT >> s.want(al, dt); end = per.copy(); s.v += (.5 * u * per)[:, None] * (s.a + s.p); now = 0; t0 = s.t
        while now < NT:
            nx = int(end.min()); d = (nx - now) * u
            if s.xb is not None: s.vb = s.vb + .5 * d * s.ab; s.xb = s.xb + d * s.vb
            s.x += d * s.v; s.cen = s.cen + d * s.vcen if s.xb is None else s.xb.copy(); now = nx; s.t = t0 + now * u; i = np.where(end == now)[0]; s.nact += len(i)
            s.a[i], s.p[i], s.pa[i] = s.acc(i); s.v[i] += (.5 * u * per[i])[:, None] * (s.a[i] + s.p[i])
            if s.xb is not None: s.acc_body(); s.vb = s.vb + .5 * d * s.ab
            if s.meetings: s.meet(i, now == NT)
            if now < NT:
                w = np.minimum(per[i], NT >> s.want(i, dt)); w = np.where(now % (NT // 2) == 0, np.minimum(NT >> s.want(i, dt), NT // 2), w); per[i] = w; end[i] = now + w; s.v[i] += (.5 * u * w)[:, None] * (s.a[i] + s.p[i])
        if s.xb is not None and s.cosmo: s.join()
        s.n += 1
    # ----- meetings
    def meet(s, act, sync):
        full = sync and s.n % 5 == 0; act = act[act < s.nc]
        for hv in ((False, True) if full else (False,)):
            pool = np.where((s.heavy[:s.nc] == hv) & ~s.far[:s.nc] & (full | (s.rho > 1e-9)))[0]                       # 1000 Msun/kpc^3
            if len(pool) < 40: continue
            q = act[(s.heavy[act] == hv) & ~s.far[act]]
            if not full: q = q[s.rho[q] > 1e-9]
            if not full: q = q[s.rate * s.rho[q] * (s.t - s.tm[q]) > (.04 if sync else .1)]           # the rest wait; every fifth large step takes all
            if not len(q): continue
            X = s.x[pool]; d, nb = cKDTree(X).query(s.x[q], 33, workers=3); m = s.m[pool[0]]; s.rho[q] = 31 * m / (4 / 3 * np.pi * d[:, 32] ** 3)
            od = .5 * s.rate * s.rho[q] * (s.t - s.tm[q]); s.tm[q] = s.t; k = od.astype(int); k += s.rng.random(len(q)) < od - k; I = np.repeat(np.arange(len(q)), k)
            if not len(I): continue
            I = I[s.rng.permutation(len(I))]; J = pool[nb[I, 1 + s.rng.integers(0, 32, len(I))]]; I = q[I]; ok = s.calm[I] + s.calm[J] > 0; I, J = I[ok], J[ok]; s.collide(I, J)
    def collide(s, I, J):
        if not len(I): return
        Hz = H(s.z()) if s.cosmo else 0.; w = np.sqrt(((s.v[I] - s.v[J] - Hz * (s.x[I] - s.x[J])) ** 2).sum(1)); f = np.unique(np.r_[I, J][np.r_[w, w] > s.near * s.wb]); f = f[s.calm[f] > 0]; y = np.full(s.nc, np.nan)
        if len(f): y[f] = s.depth(f)
        r = np.unique(np.r_[I, J]); r = r[np.isnan(y[r]) & (s.calm[r] > 0)]; y[r] = np.maximum(s.mesh.at(s.x[r], s.cen, 'y'), 0) if s.usemesh and s.a0 else 0.
        c0 = s.calm.copy(); I, J = I.astype(np.int32), J.astype(np.int32); u = s.rng.random(2 * len(I)); br = np.zeros(len(I), np.int32); p = lambda a, t: a.ctypes.data_as(C.POINTER(t)); xc, vc = np.ascontiguousarray(s.x[:s.nc]), np.ascontiguousarray(s.v[:s.nc]); D = C.c_double
        CL.meet(len(I), p(I, C.c_int), p(J, C.c_int), p(xc, D), p(vc, D), p(s.calm, C.c_ubyte), p(y, D), D(Hz), D(s.wb), p(u, D), int(s.nohand), int(s.half), p(s.led, D), p(br, C.c_int))
        s.v[:s.nc] = vc; g = np.where(c0 != s.calm)[0]; s.p[g] = 0
        if len(g): s.brk.append(np.c_[np.full(len(g), s.t), np.sqrt(((s.x[g] - s.cen) ** 2).sum(1)), y[g]])
    def depth(s, i, xs=None):
        """y at calm points: mesh, three cells further out against g_c, and the direct line sum up to there"""
        x = s.x[i] if xs is None else xs; e = s.eps0 * s.fac(); mc = s.mc(); q = np.where(mc > 0)[0]; gc = lambda X: pull(X, e, s.x[q], s.m[q], mc[q], e * s.es[q], s.cen)[1]
        g = gc(x) + s.meanc() * x; n = -g / (np.sqrt((g * g).sum(1)) + 1e-30)[:, None]; L = 3 * s.mesh.cell * 2. ** s.mesh.level(x - s.cen); T, W = np.polynomial.legendre.leggauss(8); T, W = .5 * (T + 1), .5 * W
        X = (x[:, None] + (L[:, None] * T)[:, :, None] * n[:, None]).reshape(-1, 3); P = s.P(gc(X), X).reshape(len(x), 8, 3); line = -(P * n[:, None]).sum(2) @ W * L
        return np.maximum(line + s.mesh.at(x + L[:, None] * n, s.cen, 'y'), 0)
    def save(s, path, extra):
        import pickle; d = {k: v for k, v in s.__dict__.items() if k not in ('mesh', 'B')}; pickle.dump((d, extra), open(path + '.new', 'wb')); os.replace(path + '.new', path)
    def load(s, path):
        import pickle; d, extra = pickle.load(open(path, 'rb')); s.__dict__.update(d); return extra
    # ----- the body
    def join(s):
        q = s.nc + np.where(((s.x[s.nc:] - s.xb) ** 2).sum(1) < s.Rb() ** 2)[0]
        if len(q):
            mq = s.m[q].sum(); s.vb = (s.vb * s.mb + (s.m[q, None] * s.v[q]).sum(0)) / (s.mb + mq); s.mb += mq; s.drop(q)
    def drop(s, q):
        k = np.ones(len(s.x), bool); k[q] = False
        for a in ('x', 'v', 'm', 'a', 'p', 'pa', 'es', 'heavy', 'far', 'id'): setattr(s, a, getattr(s, a)[k])
    def startbody(s, link):
        q, _ = lumps(s, link)[0]; X = s.x[q]; T = cKDTree(X); d = T.sparse_distance_matrix(T, 200., output_type='coo_matrix') if len(X) < 4000 else None
        if d is not None: w = np.bincount(d.row, (1 - d.data ** 2 / 4e4) ** 2, len(X))
        else: w = np.concatenate([(np.maximum(1 - ((X[i:i + 500, None] - X[None]) ** 2).sum(2) / 4e4, 0) ** 2).sum(1) for i in range(0, len(X), 500)])
        s.xb, s.vb, s.mb = X[w.argmax()].copy(), np.zeros(3), 0.; o = ((s.x[s.nc:] - s.xb) ** 2).sum(1)
        if o.min() > s.Rb() ** 2: i = s.nc + int(o.argmin()); s.mb = s.m[i]; s.vb = s.v[i].copy(); s.drop(np.array([i]))
        s.join(); s.recen(); s.domesh(); s.acc_all()
    # ----- reading
    def read(s, c, R=RAD):
        """calm, free and ordinary mass inside R round c; share of the cold mass there in heavy points"""
        r = np.sqrt(((s.x - c) ** 2).sum(1)); w = lambda q, m: np.array([m[q < y].sum() for y in R]); n = s.nc; rc, mc = r[:n], s.m[:n]; k = s.calm > 0
        return np.array([w(rc[k], mc[k]), w(rc[~k], mc[~k]), w(r[n:], s.m[n:]) + s.bodyin(R, np.sqrt(((c - s.xb) ** 2).sum())), w(rc[s.heavy[:n]], mc[s.heavy[:n]])])
    def bodyin(s, R, d):
        Rb = s.Rb(); R = np.asarray(R, float)
        if d < 1e-6: return s.mb * s.B['f'](np.minimum(R * 2000 / Rb, 2000))
        u = np.r_[0, np.geomspace(.5, 2000, 2000)]; r = .5 * (u[1:] + u[:-1]) * Rb / 2000; w = np.diff(s.B['f'](u)); return s.mb * np.array([(w * np.clip((q * q - (r - d) ** 2) / (4 * r * d), 0, 1)).sum() for q in R])
    def densest(s):
        x = s.x[:s.nc]; q = ((x - s.xb) ** 2).sum(1) < 600. ** 2; X, M = x[q], s.m[:s.nc][q]
        if len(X) < 10: return s.xb.copy()
        T = cKDTree(X); c = X[((X - s.xb) ** 2).sum(1) < 500. ** 2]; c = c[::max(1, len(c) // 4000)]; w = np.array([M[j].sum() for j in T.query_ball_point(c, 100.)]); p = c[w.argmax()]
        for _ in range(5): j = T.query_ball_point(p, 100.); p = (M[j, None] * X[j]).sum(0) / M[j].sum()
        return p

def lumps(s, link):
    """friends of friends of the light cold points: list of (points, mass), largest first"""
    from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components
    q = np.where(s.m[:s.nc] < 1.5 * s.ml)[0]; p = cKDTree(s.x[q]).query_pairs(link, output_type='ndarray'); lab = connected_components(coo_matrix((np.ones(len(p), np.int8), (p[:, 0], p[:, 1])), shape=(len(q),) * 2), directed=False)[1]
    n = np.bincount(lab); o = np.argsort(-n)[:200]; return [(q[lab == k], n[k] * s.ml) for k in o if n[k] >= 10]

# ---------- starts
HIST = float(os.environ.get('HIST', .4)); TH = np.linspace(1e-3, np.pi, 400001); DL = .6 * (.75 * (TH - np.sin(TH))) ** (2 / 3)
def shell(M, dlin, t):
    th = np.interp(dlin, DL, TH); b = t / (th - np.sin(th)); A = np.cbrt(G * M * b * b); return A * (1 - np.cos(th)), A / b * np.sin(th) / (1 - np.cos(th))
NG = 128; box = lambda B: 81000. * (B['Mt'] / 144.) ** (1 / 3); top = lambda y: 3 * (np.sin(y) - y * np.cos(y)) / y ** 3
def spectrum():
    w, wb = Om * h * h, Ob * h * h; f = wb / w; s = 44.5 * np.log(9.83 / w) / np.sqrt(1 + 10 * wb ** .75); al = 1 - .328 * np.log(431 * w) * f + .38 * np.log(22.3 * w) * f * f
    def raw(k):
        kM = np.asarray(k) * 1e3; ge = Om * h * (al + (1 - al) / (1 + (.43 * kM * s) ** 4)); q = kM / h * (2.7255 / 2.7) ** 2 / ge; L = np.log(2 * np.e + 1.8 * q); return kM ** .965 * (L / (L + (14.2 + 731 / (1 + 62.5 * q)) * q * q)) ** 2
    u = np.linspace(np.log(1e-8), np.log(.05), 60001); k = np.exp(u); s2 = np.trapezoid(k ** 3 * raw(k) * top(k * 8000 / h) ** 2, u) / (2 * np.pi ** 2) if hasattr(np, 'trapezoid') else np.trapz(k ** 3 * raw(k) * top(k * 8000 / h) ** 2, u) / (2 * np.pi ** 2)
    return lambda k: .81 ** 2 / s2 * raw(k)
def field(seed, B):
    L = box(B); d1 = L / NG; M0 = 6.41 * B['Mt']; k = 2 * np.pi * np.fft.fftfreq(NG, d1); kr = 2 * np.pi * np.fft.rfftfreq(NG, d1); kx, ky, kz = k[:, None, None], k[None, :, None], kr[None, None, :]
    k2 = kx ** 2 + ky ** 2 + kz ** 2; k2[0, 0, 0] = 1; kk = np.sqrt(k2); P = spectrum()(kk); P[0, 0, 0] = 0; nq = NG // 2; P[nq] = 0; P[:, nq] = 0; P[:, :, nq] = 0
    d = np.fft.rfftn(np.random.default_rng(seed).standard_normal((NG,) * 3)) * np.sqrt(P / d1 ** 3); mu = np.full(kr.shape, 2.); mu[0] = 1; ph = np.exp(1j * (kx + ky + kz) * (NG / 2 - .5) * d1)
    W = [top(kk * (3 * m / (4 * np.pi * RHO)) ** (1 / 3)) for m in (M0, M0 / 8)]; mean = lambda f: np.array([(mu * (f * ph).real * w).sum() / NG ** 3 for w in W]); CC = np.array([[(mu * P * a * b).sum() for b in W] for a in W]) / L ** 3
    Dz = grow(ZOBS) / grow(0); want = np.array([1.686, 1.686 * 8 ** .25]) / Dz; old = mean(d); lam = np.linalg.solve(CC, want - old); d = d + P / d1 ** 3 * np.conj(ph) * (lam[0] * W[0] + lam[1] * W[1])
    psi = np.stack([np.fft.irfftn(1j * q / k2 * d, (NG,) * 3, axes=(0, 1, 2)) for q in (kx, ky, kz)], -1); return psi, dict(before=old * Dz, after=mean(d) * Dz, sigma=np.sqrt(np.diag(CC)) * Dz)
def places(B):
    n = NG // 2; g = (np.arange(NG) - NG / 2 + .5) * box(B) / NG; q = np.stack(np.meshgrid(g, g, g, indexing='ij'), -1); bl = lambda y: y.reshape(n, 2, n, 2, n, 2, -1).mean((1, 3, 5)); qb = bl(q)
    return q, qb, np.sqrt((qb ** 2).sum(-1)) < (3 * 6 * 6.41 * B['Mt'] / (4 * np.pi * RHO)) ** (1 / 3), bl
def begin(seed, B, fine=None):
    """fine: blocks (64^3, true or false) with eight light cold points; None: the coarse start, one cold point per block"""
    psi, info = field(seed, B) if seed else (None, dict(after='round')); q, qb, keep, bl = places(B); psi = np.zeros_like(q) if psi is None else psi; pb = bl(psi); m = RHO * (box(B) / NG) ** 3; z = 30.; a = 1 / 31.; D = grow(z) / grow(0); f = (Om * 31 ** 3 * H0 ** 2 / H(z) ** 2) ** .55
    n4 = NG // 4; b4 = lambda y: y.reshape(n4, 2, n4, 2, n4, 2, -1).mean((1, 3, 5)); q4, p4 = b4(qb), b4(pb); rr = lambda u: (3 * u * 6.41 * B['Mt'] / (4 * np.pi * RHO)) ** (1 / 3); r4 = np.sqrt((q4 ** 2).sum(-1)); has = np.zeros_like(r4, bool) if fine is None else fine.reshape(n4, 2, n4, 2, n4, 2).any((1, 3, 5)); far = (r4 >= rr(3)) & (r4 < rr(6)) & ~has; keep = ((r4 < rr(3)) | (has & (r4 < rr(6)))).repeat(2, 0).repeat(2, 1).repeat(2, 2)
    fi = np.zeros_like(keep) if fine is None else fine & keep; info['lost'] = 0 if fine is None else int((fine & ~keep).sum()); o = keep & ~fi; ff = fi.repeat(2, 0).repeat(2, 1).repeat(2, 2); Q = np.concatenate([q[ff], qb[o], q4[far], qb[keep], q4[far]]); S = np.concatenate([psi[ff], pb[o], p4[far], pb[keep], p4[far]]); nv = int(far.sum()); info['keep'] = keep; nf, no, nk = int(ff.sum()), int(o.sum()), int(keep.sum())
    if not seed:                                   # the smooth round start of TCL2, history 0.4 (or as given by HIST), no lumps, no sideways motion
        qr = np.sqrt((Q ** 2).sum(1)); Mq = 4 * np.pi / 3 * RHO * qr ** 3; r_, v_ = shell(Mq, 1.686 * grow(30) / grow(ZOBS) * np.maximum(Mq / (6.41 * B['Mt']), .02) ** -HIST, age(30.)); S = None
    ms = np.r_[np.full(nf, m * FC), np.full(no, 8 * m * FC), np.full(nv, 64 * m * FC), np.full(nk, 8 * m * (1 - FC)), np.full(nv, 64 * m * (1 - FC))]; x = a * (Q + D * S) if seed else Q / qr[:, None] * r_[:, None]; v = H(z) * x + a * f * H(z) * D * S if seed else Q / qr[:, None] * v_[:, None]; info.update(m=m, nfine=nf, nheavy=no, nfar=nv, nord=nk + nv)
    return x, v, ms, nf + no + nv, age(z), info
END = 'LGR1B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'
