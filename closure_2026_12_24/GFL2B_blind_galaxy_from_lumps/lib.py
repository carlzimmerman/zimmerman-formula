"""GFL2B: a lone galaxy out of lumps, blind second program. See PLAN.md. Units: kpc, Gyr, 1e12 Msun. Parts of LGR1B's lib.py (spectrum, order of steps, direct sum) are taken over and changed."""
import os, sys, time, subprocess, pickle, ctypes as C
sys.dont_write_bytecode = True
for q in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ.setdefault(q, '1')
import numpy as np, mlx.core as mx
from scipy.spatial import cKDTree
from scipy.integrate import quad
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
import field as F
from field import Epush
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.join(HERE, '..', '..'); EXT = os.path.join(REPO, '_external_data', 'gfl2b')
SO, CS = os.path.join(EXT, 'pair.so'), os.path.join(HERE, 'pair.c')
if not os.path.exists(SO) or os.path.getmtime(SO) < os.path.getmtime(CS): _t = SO + str(os.getpid()); subprocess.check_call(['/usr/bin/clang', '-O2', '-shared', '-o', _t, CS]); os.replace(_t, SO)
CL = C.CDLL(SO); END = 'GFL2B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 FITTED; footings never pooled'
KPC, GYR, MS = 3.0856776e19, 3.15576e16, 1.98841e30
G = 6.6743e-11 * MS * 1e12 / KPC ** 3 * GYR ** 2; VK = GYR / KPC * 1e3        # VK: 1 km/s in kpc/Gyr
A0 = {f: a * GYR ** 2 / KPC for f, a in (('canonical', 9.3603e-11), ('alt', 1.1312e-10))}
h = .674; H0 = 100 * h / KPC * GYR; Ob = .0224 / h ** 2; Om = 6.41 * Ob; OL = 1 - Om; RC = 3 * H0 ** 2 / (8 * np.pi * G); FC = 5.41 / 6.41; RHO = RC * Om
H = lambda z: H0 * np.sqrt(Om * (1 + z) ** 3 + OL)
age = lambda z: 2 / (3 * H0 * np.sqrt(OL)) * np.arcsinh(np.sqrt(OL / Om) * (1 + z) ** -1.5)
zof = lambda t: (np.sinh(1.5 * H0 * np.sqrt(OL) * t) / np.sqrt(OL / Om)) ** (-2 / 3) - 1
grow = lambda z: H(z) / H0 * quad(lambda a: (a * H(1 / a - 1) / H0) ** -3, 0, 1 / (1 + z))[0]
RATE = 500 * 2.0891e-10 * 1e12 * 200 * VK; WB = 900 * VK; QL = .15; Y0 = .08; D00 = Y0 / (1 + Y0)
MB, AH = .1, 8 / (1 + np.sqrt(2.)); T1, T2 = 2.25, 3.75                        # ball of ordinary matter; when the galaxy gathers
ball = lambda r: MB * (r / (r + AH)) ** 2
ramp = lambda t: float(np.clip((t - T1) / (T2 - T1), 0, 1) ** 2 * (3 - 2 * np.clip((t - T1) / (T2 - T1), 0, 1)))
law = lambda y: .5 * (y + np.sqrt(y * y + 4 * y))                                # the law's pull over a0; y: ordinary pull over a0
def edge(foot):
    R = 1.
    for _ in range(300): R = np.sqrt(G * ball(R) / (A0[foot] * Y0 ** 2 / (1 + Y0)))
    return R
REDGE = {f: edge(f) for f in A0}; vote_r = lambda f: np.array([10, 15, 20, 30, 40, 50, 60, REDGE[f] / 2, REDGE[f]])
RAD = np.unique(np.r_[5, 7, np.concatenate([vote_r(f) for f in A0]), 100, 120, 155, 200, 300, 500])
def dmiss(foot, r, M): return np.log10(G * (ball(r) + M) / (A0[foot] * r * r) / law(G * ball(r) / (A0[foot] * r * r)))

# ---------- direct sums on the graphics processor
KER = mx.fast.metal_kernel(name='gfl2b4', input_names=['T', 'xm', 'cl', 'nc'], output_names=['o'], source="""
uint i=thread_position_in_grid.x; float3 p=float3(T[4*i],T[4*i+1],T[4*i+2]); float e0=T[4*i+3]; const device float4* X=(const device float4*)xm; float3 a=0; int j=0;
for(int c=0;c<nc[0];c++){ float e=e0+cl[2*c+1]; int J=int(cl[2*c]);
 for(;j+3<J;j+=4){ float4 q0=X[j],q1=X[j+1],q2=X[j+2],q3=X[j+3]; float4 dx=float4(q0.x,q1.x,q2.x,q3.x)-p.x,dy=float4(q0.y,q1.y,q2.y,q3.y)-p.y,dz=float4(q0.z,q1.z,q2.z,q3.z)-p.z; float4 k=fast::rsqrt(dx*dx+dy*dy+dz*dz+e); k=k*k*k*float4(q0.w,q1.w,q2.w,q3.w); a+=float3(dot(k,dx),dot(k,dy),dot(k,dz)); }
 for(;j<J;j++){ float4 q=X[j]; float3 d=q.xyz-p; float k=fast::rsqrt(dot(d,d)+e); a+=(q.w*k*k*k)*d; } }
o[3*i]=a.x;o[3*i+1]=a.y;o[3*i+2]=a.z;
""")
def _pack(x, m, eps, c):
    """four sources at a time; sources stand in runs of one softening each"""
    if len(x) < 16: k = 16 - len(x); x, m, eps = np.r_[x, np.zeros((k, 3)) + c], np.r_[m, np.zeros(k)], np.r_[np.broadcast_to(eps, len(m)), np.ones(k)]      # very short lists are handed over in another way
    A = np.empty((len(x), 4), np.float32); A[:, :3] = x - c; A[:, 3] = m; eps = np.broadcast_to(eps, len(x)); e = np.r_[np.flatnonzero(np.diff(eps)) + 1, len(x)]; cl = np.zeros((max(len(e), 8), 2), np.float32); cl[:len(e), 0] = e; cl[:len(e), 1] = .5 * eps[e - 1] ** 2; return mx.array(A), mx.array(cl.ravel()), mx.array([len(e)], dtype=mx.int32)
class Sources:
    def __init__(s, x, m, mc, eps, c):
        """mc: calm charge. What is not calm is summed once more and taken off"""
        s.X, s.cl, s.n = _pack(x, m, eps, c); s.c = c; f = np.flatnonzero(mc != m) if (mc > 0).any() else []; s.free = _pack(x[f], m[f], np.broadcast_to(eps, len(x))[f], c) if len(f) else None
    def onball(s, xb):
        """pull of all points on the ball, per unit of its mass: the counterpart of Run.fball"""
        d = s.X[:, :3] - mx.array((xb - s.c).astype(np.float32)); r = mx.sqrt((d * d).sum(1)); return np.array(((s.X[:, 3] / ((r + AH) ** 2 * mx.sqrt(r * r + .01)))[:, None] * d).sum(0)).astype(float) * G
    def pull(s, xt, et, chunk=8192):
        """pull of everything and of the calm charge alone; softening^2 is half the sum of both squares"""
        T = np.empty((len(xt), 4), np.float32); T[:, :3] = xt - s.c; T[:, 3] = .5 * np.broadcast_to(et, len(xt)) ** 2; R = []
        for S in ((s.X, s.cl, s.n), s.free):
            if S is None: R.append(0.); continue
            A = []
            for i in range(0, len(T), chunk): t = T[i:i + chunk]; o = KER(inputs=[mx.array(t), *S], grid=(len(t), 1, 1), threadgroup=(min(256, len(t)), 1, 1), output_shapes=[(len(t), 3)], output_dtypes=[mx.float32])[0]; mx.async_eval(o); A.append(o)
            R.append(G * np.concatenate([np.array(o) for o in A]).astype(float))
        return R[0], R[0] - R[1]

# ---------- cubes of nodes on which the field equation is solved, one for each big body of pushed charge
_GR = {}
def greens(N):
    """the pull of a point spread over a cell (as wide as half a cell), on a mesh twice as wide, so that nothing comes round from the other side"""
    if N not in _GR:
        g = np.minimum(np.arange(2 * N), 2 * N - np.arange(2 * N)).astype(float); sg = np.where(np.arange(2 * N) < N, 1, -1) * g; r2 = g[:, None, None] ** 2 + g[None, :, None] ** 2 + g[None, None, :] ** 2 + .25; k = r2 ** -1.5
        o = []
        for ax in range(3): u = sg.copy(); u[N] = 0; o.append(mx.fft.rfftn(mx.array((-u.reshape([-1 if q == ax else 1 for q in range(3)]) * k).astype(np.float32))))
        _GR[N] = o
    return _GR[N]
def cic(x, m, N):
    """x in cells, node 0 at 0; all inside"""
    i = np.floor(x).astype(np.int64); f = x - i; o = np.zeros(N ** 3)
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1): o += np.bincount((i[:, 0] + a) * N * N + (i[:, 1] + b) * N + i[:, 2] + c, m * np.abs(1 - a - f[:, 0]) * np.abs(1 - b - f[:, 1]) * np.abs(1 - c - f[:, 2]), N ** 3)
    return o.reshape(N, N, N)
def read3(A, u):
    """A: N^3 x 3, straight between nodes"""
    i = np.clip(np.floor(u).astype(int), 0, A.shape[0] - 2); f = u - i; o = 0.
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1): o = o + (np.abs(1 - a - f[:, 0]) * np.abs(1 - b - f[:, 1]) * np.abs(1 - c - f[:, 2]))[:, None] * A[i[:, 0] + a, i[:, 1] + b, i[:, 2] + c]
    return o
class Cube:
    def __init__(s, c, hw, N): s.c, s.hw, s.N, s.d, s.v = np.array(c), hw, N, 2 * hw / N, np.zeros(3); s.w = None; s.err = 0; s.n = 0
    def nodes(s, x): return (x - s.c) / s.d + s.N / 2 - .5
    def fill(s, x, m, mean, a0, thr, tol, nmax, start=None):
        """x, m: calm charge. mean: 4 pi G/3 x mean density. Pull on the nodes: charge in the cube by waves, softened by half a cell; charge outside by direct sum on a coarse set of nodes"""
        a0, thr = float(a0), float(thr); N = s.N; u = s.nodes(x); q = ((u > 0) & (u < N - 1.0001)).all(1); f = mx.fft.rfftn(mx.pad(mx.array(cic(u[q], m[q], N).astype(np.float32)), [(0, N)] * 3)); g = [float(G / s.d ** 2) * mx.fft.irfftn(f * k, s=(2 * N,) * 3, axes=(0, 1, 2))[:N, :N, :N] for k in greens(N)]
        e = (np.arange(N) - N / 2 + .5) * s.d; n = 17; t = np.linspace(e[0], e[-1], n); T = np.stack(np.meshgrid(t, t, t, indexing='ij'), -1).reshape(-1, 3) + s.c; o = Sources(x[~q], m[~q], 0 * m[~q], np.full((~q).sum(), 2 * (t[1] - t[0])), s.c).pull(T, 0.)[0].reshape(n, n, n, 3) if (~q).any() else np.zeros((n, n, n, 3))
        p = (e - t[0]) / (t[1] - t[0]); i = np.clip(p.astype(int), 0, n - 2); w = p - i
        for ax in range(3): W = w.reshape([-1 if k == ax else 1 for k in range(4)]); o = np.take(o, i, ax) * (1 - W) + np.take(o, i + 1, ax) * W
        X = [e.reshape([-1 if k == ax else 1 for k in range(3)]) + s.c[ax] for ax in range(3)]
        D = [-(a + mx.array((o[..., k] + mean * X[k]).astype(np.float32))) / a0 for k, a in enumerate(g)]
        if start is not None: w = start
        else: w = None
        s.early = thr > EARLY; hh, s.w, s.n, s.err = F.solve(D, thr, w, tol=tol, nmax=nmax); r = mx.sqrt(D[0] ** 2 + D[1] ** 2 + D[2] ** 2) + 1e-12; E = Epush(r, thr, xp=mx) / r
        s.dh = np.stack([np.array(a - b) for a, b in zip(s.w[0], D)], -1) if s.early else a0 * np.stack([np.array(a - E * b) for a, b in zip(hh, D)], -1); return s
    def at(s, x): return read3(s.dh, s.nodes(x))
    def inside(s, x): return (np.abs(x - s.c) < s.hw - s.d).all(1)

# ---------- the run
KMAX = 6; NT = 2 ** KMAX; STIFF = .4; EARLY = .4
class Run:
    """x, v, m: cold points only, light ones first. foot None: ordinary halo, no push, no meetings.
    solver True: the field equation; False: the stand-in with each body's mean push taken off."""
    def __init__(s, x, v, m, t, foot=None, cosmo=True, eps=1.5, seed=1, ballat=None, gather=True, solver=True, push=True, meet=True, dtmax=.05, turn=0., one=0):
        s.x, s.v, s.m, s.t = x.copy(), v.copy(), m.copy(), t; s.n0 = len(m); s.foot = foot; s.a0 = A0[foot] if foot and push else None; s.cosmo, s.eps0, s.dtmax, s.gather, s.solver = cosmo, eps, dtmax, gather, solver
        s.rng = np.random.default_rng(seed); s.meetings = meet and foot is not None; s.ml = m[0]; s.light = m < 1.5 * m[0]; s.nl = int(s.light.sum()); assert s.light[:s.nl].all(); s.es = np.minimum(4, np.round((m / m[0]) ** (1 / 3))); s.one = one
        s.calm = np.ones(len(m), np.uint8); s.rho = np.zeros(s.nl); s.tm = np.full(s.nl, t); s.led = np.zeros(6); s.cnt = np.zeros(4); s.last = None; s.n = s.nact = 0; s.brk = []; s.turn = turn; s.st = np.zeros(len(m), bool); s.say = {}
        s.xb = s.vb = None; s.cubes = []; s.lab = None; s.off = np.zeros((1, 3)); s.R0 = .92 * (3 * m.sum() / FC / (4 * np.pi * RHO)) ** (1 / 3); s.cen = np.zeros(3)
        if ballat is not None: s.xb, s.vb = np.array(ballat, float), np.zeros(3); s.ab = np.zeros(3)
        s.forces()
    z = lambda s: zof(s.t) if s.cosmo else 0.
    fac = lambda s: min(1, 3 / (1 + s.z()))
    wt = lambda s: ramp(s.t) if s.gather else 1.
    thr = lambda s: D00 * H(s.z()) / H0 if s.cosmo else D00
    meanc = lambda s: 4 * np.pi * G / 3 * RHO * FC * (1 + s.z()) ** 3 if s.cosmo else 0.
    def fball(s, x): d = x - s.xb; r = np.sqrt((d * d).sum(1)); return -(G * MB / ((r + AH) ** 2 * np.sqrt(r * r + .01)))[:, None] * d
    def standin(s, gc, x): D = -(gc + s.meanc() * x) / s.a0; r = np.sqrt((D * D).sum(1)) + 1e-30; return (s.a0 * Epush(r, s.thr()) / r)[:, None] * D
    def acc(s, i):
        x = s.x[i]; e = s.eps0 * s.fac(); w = s.wt(); S = s.src = Sources(s.x, s.m, s.m * s.calm, e * s.es, s.cen); a, gc = S.pull(x, e * s.es[i]); a *= 1 + (1 - w) / 5.41; pec = a.copy()
        if s.cosmo: q = 4 * np.pi * G / 3 * RHO * (1 + s.z()) ** 3; a += (OL * H0 ** 2 - w * (1 - FC) * q) * x; pec += (1 - w * (1 - FC)) * q * x
        if s.xb is not None and w > 0: f = w * s.fball(x); a += f; pec += f
        p = np.zeros_like(a)
        if s.a0:
            k = s.calm[i] > 0
            if s.cosmo: k &= (x * x).sum(1) < (s.R0 / (1 + s.z())) ** 2
            p[k] = s.standin(gc[k], x[k]); s.Dp[i] = -(gc + s.meanc() * x) / s.a0; s.slope[i] = s.stiff(np.sqrt(((gc + s.meanc() * x) ** 2).sum(1)) / s.a0) * k; s.pushed[i] = (p != 0).any(1); k = np.where(k)[0]
            if s.lab is not None: p[k] += s.mend(i[k], x[k], s.pushed[i[k]])
        return a, p, np.sqrt(((pec + p) ** 2).sum(1))
    def stiff(s, D):
        """how fast the push grows with D: 1/eps at and just under the threshold and up to where the law's own part begins"""
        t = s.thr(); E = Epush(D, t); y = t / (1 - t) if t < 1 else 1e30; return np.where(D < .7 * t, 0, np.where(E <= y, 1 / F.EPSP, 1 / ((1 + E) ** -2 + F.EPSP)))
    def forces(s):
        s.slope = np.zeros(len(s.x)); s.Dp = np.zeros_like(s.x)
        s.pushed = np.zeros(len(s.x), bool); s.lab = None; al = np.arange(len(s.x)); s.a, s.p, s.pa = s.acc(al); s.setfield(); s.p += s.mend(al, s.x, s.pushed) if s.a0 else 0.; s.accball()
    def accball(s):
        if s.xb is None: return
        s.ab = s.src.onball(s.xb) * (1 + (1 - s.wt()) / 5.41)
        if s.cosmo: s.ab += (OL * H0 ** 2 - s.wt() * (1 - FC) * 4 * np.pi * G / 3 * RHO * (1 + s.z()) ** 3) * s.xb
    # ----- the push: bodies, cubes, what is added to the stand-in
    def bodies(s):
        """pushed charge sorted into bodies: cells of 20 kpc (smaller early on) that touch"""
        q = np.where(s.pushed)[0]; lab = np.full(len(s.x), -1)
        if not len(q): return lab, []
        c = 20 * min(1., (H0 / H(s.z())) ** (2 / 3)) if s.cosmo else 20.; u, inv = np.unique(np.floor(s.x[q] / c).astype(int), axis=0, return_inverse=True); inv = inv.ravel(); p = cKDTree(u).query_pairs(1.8, output_type='ndarray')
        k = connected_components(coo_matrix((np.ones(len(p), np.int8), (p[:, 0], p[:, 1])), shape=(len(u),) * 2), directed=False)[1][inv]; n = np.bincount(k); o = np.argsort(-n); rk = np.empty_like(o); rk[o] = np.arange(len(o)); lab[q] = rk[k]; return lab, n[o]
    def setfield(s):
        """once in every common step"""
        if not s.a0: return
        s.lab, n = s.bodies(); s.off = np.zeros((len(n) + 1, 3)); old = s.cubes; s.cubes = []; s.tc = s.t; s.kub = np.full(len(s.x), -1); s.own = np.full(len(n) + 1, -1)
        if s.solver:
            for b in range(min(len(n), 8)):
                q = np.where((s.lab == b) & s.light)[0]
                if len(q) < 300: continue
                x = s.x[q]; lo, hi = x.min(0), x.max(0); c = .5 * (lo + hi); hw = 1.2 * .5 * (hi - lo).max() + 12 * s.fac(); N = 128 if b == 0 else 64
                k = Cube(c, hw, N); st = None; best = None
                for y in old:
                    if y.N == N and np.abs(y.c + y.v * (s.t - y.t0) - c).max() < .02 * hw and abs(y.hw / hw - 1) < .06: best = y
                if best is not None: k.hw = best.hw; k.d = best.d; k.c = best.c + best.v * (s.t - best.t0); st = best.w
                # begin from the last answer only if the cube is the same one, moved along
                w = s.calm > 0; k.fill(s.x[w], s.m[w], s.meanc(), s.a0, s.thr(), 1.5e-3, 225, st); k.v = (s.v[q]).mean(0); k.t0 = s.t; s.own[b] = len(s.cubes); s.cubes.append(k)
        # what is left of a body's push on itself is taken off its members (in the field equation it is nothing)
        al = np.where(s.lab >= 0)[0]; p = s.standin_now(al); add = s.fromcubes(al, s.x[al], s.lab[al]) if s.cubes else 0 * p; W = s.m[al]; l = s.lab[al]; M = np.bincount(l, W, len(n)) + 1e-30; ps = np.sqrt((p * p).sum(1)); r0 = (np.bincount(l, W * ps, len(n)) + 1e-30)
        net = lambda y: np.stack([np.bincount(l, W * y[:, k], len(n)) for k in range(3)], -1); a, b = net(p), net(p + add); s.off[:len(n)] = -b / M[:, None]; s.book = dict(net_standin=np.sqrt((a[0] ** 2).sum()) / r0[0], net_cube=np.sqrt((b[0] ** 2).sum()) / r0[0], add=(W[l == 0] * np.sqrt((add[l == 0] ** 2).sum(1))).sum() / r0[0], n=len(s.cubes), rounds=s.cubes[0].n if s.cubes else 0, err=s.cubes[0].err if s.cubes else 0) if len(n) else {}
        s.off[len(n):] = 0; s.off[:len(n)][M < 20 * s.ml] = 0
    def standin_now(s, i): return s.p0[i] if getattr(s, 'p0', None) is not None else s.p[i]
    def fromcubes(s, i, x, l):
        o = np.zeros_like(x); k = np.where(l >= 0, s.own[l], -1)
        for j in range(len(s.cubes)):
            q = np.where((k == -1) | (k == j))[0]; q = q[s.cubes[j].inside(x[q])]; k[q] = j; o[q] = s.cubes[j].at(x[q])
            if s.cubes[j].early: D0 = s.Dp[i[q]]; f = lambda D: (Epush(np.sqrt((D * D).sum(1)), s.thr()) / (np.sqrt((D * D).sum(1)) + 1e-30))[:, None] * D; o[q] = s.a0 * (f(D0 + o[q]) - f(D0))       # high threshold: the flux is mended, not the push, which jumps there
        return o
    def mend(s, i, x, on):
        """to be added to the stand-in at the points i, which stand at x: cubes (moved along with their bodies) and the bodies' mean push"""
        o = np.zeros_like(x); l = s.lab[i]
        if s.cubes:
            for k in s.cubes: k.keep = k.c; k.c = k.c + k.v * (s.t - k.t0)
            o = s.fromcubes(i, x, l)
            for k in s.cubes: k.c = k.keep
        o += np.where(((l >= 0) & on)[:, None], s.off[l], 0); return o
    # ----- steps
    def want(s, i, dt):
        w = .25 * np.sqrt(s.eps0 * s.fac() * s.es[i] / (s.pa[i] + 1e-30))
        if s.a0: w = np.minimum(w, STIFF / np.sqrt(4 * np.pi * G * np.where(i < s.nl, s.rho[np.minimum(i, s.nl - 1)], 0) * s.slope[i] + 1e-30))     # the push is a stiff spring just over the threshold
        return np.clip(np.ceil(np.log2(np.maximum(dt / w, 1e-9))), 0, KMAX).astype(int)
    def step(s, tend):
        s.cen = s.xb.copy() if s.xb is not None else np.zeros(3); dt = min(s.dtmax, .025 * s.t if s.cosmo else 1); left = tend - s.t; dt = left / np.ceil(left / dt - 1e-9); al = np.arange(len(s.x)); u = dt / NT; t0 = s.t
        per = NT >> s.want(al, dt); end = per.copy(); s.v += (.5 * u * per)[:, None] * (s.a + s.p); now = 0; s.kick = (.5 * u * per)[:, None] * s.p
        if s.turn: s.inner()
        while now < NT:
            nx = int(end.min()); d = (nx - now) * u
            if s.xb is not None: s.vb = s.vb + .5 * d * s.ab; s.xb = s.xb + d * s.vb
            s.x += d * s.v; now = nx; s.t = t0 + now * u; i = np.where(end == now)[0]; s.nact += len(i); sync = now == NT
            if sync and s.a0: s.lab = None                                      # at the end of the common step: stand-in alone, then the field anew, then its part
            s.a[i], s.p[i], s.pa[i] = s.acc(i)
            if sync and s.a0: s.p0 = s.p; s.setfield(); s.p = s.p0 + s.mend(i, s.x, s.pushed) * (s.calm > 0)[:, None]; s.p0 = None
            s.v[i] += (.5 * u * per[i])[:, None] * (s.a[i] + s.p[i]); s.kick[i] += (.5 * u * per[i])[:, None] * s.p[i]
            if sync and s.a0: s.even()
            if s.xb is not None: s.accball(); s.vb = s.vb + .5 * d * s.ab
            if s.turn: s.sideways(i)
            if s.meetings: s.meet(i, sync)
            if not sync:
                g = s.want(i, dt); w = np.minimum(per[i], NT >> g); w = np.where(now % (NT // 2) == 0, np.minimum(NT >> g, NT // 2), w); w = np.where(now % np.maximum(2 * per[i], 1) == 0, np.maximum(w, np.minimum(NT >> g, 2 * per[i])), w); w = np.minimum(w, NT - now); per[i] = w; end[i] = now + w; s.v[i] += (.5 * u * w)[:, None] * (s.a[i] + s.p[i]); s.kick[i] += (.5 * u * w)[:, None] * s.p[i]
        s.n += 1
    def even(s):
        """what the push gave each body as a whole in this common step is taken back: in the field equation it is nothing"""
        l = s.lab; q = np.where((s.kick != 0).any(1))[0]; k = l[q].copy()
        for j, c in enumerate(s.cubes): k[(k < 0) & c.inside(s.x[q])] = int(np.where(s.own == j)[0][0])
        q, k = q[k >= 0], k[k >= 0]
        if not len(q): return
        n = k.max() + 1; M = np.bincount(k, s.m[q], n) + 1e-30; dv = np.stack([np.bincount(k, s.m[q] * s.kick[q, a], n) for a in range(3)], -1) / M[:, None]; dv[M < 20 * s.ml] = 0; s.v[q] -= dv[k]; s.book['even'] = np.sqrt((dv[0] ** 2).sum()) / VK
    # ----- the round start only: sideways motion at the first turn
    def inner(s): r = np.sqrt((s.x ** 2).sum(1)); o = np.argsort(r); s.rs, s.ms = r[o], np.cumsum(s.m[o])
    def sideways(s, i):
        i = i[~s.st[i]]; r = np.sqrt((s.x[i] ** 2).sum(1)); q = (s.x[i] * s.v[i]).sum(1) < 0; i, r = i[q], r[q]
        if not len(i): return
        s.st[i] = True; w = s.wt(); M = np.interp(r, s.rs, s.ms); M = M * (1 + (1 - w) / 5.41) + w * (ball(r) + 4 * np.pi / 3 * RHO * (1 - FC) * (1 + s.z()) ** 3 * r ** 3); n = s.x[i] / r[:, None]; e = s.rng.standard_normal((len(i), 3)); e -= (e * n).sum(1)[:, None] * n; e /= np.sqrt((e * e).sum(1))[:, None]
        s.v[i] = (s.v[i] * n).sum(1)[:, None] * n + s.turn * np.sqrt(G * M / r)[:, None] * e
    # ----- meetings, light points only
    def meet(s, act, sync):
        cut = 5.55 * RHO * FC * (1 + s.z()) ** 3 if s.cosmo else 0.; full = sync and (s.n % 5 == 0 or s.last is None); act = act[act < s.nl]; pool = np.arange(s.nl) if full else np.where(s.rho > .4 * cut)[0]
        if len(pool) < 40: return
        q = pool if sync else act[s.rho[act] > .4 * cut]
        if not sync: q = q[.5 * RATE * s.rho[q] * (s.t - s.tm[q]) > .2]
        if not len(q): return
        if not sync: pool = np.where(s.rho > max(.4 * cut, .1 * s.rho[q].min()))[0]        # neighbours of dense places are dense themselves
        if len(pool) < 40: return
        X = s.x[pool]; T = cKDTree(X); d, nb = T.query(s.x[q], 33, workers=2 if sync else 1); r = 31 * s.ml / (4 / 3 * np.pi * d[:, 32] ** 3); e = s.eps0 * s.fac(); k = np.where(d[:, 32] < e)[0]
        if len(k): r[k] = (T.query_ball_point(s.x[q[k]], e, return_length=True) - 1) * s.ml / (4 / 3 * np.pi * e ** 3)       # closer together than the softening
        old = s.rho[q]; s.rho[q] = r; on = r > cut; dt = s.t - s.tm[q]; s.tm[q] = s.t; od = np.where(on, .5 * RATE * r * dt, 0)
        if sync:                                                                 # a count that knows nothing of the draw
            y = .5 * RATE * np.where(on, r, 0).sum()
            if s.last is not None: s.cnt[2] += .5 * (y + s.last[1]) * (s.t - s.last[0])
            s.last = (s.t, y)
        n = od.astype(int); n += s.rng.random(len(q)) < od - n; I = np.repeat(np.arange(len(q)), n); s.cnt[:2] += od.sum(), len(I); s.cnt[3] = max(s.cnt[3], od.max(initial=0))
        if not len(I): return
        I = I[s.rng.permutation(len(I))]; J = pool[nb[I, 1 + s.rng.integers(0, 32, len(I))]]; I = q[I]; c0 = s.calm.copy(); p = lambda a, t: a.ctypes.data_as(C.POINTER(t)); D = C.c_double; I, J = I.astype(np.int32), J.astype(np.int32); s.v = np.ascontiguousarray(s.v)
        CL.pairs(len(I), p(I, C.c_int), p(J, C.c_int), p(s.v, D), p(s.calm, C.c_ubyte), D(WB), D(QL), int(s.one), p(s.led, D)); g = np.where(c0 != s.calm)[0]; s.p[g] = 0; s.pushed[g] = False
        if len(g): s.brk.append(np.c_[np.full(len(g), s.t), np.sqrt(((s.x[g] - s.cen) ** 2).sum(1))])
    # ----- ball, reading, keeping
    def densest(s, R=30., near=None, Rn=1e9, lo=False):
        """the place with most cold mass within R. lo: light points alone (the start of the ball: another halo out among the heavy points is not our galaxy)"""
        x = s.x; q = np.arange(s.nl if lo else len(x)) if near is None else np.where(((x - near) ** 2).sum(1) < Rn ** 2)[0]; X, M = x[q], s.m[q]
        if len(X) < 10: return near
        c = np.floor(X / R).astype(int); u, inv = np.unique(c, axis=0, return_inverse=True); w = np.bincount(inv.ravel(), M); T = cKDTree(X); top = np.argsort(-w)[:40]; best = (-1, None)
        for k in top:
            p = X[inv.ravel() == k].mean(0)
            for _ in range(30):
                j = T.query_ball_point(p, R); n = (M[j, None] * X[j]).sum(0) / M[j].sum() if j else p; go = np.sqrt(((n - p) ** 2).sum()); p = n
                if go < .05: break
            j = T.query_ball_point(p, R); best = max(best, (M[j].sum(), tuple(p)))
        return np.array(best[1])
    def startball(s):
        s.xb = s.densest(lo=True); q = ((s.x - s.xb) ** 2).sum(1) < 900; s.vb = (s.m[q, None] * s.v[q]).sum(0) / s.m[q].sum(); s.ab = np.zeros(3); s.cen = s.xb.copy(); s.src = Sources(s.x, s.m, s.m * s.calm, s.eps0 * s.es, s.cen); s.accball()
    def read(s, c, R=RAD):
        r = np.sqrt(((s.x - c) ** 2).sum(1)); w = lambda q: np.array([s.m[q & (r < y)].sum() for y in R]); return np.array([w(s.calm > 0), w(s.calm == 0), w(~s.light)])
    def m200(s):
        r = np.sort(np.sqrt(((s.x - s.xb) ** 2).sum(1))); o = np.argsort(np.sqrt(((s.x - s.xb) ** 2).sum(1))); M = np.cumsum(s.m[o]); k = np.where((M + ball(r)) / (4 / 3 * np.pi * r ** 3) > 200 * RC)[0]; k = k[r[k] > 5]; return (M[k[-1]], r[k[-1]]) if len(k) else (0., 0.)
    def save(s, path, extra):
        d = {k: v for k, v in s.__dict__.items() if k not in ('cubes', 'src')}; cu = [(k.c, k.hw, k.N, k.v, k.t0, k.dh, k.early) for k in s.cubes]; pickle.dump((d, cu, extra), open(path + '.new', 'wb')); os.replace(path + '.new', path)
    def load(s, path):
        d, cu, extra = pickle.load(open(path, 'rb')); s.__dict__.update(d); s.cubes = []
        for c, hw, N, v, t0, dh, ea in cu: k = Cube(c, hw, N); k.v, k.t0, k.dh, k.early = v, t0, dh, ea; s.cubes.append(k)
        return extra
def lumps(x, m, link, least=10):
    """friends of friends, largest first: (points, mass)"""
    x = np.asarray(x, float); c = np.floor((x - x.min(0)) / (link / 3 ** .5)).astype(np.int64) + 3; N = int(c.max()) + 6; k = (c[:, 0] * N + c[:, 1]) * N + c[:, 2]; o = np.argsort(k, kind='stable'); u, first = np.unique(k[o], return_index=True); st = np.r_[first, len(x)].astype(np.int32); X = np.ascontiguousarray(x[o]); lab = np.zeros(len(u), np.int32); p = lambda a, t: a.ctypes.data_as(C.POINTER(t))
    CL.fof(len(u), p(u, C.c_longlong), p(st, C.c_int), p(X, C.c_double), C.c_double(link), C.c_longlong(N), p(lab, C.c_int)); g = np.empty(len(x), int); g[o] = np.repeat(lab, np.diff(st)); lab = np.unique(g, return_inverse=True)[1].ravel(); n = np.bincount(lab); top_ = np.argsort(-n)[:300]; r = np.argsort(lab, kind='stable'); st = np.r_[0, np.cumsum(n)]
    return [(r[st[j]:st[j + 1]], n[j] * m) for j in top_ if n[j] >= least]

# ---------- starts
NM = 160; X60 = 6. / 5.41; M0 = 6. / FC; BOX = 81000. * (X60 / 144.) ** (1 / 3); top = lambda y: 3 * (np.sin(y) - y * np.cos(y)) / y ** 3
def spectrum():
    w, wb = Om * h * h, Ob * h * h; f = wb / w; s = 44.5 * np.log(9.83 / w) / np.sqrt(1 + 10 * wb ** .75); al = 1 - .328 * np.log(431 * w) * f + .38 * np.log(22.3 * w) * f * f
    def raw(k): kM = np.asarray(k) * 1e3; ge = Om * h * (al + (1 - al) / (1 + (.43 * kM * s) ** 4)); q = kM / h * (2.7255 / 2.7) ** 2 / ge; L = np.log(2 * np.e + 1.8 * q); return kM ** .965 * (L / (L + (14.2 + 731 / (1 + 62.5 * q)) * q * q)) ** 2
    u = np.linspace(np.log(1e-8), np.log(.05), 60001); k = np.exp(u); y = k ** 3 * raw(k) * top(k * 8000 / h) ** 2; s2 = (.5 * (y[1:] + y[:-1]) * np.diff(u)).sum() / (2 * np.pi ** 2); return lambda k: .81 ** 2 / s2 * raw(k)
def field(seed, NG):
    """displacement today (kpc) at NG^3 places. The waves are drawn on 160 places a side and cut down to NG, so that 128 and 160 are the same galaxy"""
    L = BOX; n = NM // 2; i = np.fft.fftfreq(NM, 1 / NM); k = 2 * np.pi / L * i; kr = 2 * np.pi / L * np.arange(n + 1); kx, ky, kz = k[:, None, None], k[None, :, None], kr[None, None, :]; k2 = kx ** 2 + ky ** 2 + kz ** 2; k2[0, 0, 0] = 1; kk = np.sqrt(k2); P = spectrum()(kk) / L ** 3; P[0, 0, 0] = 0; P[n] = 0; P[:, n] = 0; P[:, :, n] = 0
    d = np.fft.rfftn(np.random.default_rng(seed).standard_normal((NM,) * 3)) / NM ** 1.5 * np.sqrt(P); mu = np.full(n + 1, 2.); mu[0] = 1; W = [top(kk * (3 * m / (4 * np.pi * RHO)) ** (1 / 3)) for m in (M0, M0 / 8)]     # waves counted from the middle of the box
    mean = lambda f: np.array([(mu * f.real * w).sum() for w in W]); CC = np.array([[(mu * P * a * b).sum() for b in W] for a in W]); want = np.array([1.686, 1.686 * 8 ** .25]); old = mean(d); lam = np.linalg.solve(CC, want - old); d = d + P * (lam[0] * W[0] + lam[1] * W[1]); info = dict(before=old, after=mean(d), sigma=np.sqrt(np.diag(CC)))
    j = np.r_[0:NG // 2, -(NG // 2):0]; ph = np.exp(1j * (kx + ky + kz) * (-NG / 2 + .5) * L / NG); f = (d * ph)[np.ix_(j, j, np.arange(NG // 2 + 1))]; K = [q for q in (kx, ky, kz)]; o = []
    for a, q in enumerate(K): q = np.broadcast_to(q, k2.shape)[np.ix_(j, j, np.arange(NG // 2 + 1))]; g = 1j * q / k2[np.ix_(j, j, np.arange(NG // 2 + 1))] * f; g[NG // 2] = 0; g[:, NG // 2] = 0; g[:, :, NG // 2] = 0; o.append(np.fft.irfftn(g, (NG,) * 3) * NG ** 3)
    return np.stack(o, -1), info
R3 = lambda M: (3 * M / (4 * np.pi * RHO)) ** (1 / 3)
def begin(seed, NG=128, fine=None):
    """cold points. fine: 64^3 blocks (true or false) of the 128 grid with eight light points each; None: coarse, one point per block of 8. Beyond 3 M0 one point per 64 places, up to 6 M0"""
    n = NG // 2; n4 = NG // 4; d1 = BOX / NG; g = (np.arange(NG) - NG / 2 + .5) * d1; q = np.stack(np.meshgrid(g, g, g, indexing='ij'), -1); psi, info = field(seed, NG) if seed else (np.zeros_like(q), {})
    bl = lambda y, n: y.reshape(n, 2, n, 2, n, 2, -1).mean((1, 3, 5)); up = lambda y: y.repeat(2, 0).repeat(2, 1).repeat(2, 2); qb, pb = bl(q, n), bl(psi, n); q4, p4 = bl(qb, n4), bl(pb, n4); r4 = np.sqrt((q4 ** 2).sum(-1))
    fb = np.zeros((n,) * 3, bool) if fine is None else (fine if NG == 128 else fine[tuple(np.floor((np.stack(np.meshgrid(*[(np.arange(n) + .5) / n * 64] * 3, indexing='ij'), -1))).astype(int).reshape(-1, 3).T)].reshape((n,) * 3))
    has = fb.reshape(n4, 2, n4, 2, n4, 2).any((1, 3, 5)); far = (r4 >= R3(3 * M0)) & (r4 < R3(6 * M0)) & ~has; keep = up((r4 < R3(3 * M0)) | has); fi = fb & keep; o = keep & ~fi; ff = up(fi); m = RHO * d1 ** 3 * FC
    Q = np.concatenate([q[ff], qb[o], q4[far]]); S = np.concatenate([psi[ff], pb[o], p4[far]]); ms = np.r_[np.full(ff.sum(), m), np.full(o.sum(), 8 * m), np.full(far.sum(), 64 * m)]; info.update(nl=int(ff.sum()), nh=int(o.sum()), nf=int(far.sum()), keep=keep, m=m); z = 30.; a = 1 / 31.; D = grow(z) / grow(0); f = (Om * 31 ** 3 * H0 ** 2 / H(z) ** 2) ** .55
    x = a * (Q + D * S); return x, H(z) * x + a * f * H(z) * D * S, ms, age(z), info
def roundstart():
    """GWP14's history 7: M = M0 exp(-0.5 z) falls in at z, no lumps, start at redshift 40 (its shells at 1.0 a turn at half the time)"""
    ti = age(40.); ai = 1 / 41.; n = 64; dl = np.geomspace(1e-3, 30, 600); K = .5 * H0 ** 2 * Om * (1 + dl) / ai ** 3; x = np.ones(600); u = np.full(600, H(40.)); t = np.full(600, ti); tt = np.full(600, 60.); on = np.ones(600, bool); f = lambda x: -K / x ** 2 + OL * H0 ** 2 * x
    while on.any():
        hh = np.minimum(.002 * t, .02 * x / np.maximum(np.abs(u), 1e-9)); hh = np.where(on, hh, 0); a1 = f(x); x2 = x + .5 * hh * u; u2 = u + .5 * hh * a1; a2 = f(x2); x3 = x + .5 * hh * u2; u3 = u + .5 * hh * a2; a3 = f(x3); x4 = x + hh * u3; u4 = u + hh * a3; a4 = f(x4); un = u + hh * (a1 + 2 * a2 + 2 * a3 + a4) / 6
        q = on & (un < 0); tt[q] = (t + hh * u / (u - un + 1e-30))[q]; on &= ~q & (t < 60); x = np.where(on, x + hh * (u + 2 * u2 + 2 * u3 + u4) / 6, x); u = np.where(on, un, u); t = np.where(on, t + hh, t)
    dfor = lambda T: np.exp(np.interp(-T, -tt[::1], np.log(dl))); zz = np.linspace(0, 10, 300); ld = dfor(.5 * age(zz)); d0 = ld[0]
    NG = 128; d1 = BOX / NG; g = (np.arange(NG) - NG / 2 + .5) * d1; q = np.stack(np.meshgrid(g, g, g, indexing='ij'), -1); bl = lambda y, n: y.reshape(n, 2, n, 2, n, 2, -1).mean((1, 3, 5)); up = lambda y: y.repeat(2, 0).repeat(2, 1).repeat(2, 2); qb = bl(q, n); rb = np.sqrt((qb ** 2).sum(-1)); fi = rb < R3(1.5 * M0); o = (rb < R3(5 * M0)) & ~fi; Q = np.concatenate([q[up(fi)], qb[o]]); m = RHO * d1 ** 3 * FC; ms = np.r_[np.full(8 * fi.sum(), m), np.full(o.sum(), 8 * m)]
    r = np.sqrt((Q ** 2).sum(1)); M = 4 * np.pi / 3 * RHO * r ** 3; dd = np.where(M > M0, d0 * (M / M0) ** -.6, np.interp(np.log(M0 / np.minimum(M, M0)) / .5, zz, ld)); x = Q * (ai / (1 + dd) ** (1 / 3))[:, None]; return x, H(40.) * x, ms, ti, dict(nl=int(8 * fi.sum()), nh=int(o.sum()), nf=0, m=m, d0=d0)
def lawhalo(foot, seed=3, m=6.6e-5):
    """cold charge laid on the law round the ball, out to R, at rest"""
    a = A0[foot]; r = np.geomspace(.3, REDGE[foot], 4000); b = G * ball(r) / (a * r * r); K = law(b) - b
    for _ in range(300): E = b + K; K = np.maximum(E / (1 + E), D00) + F.EPSP * E
    M = np.maximum.accumulate(K * a * r * r / G); n = int(round(M[-1] / m)); rr = np.interp((np.arange(n) + .5) / n * M[-1], M, r); d = np.random.default_rng(seed).standard_normal((n, 3)); d /= np.sqrt((d ** 2).sum(1))[:, None]; return rr[:, None] * d, np.full(n, M[-1] / n), (r, K, M)
