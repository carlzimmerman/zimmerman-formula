"""TCL3 blind second program: a lumpy cluster in three dimensions under the threshold clock (direct sum on the graphics chip).
CHOICES made before any run (2026-12-23):
 1. Box 81 Mpc, 112^3 places of 1.5e10 Msun. Every place inside 1.5 M0 carries a cold point; outside, one cold point per block of
    2x2x2 places. Ordinary matter: ONE point per block everywhere (1.9e10 Msun). So cold and ordinary points weigh nearly the same
    and heavy ones do not sink through light ones. (The page puts an ordinary point on every place.)
 2. Physical coordinates round the middle of the box; the mean is taken off g_c as +(4 pi G/3) rho_c,mean x.
 3. Leapfrog (kick, drift, kick), one step for all: least of 0.02 t, 0.25 sqrt(eps/a) with a the 99.9th percentile of the peculiar
    pull, and 0.01 Gyr. The loss acts as an exact exponential towards V once per step.
 4. Body at z 2: friends of friends among the light cold points (link 0.2 of the mean spacing), largest lump, its point with the
    highest density smoothed over 200 kpc. It starts with the ordinary points inside R_b and their mean velocity.
    Body and points pull each other equally and oppositely. The body's pull is softened by 5 kpc.
 5. Joining keeps momentum; the body's place is not shifted.
 6. K(r) = G M_c(<r)/(a0 r^2) round the body, mean not taken off (as TCL2 blind). b from body and free ordinary points.
 7. The control has no push and no loss; it is one run per start, read with each a0.
 8. M_t = 144e12 Msun (last value of the table). Seeds of the start fields: 101 first, 202 second.
Units: kpc, Gyr, 1e12 Msun."""
import os, sys, time
sys.dont_write_bytecode = True
import numpy as np, mlx.core as mx
from scipy.spatial import cKDTree
from scipy.integrate import quad
HERE = os.path.dirname(os.path.abspath(__file__)); EXT = os.path.join(HERE, '..', '..', '_external_data', 'tcl3b')
KPC, GYR, MS = 3.0856776e19, 3.15576e16, 1.98841e30
G = 6.6743e-11 * MS * 1e12 / KPC ** 3 * GYR ** 2; KMS = KPC / GYR / 1e3
A0 = {f: a * GYR ** 2 / KPC for f, a in (('canonical', 9.3603e-11), ('alt', 1.1312e-10))}
h = .674; H0 = 100 * h / (KPC / 1e3 * 1e3) * GYR; Ob = .0224 / h ** 2; Om = 6.41 * Ob; OL = 1 - Om
RC = 3 * H0 ** 2 / (8 * np.pi * G); FC = 5.41 / 6.41
H = lambda z: H0 * np.sqrt(Om * (1 + z) ** 3 + OL)
age = lambda z: 2 / (3 * H0 * np.sqrt(OL)) * np.arcsinh(np.sqrt(OL / Om) * (1 + z) ** -1.5)
zof = lambda t: (np.sinh(1.5 * H0 * np.sqrt(OL) * t) / np.sqrt(OL / Om)) ** (-2 / 3) - 1
grow = lambda z: H(z) / H0 * quad(lambda a: (a * H(1 / a - 1) / H0) ** -3, 0, 1 / (1 + z))[0]
ZOBS, MT = .06, 144.; M0 = 6.41 * MT
PX = np.array([20, 30, 50, 70, 100, 150, 200, 300, 400, 500, 600, 700, 1000, 1200, 2000.])
PY = np.array([.276, .462, .799, 1.158, 1.812, 3.242, 5.152, 10.11, 16.42, 23.87, 32.04, 40.81, 68.18, 86.41, 144.0])
SL = np.log(PY[1] / PY[0]) / np.log(PX[1] / PX[0])
def fbody(u):                                   # share of the body inside u (kpc at R_b = 2000)
    l = np.log(np.maximum(u, 1e-6)); return np.exp(np.where(u < 20, np.log(PY[0]) + SL * (l - np.log(20)), np.interp(l, np.log(PX), np.log(PY)))) / MT
RAD = np.array([50, 100, 150, 200, 300, 500, 1000.])
Klaw = lambda b: 2 * b / (b + np.sqrt(b * b + 4 * b))

def push(D, D0, e=.003):
    y = D0 / (1 - D0) if D0 < 1 else np.inf
    E = np.maximum(D - D0, 0) / e; B = 1 + e - D; s = np.sqrt(B * B + 4 * e * D)
    E2 = np.where(B > 0, 2 * D / (B + s), (s - B) / (2 * e)); return np.where(E > y, E2, E)

SRC = """
uint i = thread_position_in_grid.x; const device float4* X=(const device float4*)xm; const device float4* W=(const device float4*)vm;
uint t = i + i0[0]; float3 p = X[t].xyz; float e2 = par[0], h2 = par[1]; int nc = nn[0], n = nn[1]; bool loss = nn[2] > 0 && (int)t < nc;
float3 a = 0, b = 0, s = 0; float sw = 0;
if (loss) { for (int j=0;j<nc;j++){ float4 q=X[j]; float3 d=q.xyz-p; float r2=dot(d,d); float k=rsqrt(r2+e2); a += q.w*k*k*k*d;
   if (r2<h2){ float w=1-r2/h2; w*=w*q.w; s+=w*W[j].xyz; sw+=w; } } }
else { for (int j=0;j<nc;j++){ float4 q=X[j]; float3 d=q.xyz-p; float k=rsqrt(dot(d,d)+e2); a += q.w*k*k*k*d; } }
for (int j=nc;j<n;j++){ float4 q=X[j]; float3 d=q.xyz-p; float k=rsqrt(dot(d,d)+e2); b += q.w*k*k*k*d; }
oa[3*i]=a.x; oa[3*i+1]=a.y; oa[3*i+2]=a.z; ob[3*i]=b.x; ob[3*i+1]=b.y; ob[3*i+2]=b.z; os[4*i]=s.x; os[4*i+1]=s.y; os[4*i+2]=s.z; os[4*i+3]=sw;
"""
KER = mx.fast.metal_kernel(name='tcl3b', input_names=['xm', 'vm', 'par', 'nn', 'i0'], output_names=['oa', 'ob', 'os'], source=SRC)
def pull(x, m, v, nc, eps, loss):               # first nc points are cold
    n = len(x); X = mx.array(np.c_[x, m].astype(np.float32)); W = mx.array(np.c_[v, m].astype(np.float32)) if loss else X; A = []
    for i0 in range(0, n, 32768):
        k = min(32768, n - i0)
        o = KER(inputs=[X, W, mx.array([eps ** 2, 150. ** 2], dtype=mx.float32), mx.array([nc, n, int(loss)], dtype=mx.int32), mx.array([i0], dtype=mx.uint32)],
                grid=(k, 1, 1), threadgroup=(64, 1, 1), output_shapes=[(k, 3), (k, 3), (k, 4)], output_dtypes=[mx.float32] * 3); mx.eval(*o); A.append([np.array(q) for q in o])
    return [np.concatenate([a[i] for a in A]).astype(float) for i in range(3)]

class Run:
    """x, v, m: first nc cold, then ordinary. a0 None = no push. cosmo False = still space, no mean, no Lambda."""
    def __init__(s, x, v, m, nc, a0, tau, t, cosmo=True, D0=None, body=None, eps=20., cf=.25, dtmax=.01):
        s.x, s.v, s.m, s.nc, s.a0, s.tau, s.t, s.cosmo, s.D0, s.eps, s.cf, s.dtmax = x.copy(), v.copy(), m.copy(), nc, a0, tau, t, cosmo, D0, eps, cf, dtmax
        s.body = body; s.n = 0; s.joined = 0; s.acc()
    def Rb(s): return 2000. if not s.cosmo else 2000. * (max(s.body['m'], .01 * MT) / MT) ** (1 / 3) * (H(ZOBS) / H(zof(s.t))) ** (2 / 3)
    def acc(s):
        z = zof(s.t) if s.cosmo else 0.; e = s.eps * min(1, 3 / (1 + z)); s.e = e
        ac, ao, sv = pull(s.x, s.m, s.v, s.nc, e, s.tau > 0); s.gc = ac = G * ac; a = ac + G * ao; s.sv = sv
        pec = a.copy(); nc = s.nc
        if s.cosmo:
            rm = RC * Om * (1 + z) ** 3; mean = 4 * np.pi * G / 3 * rm * s.x; a += OL * H0 ** 2 * s.x; pec += mean
        if s.a0:
            g = ac[:nc] + (FC * mean[:nc] if s.cosmo else 0); q = np.sqrt((g * g).sum(1)) + 1e-30; s.D = q / s.a0
            D0 = s.D0 if s.D0 is not None else .08 / 1.08 * H(z) / H0
            p = -(s.a0 * push(s.D, D0) / q)[:, None] * g; a[:nc] += p; pec[:nc] += p; s.pnet = (s.m[:nc, None] * p).sum(0)
        if s.body:
            d = s.x - s.body['x']; r2 = (d * d).sum(1) + 25.; r = np.sqrt(r2)
            f = -(G * s.body['m'] * fbody(np.minimum(r * 2000 / s.Rb(), 2000)) / (r2 * r))[:, None] * d; a += f; pec += f
            s.ab = -(s.m[:, None] * f).sum(0) / s.body['m'] + (OL * H0 ** 2 * s.body['x'] if s.cosmo else 0)
        s.a = a; s.amax = np.quantile(np.sqrt((pec * pec).sum(1)), .999)
    def join(s):
        d = s.x[s.nc:] - s.body['x']; q = np.where((d * d).sum(1) < s.Rb() ** 2)[0]
        if len(q):
            q += s.nc; mq = s.m[q].sum(); s.body['v'] = (s.body['v'] * s.body['m'] + (s.m[q, None] * s.v[q]).sum(0)) / (s.body['m'] + mq); s.body['m'] += mq; s.joined += len(q)
            k = np.ones(len(s.x), bool); k[q] = 0; s.x, s.v, s.m, s.a = s.x[k], s.v[k], s.m[k], s.a[k]
    def step(s, tend):
        dt = min(s.dtmax, .02 * s.t if s.cosmo else 1, s.cf * np.sqrt(s.e / s.amax)); dt = min(dt, tend - s.t); b = s.body
        s.v += .5 * dt * s.a
        if b: b['v'] = b['v'] + .5 * dt * s.ab
        s.x += dt * s.v
        if b: b['x'] = b['x'] + dt * b['v']
        s.t += dt; s.acc(); s.v += .5 * dt * s.a
        if b: b['v'] = b['v'] + .5 * dt * s.ab
        if s.tau > 0: V = s.sv[:s.nc, :3] / s.sv[:s.nc, 3:]; s.v[:s.nc] = V + (s.v[:s.nc] - V) * np.exp(-dt / s.tau)
        if b and s.cosmo: s.join()
        s.n += 1
    def startbody(s, link):
        nl = int((s.m[:s.nc] < 1.5 * s.m[0]).sum()); xl = s.x[:nl]; T = cKDTree(xl); from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components
        p = T.query_pairs(link, output_type='ndarray'); lab = connected_components(coo_matrix((np.ones(len(p)), (p[:, 0], p[:, 1])), shape=(nl, nl)), directed=False)[1]
        c = np.bincount(lab); q = np.where(lab == c.argmax())[0]; dn = [((1 - ((xl[j] - xl[i]) ** 2).sum(1) / 4e4) ** 2).sum() for i, j in zip(q, T.query_ball_point(xl[q], 200.))]
        s.body = dict(x=xl[q[int(np.argmax(dn))]].copy(), v=np.zeros(3), m=0.); r0 = s.Rb(); s.lump = c.max() * s.m[0]
        if not (((s.x[s.nc:] - s.body['x']) ** 2).sum(1) < r0 ** 2).any():
            d = ((s.x[s.nc:] - s.body['x']) ** 2).sum(1); i = s.nc + int(d.argmin()); s.body.update(m=s.m[i], v=s.v[i].copy()); k = np.arange(len(s.x)) != i; s.x, s.v, s.m, s.a = s.x[k], s.v[k], s.m[k], s.a[k]
        s.join(); s.acc()
    def read(s, R=RAD, cen=None):               # cold mass and ordinary mass inside R
        c = s.body['x'] if cen is None else cen; r = np.sqrt(((s.x - c) ** 2).sum(1)); w = lambda q, m: np.array([m[q < y].sum() for y in R])
        rb = np.asarray(R) * 2000 / s.Rb(); off = np.sqrt(((s.body['x'] - c) ** 2).sum())
        return w(r[:s.nc], s.m[:s.nc]), w(r[s.nc:], s.m[s.nc:]) + s.body['m'] * fbody(np.minimum(rb, 2000)) * (1. if off < 1e-6 else 1.)

def field(seed, N=112, L=81000.):
    """Displacement (kpc, comoving, at z = 0 linear) on the grid and its check numbers. Eisenstein and Hu 1998, no wiggles."""
    rng = np.random.default_rng(seed); k1 = 2 * np.pi * np.fft.fftfreq(N, L / N); kz = 2 * np.pi * np.fft.rfftfreq(N, L / N)
    kx, ky, kk = np.meshgrid(k1, k1, kz, indexing='ij'); k = np.sqrt(kx ** 2 + ky ** 2 + kk ** 2); k[0, 0, 0] = 1
    om, ob = Om * h * h, Ob * h * h; fb = ob / om; th = 2.7255 / 2.7
    sd = 44.5 * np.log(9.83 / om) / np.sqrt(1 + 10 * ob ** .75); al = 1 - .328 * np.log(431 * om) * fb + .38 * np.log(22.3 * om) * fb ** 2
    def Pk(kM):                                  # k in 1/Mpc
        gam = Om * h * (al + (1 - al) / (1 + (.43 * kM * sd) ** 4)); q = kM / h * th ** 2 / gam
        L0 = np.log(2 * np.e + 1.8 * q); C0 = 14.2 + 731 / (1 + 62.5 * q); return kM ** .965 * (L0 / (L0 + C0 * q * q)) ** 2
    W = lambda y: 3 * (np.sin(y) - y * np.cos(y)) / y ** 3
    lk = np.linspace(np.log(1e-5), np.log(50), 40000); q = np.exp(lk); A = .81 ** 2 / np.trapz(q ** 3 * Pk(q) * W(q * 8 / h) ** 2 / (2 * np.pi ** 2), lk)
    Pq = A * Pk(k * 1e3) * 1e9; Pq[0, 0, 0] = 0      # kpc^3
    V = L ** 3; wn = np.fft.rfftn(rng.standard_normal((N, N, N)))
    if N != 112:                                 # probes with other point masses keep the waves of the 112 grid
        w0 = np.fft.rfftn(np.random.default_rng(seed).standard_normal((112,) * 3)) * (N / 112) ** 1.5; j = min(N, 112) // 2; I = np.r_[0:j, -j + 1:0]; wn[np.ix_(I, I, np.arange(j))] = w0[np.ix_(I, I, np.arange(j))]
    dk = wn * np.sqrt(Pq * N ** 3 / V)
    R0 = (3 * M0 / (4 * np.pi * RC * Om)) ** (1 / 3); w = W(k * R0); c = L / 2 // (L / N) * (L / N)   # middle = a grid place
    ph = np.exp(-1j * (kx + ky + kk) * c); wt = np.where((kk == 0) | (np.isclose(kk, kz[-1])), 1, 2); wt[0, 0, 0] = 0
    mean = (wt * (dk * np.conj(ph)).real * w).sum() / N ** 3; var = (wt * Pq * w * w).sum() / V
    want = 1.686 * grow(0) / grow(ZOBS); dk = dk + Pq * w * ph * (want - mean) / var * N ** 3 / V
    new = (wt * (dk * np.conj(ph)).real * w).sum() / N ** 3
    psi = np.stack([np.fft.irfftn(1j * q / k ** 2 * dk, (N, N, N)) for q in (kx, ky, kk)], -1); dl = np.fft.irfftn(dk, (N, N, N))
    return psi, c, dict(sigma_M0=np.sqrt(var), before=mean, after=new, want=want, rms=dl.std(), R0=R0)

def start(seed, N=112, L=81000.):
    psi, c, info = field(seed, N, L); s = L / N; g = np.arange(N) * s; z = 30.; a = 1 / (1 + z); D = grow(z) / grow(0)
    f = (Om * (1 + z) ** 3 * H0 ** 2 / H(z) ** 2) ** .55; M = RC * Om; m = M * s ** 3
    q = np.stack(np.meshgrid(g, g, g, indexing='ij'), -1) - c; bl = lambda y: y.reshape(N // 2, 2, N // 2, 2, N // 2, 2, 3).mean((1, 3, 5)); qb, pb = bl(q), bl(psi)
    rb = np.sqrt((qb ** 2).sum(-1)); R = lambda u: (3 * u * M0 / (4 * np.pi * M)) ** (1 / 3); inn = rb < R(1.5); keep = rb < R(6)
    ii = inn.repeat(2, 0).repeat(2, 1).repeat(2, 2); o = keep & ~inn
    Q = np.concatenate([q[ii], qb[o], qb[keep]]); S = np.concatenate([psi[ii], pb[o], pb[keep]])
    ms = np.concatenate([np.full(ii.sum(), m * FC), np.full(o.sum(), 8 * m * FC), np.full(keep.sum(), 8 * m * (1 - FC))]); nc = int(ii.sum() + o.sum())
    x = a * (Q + D * S); v = H(z) * x + a * f * H(z) * D * S; info.update(m=m, nlight=int(ii.sum()), nc=nc, n=len(x), mass=ms.sum() / M0)
    return x, v, ms, nc, age(z), s, info
