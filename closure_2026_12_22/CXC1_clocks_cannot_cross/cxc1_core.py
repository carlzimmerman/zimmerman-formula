"""CXC1 core: two clusters collide in three dimensions with their own gravity (FROZEN_CRITERIA.md section 3).
Clock halo: a fluid with rho = C h^n (gamma = 1 + 1/n), no heat ('entropy' mode: K = P/rho^gamma is carried along).
Hot gas: ideal gas, gamma 5/3, heat kept ('energy' mode). Twin: the same halo made of bodies that pass through each other.
Second-order Godunov scheme (MUSCL-Hancock, van Leer slopes, HLL) as a Metal kernel, gravity by FFT with empty space around.
Units: Mpc, 1000 km/s, 1e14 Msun; time unit 0.97779 Gyr. Information only; adopts nothing."""
import math, time
import numpy as np
import mlx.core as mx
G0 = 0.430091          # G in these units (4.30091e-9 Mpc (km/s)^2 / Msun)
GYR = 0.97779

HDR = '''
inline float vl(float a, float b) { float p = a * b; return p > 0.0f ? 2.0f * p / (a + b) : 0.0f; }
inline void prim(const device float* U, int N, int id, float gam, float rf, float pf, int mode, thread float* w) {
  float r = max(U[id], rf), ir = 1.0f / r;
  w[0] = r; w[1] = U[N + id] * ir; w[2] = U[2 * N + id] * ir; w[3] = U[3 * N + id] * ir;
  if (mode == 0) { w[4] = max((U[4 * N + id] - 0.5f * r * (w[1] * w[1] + w[2] * w[2] + w[3] * w[3])) * (gam - 1.0f), pf); w[5] = 0.0f; }
  else { w[5] = max(U[4 * N + id] * ir, 1e-12f); w[4] = max(w[5] * pow(r, gam), pf); }
}
inline void flux(thread float* a, thread float* b, int ax, int mode, float gam, float rf, float pf, thread float* F) {
  float rl = max(a[0], rf), rr = max(b[0], rf);
  float kl = max(a[4], mode == 0 ? pf : 1e-12f), kr = max(b[4], mode == 0 ? pf : 1e-12f);
  float pl = mode == 0 ? kl : max(kl * pow(rl, gam), pf), pr = mode == 0 ? kr : max(kr * pow(rr, gam), pf);
  float cl = sqrt(gam * pl / rl), cr = sqrt(gam * pr / rr), ul = a[1 + ax], ur = b[1 + ax];
  float sl = min(min(ul - cl, ur - cr), 0.0f), sr = max(max(ul + cl, ur + cr), 0.0f), is = 1.0f / (sr - sl + 1e-30f);
  float Ul[5], Ur[5], Fl[5], Fr[5];
  Ul[0] = rl; Ur[0] = rr;
  for (int i = 1; i < 4; i++) { Ul[i] = rl * a[i]; Ur[i] = rr * b[i]; }
  Ul[4] = mode == 0 ? pl / (gam - 1.0f) + 0.5f * rl * (a[1] * a[1] + a[2] * a[2] + a[3] * a[3]) : rl * kl;
  Ur[4] = mode == 0 ? pr / (gam - 1.0f) + 0.5f * rr * (b[1] * b[1] + b[2] * b[2] + b[3] * b[3]) : rr * kr;
  for (int i = 0; i < 5; i++) { Fl[i] = Ul[i] * ul; Fr[i] = Ur[i] * ur; }
  Fl[1 + ax] += pl; Fr[1 + ax] += pr;
  if (mode == 0) { Fl[4] += pl * ul; Fr[4] += pr * ur; }
  for (int i = 0; i < 5; i++) F[i] = (sr * Fl[i] - sl * Fr[i] + sl * sr * (Ur[i] - Ul[i])) * is;
}
'''
COMMON = '''
int N = ip[0], Nx = ip[1], Ny = ip[2], Nz = ip[3], mode = ip[4];
float gam = fp[0], rf = fp[1], pf = fp[2], lam = fp[3];
int id = int(thread_position_in_grid.x);
int pos[3] = {id / (Ny * Nz), (id / Nz) % Ny, id % Nz}; int dim[3] = {Nx, Ny, Nz}; int st[3] = {Ny * Nz, Nz, 1};
'''
P1 = COMMON + '''
float w[6]; prim(U, N, id, gam, rf, pf, mode, w);
float s[3][6];
for (int a = 0; a < 3; a++) {
  float wm[6], wp[6];
  prim(U, N, pos[a] > 0 ? id - st[a] : id, gam, rf, pf, mode, wm);
  prim(U, N, pos[a] < dim[a] - 1 ? id + st[a] : id, gam, rf, pf, mode, wp);
  for (int c = 0; c < 6; c++) s[a][c] = vl(w[c] - wm[c], wp[c] - w[c]);
}
float div = s[0][1] + s[1][2] + s[2][3], t[6];
for (int c = 0; c < 6; c++) t[c] = -(w[1] * s[0][c] + w[2] * s[1][c] + w[3] * s[2][c]);
t[0] -= w[0] * div; t[4] -= gam * w[4] * div;
for (int a = 0; a < 3; a++) t[1 + a] -= s[a][4] / w[0];
int e = mode == 0 ? 4 : 5;
for (int c = 0; c < 4; c++) { Q[c * N + id] = w[c] + 0.5f * lam * t[c]; for (int a = 0; a < 3; a++) Q[(5 + 5 * a + c) * N + id] = s[a][c]; }
Q[4 * N + id] = w[e] + 0.5f * lam * t[e]; for (int a = 0; a < 3; a++) Q[(9 + 5 * a) * N + id] = s[a][e];
'''
P2 = COMMON + '''
float d[5] = {0, 0, 0, 0, 0};
for (int a = 0; a < 3; a++) {
  int im = pos[a] > 0 ? id - st[a] : id, iq = pos[a] < dim[a] - 1 ? id + st[a] : id;
  float cm[5], cp[5], mm[5], pp[5], Fm[5], Fp[5]; int o = 5 + 5 * a;
  for (int c = 0; c < 5; c++) {
    float q = Q[c * N + id], s = 0.5f * Q[(o + c) * N + id];
    cm[c] = q - s; cp[c] = q + s;
    mm[c] = Q[c * N + im] + 0.5f * Q[(o + c) * N + im]; pp[c] = Q[c * N + iq] - 0.5f * Q[(o + c) * N + iq];
  }
  flux(mm, cm, a, mode, gam, rf, pf, Fm); flux(cp, pp, a, mode, gam, rf, pf, Fp);
  for (int c = 0; c < 5; c++) d[c] += Fp[c] - Fm[c];
}
float r = U[id] - lam * d[0];
if (!(r > 10.0f * rf)) {
  float r1 = max(r, rf); if (!(r1 < 1e30f)) r1 = rf;
  V[id] = r1; V[N + id] = 0; V[2 * N + id] = 0; V[3 * N + id] = 0;
  V[4 * N + id] = mode == 0 ? pf / (gam - 1.0f) : r1 * max(Q[4 * N + id], 1e-12f);
} else {
  float m1 = U[N + id] - lam * d[1], m2 = U[2 * N + id] - lam * d[2], m3 = U[3 * N + id] - lam * d[3], e = U[4 * N + id] - lam * d[4];
  V[id] = r; V[N + id] = m1; V[2 * N + id] = m2; V[3 * N + id] = m3;
  V[4 * N + id] = mode == 0 ? max(e, 0.5f * (m1 * m1 + m2 * m2 + m3 * m3) / r + pf / (gam - 1.0f)) : max(e, r * 1e-12f);
}
'''
_k1 = mx.fast.metal_kernel(name='cxc_p1', input_names=['U', 'ip', 'fp'], output_names=['Q'], source=P1, header=HDR)
_k2 = mx.fast.metal_kernel(name='cxc_p2', input_names=['U', 'Q', 'ip', 'fp'], output_names=['V'], source=P2, header=HDR)


class Fluid:
    def __init__(self, U, shape, gamma, mode, rf, pf):
        self.U, self.shape, self.N, self.gamma, self.mode, self.rf, self.pf = U, shape, int(np.prod(shape)), gamma, mode, rf, pf
        self.ip = mx.array([self.N, *shape, mode, 0, 0, 0, 0], dtype=mx.int32)
    def fp(self, lam): return mx.array([self.gamma, self.rf, self.pf, lam, 0, 0, 0, 0, 0], dtype=mx.float32)
    def step(self, lam):
        fp = self.fp(lam); N = self.N
        Q = _k1(inputs=[self.U, self.ip, fp], grid=(N, 1, 1), threadgroup=(256, 1, 1), output_shapes=[(20 * N,)], output_dtypes=[mx.float32])[0]
        self.U = _k2(inputs=[self.U, Q, self.ip, fp], grid=(N, 1, 1), threadgroup=(256, 1, 1), output_shapes=[(5 * N,)], output_dtypes=[mx.float32])[0]
    def parts(self):
        N = self.N; r = mx.maximum(self.U[:N], self.rf); v = self.U[N:4 * N].reshape(3, N) / r
        if self.mode == 0: p = mx.maximum((self.U[4 * N:] - 0.5 * r * mx.sum(v * v, axis=0)) * (self.gamma - 1), self.pf)
        else: p = (self.U[4 * N:] / r) * r ** self.gamma
        return r, v, p
    def speed(self):
        r, v, p = self.parts(); c = mx.sqrt(self.gamma * p / r)
        return mx.max(mx.where(r > 10 * self.rf, mx.sum(mx.abs(v), axis=0) + 3 * c, 0.0))
    def kick(self, g, dt):
        """momentum gets rho g dt; the energy of the gas gets the matching work"""
        N = self.N; r = self.U[:N]; live = (r > 10 * self.rf).astype(mx.float32); m = self.U[N:4 * N].reshape(3, N); dm = r * g * dt * live
        if self.mode == 0: e = self.U[4 * N:] + mx.sum((m + 0.5 * dm) * g, axis=0) * dt * live
        else: e = self.U[4 * N:]
        self.U = mx.concatenate([r, (m + dm).reshape(-1), e])


class Gravity:
    def __init__(self, shape, dx, G):
        self.shape, self.dx = shape, dx; P = [2 * n for n in shape]; self.P = P
        ax = [np.minimum(np.arange(p), p - np.arange(p)).astype(np.float64) * dx for p in P]
        r = np.sqrt(ax[0][:, None, None] ** 2 + ax[1][None, :, None] ** 2 + ax[2][None, None, :] ** 2)
        r[0, 0, 0] = 1.0; k = -G * dx ** 3 / r; k[0, 0, 0] = -G * dx ** 2 * 2.3800774     # mean of 1/r over the own cell
        self.K = mx.fft.rfftn(mx.array(k.astype(np.float32))); mx.eval(self.K)
    def phi(self, rho):
        n = self.shape; pad = [(0, a) for a in n]
        f = mx.fft.rfftn(mx.pad(rho.reshape(n), pad)) * self.K
        return mx.fft.irfftn(f, s=self.P, axes=(0, 1, 2))[:n[0], :n[1], :n[2]]
    def acc(self, rho):
        p = self.phi(rho); h = 1.0 / (2 * self.dx); out = []
        for a in range(3):
            pp = mx.concatenate([mx.take(p, mx.array([0]), axis=a), p, mx.take(p, mx.array([p.shape[a] - 1]), axis=a)], axis=a)
            n = p.shape[a]; out.append(-(mx.take(pp, mx.arange(2, n + 2), axis=a) - mx.take(pp, mx.arange(0, n), axis=a)) * h)
        return mx.stack([o.reshape(-1) for o in out]), p


def corners(x, shape, dx):
    """trilinear weights: cell centres at (i + 0.5 - n/2) dx"""
    n = mx.array(shape, dtype=mx.float32); u = x / dx + n / 2 - 0.5
    u = mx.clip(u, 0.0, n - 1.001); i = mx.floor(u); f = u - i; i = i.astype(mx.int32); st = (shape[1] * shape[2], shape[2], 1); out = []
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1):
                w = (f[:, 0] if a else 1 - f[:, 0]) * (f[:, 1] if b else 1 - f[:, 1]) * (f[:, 2] if c else 1 - f[:, 2])
                out.append(((i[:, 0] + a) * st[0] + (i[:, 1] + b) * st[1] + (i[:, 2] + c), w))
    return out
def interp(g, cor):
    a = 0
    for j, w in cor: a = a + g[:, j] * w
    return a.T
def deposit(cor, m, N, dx):
    r = mx.zeros((N,), dtype=mx.float32)
    for j, w in cor: r = r.at[j].add(w * m)
    return r / dx ** 3


# ---------- round halos in balance ----------
def halo(n, R, Mc, rc, fgas=0.17, Rg=1.0, G=G0, nr=6000):
    """clock rho = C h^n in balance in the common well of clock and gas; gas beta 2/3 with core rc, edge Rg, pressure from balance"""
    rmax = max(R, Rg); r = np.linspace(0, rmax, nr + 1); rm = 0.5 * (r[1:] + r[:-1]); dr = r[1] - r[0]; vol = 4 * np.pi / 3 * (r[1:] ** 3 - r[:-1] ** 3)
    rg = np.where(rm < Rg, 1 / (1 + (rm / rc) ** 2), 0.0); rg *= fgas * Mc / np.sum(rg * vol)
    x = np.clip(np.pi * rm / R, 1e-9, None); rho = np.where(rm < R, np.sin(np.minimum(x, np.pi)) / x, 0.0); rho *= Mc / np.sum(rho * vol)
    for it in range(400):
        M = np.concatenate([[0], np.cumsum((rho + rg) * vol)]); g = np.zeros_like(r); g[1:] = G * M[1:] / r[1:] ** 2
        h = np.concatenate([np.cumsum((0.5 * (g[1:] + g[:-1]) * dr)[::-1])[::-1], [0.0]]); hR = np.interp(R, r, h); hh = np.clip(h - hR, 0, None)
        hm = 0.5 * (hh[1:] + hh[:-1]) * (rm < R); new = hm ** n; C = Mc / np.sum(new * vol); new *= C
        d = np.sum(np.abs(new - rho) * vol) / Mc; rho = 0.5 * rho + 0.5 * new
        if d < 1e-7: break
    Pg = np.concatenate([np.cumsum((rg * 0.5 * (g[1:] + g[:-1]) * dr)[::-1])[::-1], [0.0]]); Pg = 0.5 * (Pg[1:] + Pg[:-1])
    return dict(r=rm, vol=vol, rho=rho, rhog=rg, Pg=Pg, h=hm, K=C ** (-1.0 / n) / (n + 1), C=C, n=n, R=R, Rg=Rg, Mc=Mc, Mg=fgas * Mc, h0=hh[0], G=G)
def lensmass(H, b=0.3):
    s = np.clip(1 - np.clip(1 - (b / np.maximum(H['r'], 1e-9)) ** 2, 0, None) ** 0.5, 0, 1)       # share of a shell inside the cylinder
    return float(np.sum((H['rho'] + H['rhog']) * H['vol'] * s))
def halo_lens(n, R, Mlens, rc, **k):
    lo, hi = 0.3 * Mlens, 40 * Mlens
    for _ in range(45):
        m = math.sqrt(lo * hi)
        if lensmass(halo(n, R, m, rc, nr=1500, **k)) < Mlens: lo = m
        else: hi = m
    return halo(n, R, math.sqrt(lo * hi), rc, **k)


class Sim:
    """halos: list of (H, position, velocity). cold: 'clock' (no heat), 'clock_heat' (heat kept), 'bodies' (twin), 'nopressure' (sabotage)."""
    def __init__(self, halos, box, dx, cold='clock', G=G0, npart=250000, nswarm=3000, seed=1):
        def good(n):
            n = int(math.ceil(n / 2) * 2)
            while True:
                m = n
                for p in (2, 3, 5):
                    while m % p == 0: m //= p
                if m == 1: return n
                n += 2
        self.dx, self.cold = dx, cold; self.shape = tuple(good(b / dx) for b in box); self.N = int(np.prod(self.shape)); nx, ny, nz = self.shape
        X, Y, Z = np.meshgrid(*[(np.arange(n) + 0.5 - n / 2) * dx for n in self.shape], indexing='ij'); sub = [(a, b, c) for a in (-.25, .25) for b in (-.25, .25) for c in (-.25, .25)]
        rc = np.zeros(self.shape); mc = np.zeros((3,) + self.shape); S = np.zeros(self.shape); rg = np.zeros(self.shape); mg = np.zeros((3,) + self.shape); Pg = np.zeros(self.shape); best = np.full(self.shape, np.inf); Kn = np.zeros(self.shape)
        rng = np.random.default_rng(seed); self.halos = halos; px, pv, pm = [], [], []; sx, sv, sid = [], [], []
        for q, (H, x0, v0) in enumerate(halos):
            a = np.zeros(self.shape); b = np.zeros(self.shape); c = np.zeros(self.shape)
            for s in sub:
                r = np.sqrt((X - x0[0] + s[0] * dx) ** 2 + (Y - x0[1] + s[1] * dx) ** 2 + (Z - x0[2] + s[2] * dx) ** 2)
                a += np.interp(r, H['r'], H['rho'], right=0) / 8; b += np.interp(r, H['r'], H['rhog'], right=0) / 8; c += np.interp(r, H['r'], H['Pg'], right=0) / 8
            a *= H['Mc'] / (a.sum() * dx ** 3); b *= H['Mg'] / (b.sum() * dx ** 3)
            r = np.sqrt((X - x0[0]) ** 2 + (Y - x0[1]) ** 2 + (Z - x0[2]) ** 2); w = r < best; best = np.where(w, r, best); Kn = np.where(w, H['K'], Kn)
            rc += a; S += a * H['K']; rg += b; Pg += c
            for i in range(3): mc[i] += a * v0[i]; mg[i] += b * v0[i]
            for num, lx, lv, frac in ((npart if cold == 'bodies' else 0, px, pv, 1.0), (nswarm, sx, sv, 0.3)):
                if not num: continue
                cm = np.cumsum(H['rho'] * H['vol'] * (H['r'] < frac * H['R'] + 1e-9)); u = rng.random(num) * cm[-1]; ra = np.interp(u, cm, H['r'])
                hv = np.interp(ra, H['r'], H['h']); s2 = rng.beta(1.5, H['n'] - 0.5, num) if H['n'] > 0.5 else np.ones(num); sp = np.sqrt(2 * hv * s2)
                e1 = rng.normal(size=(num, 3)); e1 /= np.linalg.norm(e1, axis=1)[:, None]; e2 = rng.normal(size=(num, 3)); e2 /= np.linalg.norm(e2, axis=1)[:, None]
                lx.append(e1 * ra[:, None] + np.array(x0)); lv.append(e2 * sp[:, None] + np.array(v0))
            if cold == 'bodies': pm.append(np.full(npart, H['Mc'] / npart))
            sid.append(np.full(nswarm, q))
        f32 = lambda a: mx.array(np.asarray(a, dtype=np.float32)); n = halos[0][0]['n']; self.n = n
        self.rfc = 1e-6 * rc.max(); self.rfg = 1e-6 * rg.max(); pfg = 1e-9 * Pg.max(); gm = 1 + 1.0 / n; self.fl = []
        if cold != 'bodies':
            r1 = np.maximum(rc, self.rfc); K = np.where(rc > 0, S / np.maximum(rc, 1e-30), Kn)
            if cold == 'nopressure': K = K * 1e-3
            if cold == 'clock_heat': e = K * r1 ** gm / (gm - 1) + 0.5 * (mc ** 2).sum(0) / r1
            else: e = r1 * K
            U = np.concatenate([r1.ravel(), mc.reshape(3, -1).ravel(), e.ravel()]); self.clock = Fluid(f32(U), self.shape, gm, 0 if cold == 'clock_heat' else 1, self.rfc, 1e-10 * (Kn.max() * rc.max() ** gm)); self.fl.append(self.clock)
        else: self.clock = None
        r1 = np.maximum(rg, self.rfg); P1 = np.maximum(Pg, pfg); U = np.concatenate([r1.ravel(), mg.reshape(3, -1).ravel(), (P1 / (5 / 3 - 1) + 0.5 * (mg ** 2).sum(0) / r1).ravel()])
        self.gas = Fluid(f32(U), self.shape, 5 / 3, 0, self.rfg, pfg); self.fl.append(self.gas)
        cen = np.array([h[1] for h in halos]); cv = np.array([h[2] for h in halos])
        self.x = f32(np.concatenate([cen] + sx + px)); self.v = f32(np.concatenate([cv] + sv + pv)); self.ng = len(halos); self.ns = nswarm; self.nb = npart if cold == 'bodies' else 0
        self.pm = f32(np.concatenate(pm)) if pm else None; self.first = self.ng + self.ng * nswarm
        self.grav = Gravity(self.shape, dx, G); self.t = 0.0; self.nstep = 0; self.g = None
        self.M0 = float((rc.sum() + rg.sum()) * dx ** 3)
        self._force()
    def cold_rho(self):
        if self.clock is not None: return self.clock.U[:self.N]
        return deposit(corners(self.x[self.first:], self.shape, self.dx), self.pm, self.N, self.dx)
    def _force(self):
        self.rho_c = self.cold_rho(); self.g, self.phi = self.grav.acc(self.rho_c + self.gas.U[:self.N]); self.cor = corners(self.x, self.shape, self.dx); self.ap = interp(self.g, self.cor)
    def step(self, cfl=0.55, dtmax=0.01):
        sp = max(float(f.speed()) for f in self.fl); dt = min(cfl * self.dx / sp * 1.7, dtmax); h = 0.5 * dt
        for f in self.fl: f.kick(self.g, h)
        self.v = self.v + self.ap * h; self.x = self.x + self.v * dt
        for f in self.fl: f.step(dt / self.dx)
        self._force()
        for f in self.fl: f.kick(self.g, h)
        self.v = self.v + self.ap * h
        mx.eval(self.x, self.v, self.g, self.ap, *[f.U for f in self.fl]); self.t += dt; self.nstep += 1
        return dt
    def maps(self):
        s = self.shape; c = np.array(self.rho_c).reshape(s).astype(np.float64); g = np.array(self.gas.U[:self.N]).reshape(s).astype(np.float64)
        return c.sum(2) * self.dx, g.sum(2) * self.dx, (g ** 2).sum(2) * self.dx
    def totals(self):
        dv = self.dx ** 3; m = float(mx.sum(self.rho_c)) * dv + float(mx.sum(self.gas.U[:self.N])) * dv; p = np.zeros(3)
        for f in self.fl: p += np.array(mx.sum(f.U[self.N:4 * self.N].reshape(3, self.N), axis=1)) * dv
        if self.clock is None: p += np.array(mx.sum(self.v[self.first:] * self.pm[:, None], axis=0))
        return m, p


def smooth(m, dx, sig):
    from scipy.ndimage import gaussian_filter
    return gaussian_filter(m, sig / dx, mode='constant')
def peaks(m, dx, frac=0.1):
    """every cell above its eight neighbours and above frac of the highest, refined by parabolas; positions in Mpc"""
    a = m[1:-1, 1:-1]; ok = a > frac * m.max()
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            if i or j: ok &= a > m[1 + i:m.shape[0] - 1 + i, 1 + j:m.shape[1] - 1 + j]
    out = []
    for i, j in np.argwhere(ok) + 1:
        q = []
        for lo, mi, hi in ((m[i - 1, j], m[i, j], m[i + 1, j]), (m[i, j - 1], m[i, j], m[i, j + 1])):
            c = lo - 2 * mi + hi; q.append(0.5 * (lo - hi) / c if c < 0 else 0.0)
        out.append(((i + q[0] + 0.5 - m.shape[0] / 2) * dx, (j + q[1] + 0.5 - m.shape[1] / 2) * dx, m[i, j]))
    return sorted(out, key=lambda p: -p[2])
