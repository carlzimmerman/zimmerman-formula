"""TCL3 library: a lumpy galaxy cluster in three dimensions under the threshold clock. FROZEN_CRITERIA.md (d15d7ca8c4), section 2. Softening 10 kpc, not the page's 20 (DEPARTURES.md D1).
Every force is a plain sum over all points on the graphics chip (mlx). Units kpc, km/s, Msun; time in kpc/(km/s) = 0.977792 Gyr.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, json, time; sys.dont_write_bytecode = True
import numpy as np, mlx.core as mx
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); BIG = ROOT + "/_external_data/tcl3"; os.makedirs(BIG + "/runs", exist_ok=True)
sys.path.insert(0, HERE + "/../TCL2_growing_cluster"); import tcl2_lib as T
G, TU, H0, F, OM, OL, RM, RCOLD, A0, BODY, KL, Hof, aoft, tofa, grow = T.G, T.TU, T.H0, T.F, T.OM, T.OL, T.RM, T.RCOLD, T.A0, T.BODY, T.KL, T.Hof, T.aoft, T.tofa, T.grow
RAD = np.array([50., 100., 150., 200., 300., 500., 1000.]); FC = F / (1 + F)
# ---------------------------------------------------------------- sums on the graphics chip. t: targets x y z share^2, s: sources x y z m, sc: cold mass, se: share^2 of the softening, p: softening^2, reach^2; sv: velocity
_h = "uint i = thread_position_in_grid.x, y = thread_position_in_grid.y, K = threads_per_grid.y; uint n = s_shape[0]; uint j0 = uint((ulong(n) * y) / K), j1 = uint((ulong(n) * (y + 1)) / K), o = i * K + y; const device float4* S = (const device float4*)s; const device float4* Q = (const device float4*)t; float3 xi = Q[i].xyz; float e2 = 0.5f * p[0], ei = Q[i].w; float3 a = 0.0f, c = 0.0f;"
_g = "float4 P = S[j]; float3 d = P.xyz - xi; float r2 = dot(d,d); float q = fast::rsqrt(r2 + e2*(ei + se[j])); float w = q*q*q; a += d*(w*P.w); c += d*(w*sc[j]);"
_o = "out[6*o] = a.x; out[6*o+1] = a.y; out[6*o+2] = a.z; out[6*o+3] = c.x; out[6*o+4] = c.y; out[6*o+5] = c.z;"
_KG = mx.fast.metal_kernel(name="tcl3_g2", input_names=["t", "s", "sc", "se", "p"], output_names=["out"], source=_h + "for (uint j = j0; j < j1; j++) {" + _g + "}" + _o)
_KV = mx.fast.metal_kernel(name="tcl3_v2", input_names=["t", "s", "sc", "se", "sv", "p"], output_names=["out", "vel"], source=_h + "const device float4* V = (const device float4*)sv; float4 u = 0.0f; float ih = 1.0f/p[1]; for (uint j = j0; j < j1; j++) {" + _g + "float y_ = 1.0f - r2*ih; if (y_ > 0.0f) { float k = y_*y_*sc[j]; u += float4(k*V[j].xyz, k); } }" + _o + "vel[4*o] = u.x; vel[4*o+1] = u.y; vel[4*o+2] = u.z; vel[4*o+3] = u.w;")
_KM = mx.fast.metal_kernel(name="tcl3_m2", input_names=["t", "s", "sc", "p"], output_names=["out"], source="uint i = thread_position_in_grid.x; uint n = s_shape[0]; const device float4* S = (const device float4*)s; const device float4* Q = (const device float4*)t; float3 xi = Q[i].xyz; float m = 0.0f; for (uint j = 0; j < n; j++) { float3 d = S[j].xyz - xi; if (dot(d,d) < p[0]) m += sc[j]; } out[i] = m;")
f1 = lambda x: mx.array(np.asarray(x, np.float32)); CH = 40000
def f4(x, w): b = np.empty((len(x), 4), np.float32); b[:, :3] = x; b[:, 3] = w; return b
def chunks(n):
    k = max(1, math.ceil(n / CH)); q = [n * j // k for j in range(k + 1)]; return list(zip(q[:-1], q[1:]))
class Points:
    """all points as the chip sees them: places about a centre, masses, cold masses, softening shares, velocities. Lists of targets shorter than 16 are filled up (the chip keeps very short lists elsewhere); short lists of targets share out the sources over more threads"""
    def __init__(s, m, cold, ef): s.b = f4(np.zeros((len(m), 3)), m); s.w = np.zeros((len(m), 4), np.float32); s.sc, s.se, s.sv = f1(m * cold), f1(ef ** 2), None
    def place(s, x, c0): np.subtract(x, c0, out=s.b[:, :3], casting="same_kind"); s.s = mx.array(s.b)
    def speed(s, v): s.w[:, :3] = v; s.sv = mx.array(s.w)
    def sums(s, xt, et2, e, h=None):
        """total and cold pull at xt (times 1/G); with h also the cold matter's mean velocity within h, times its weight, and the weight"""
        A, U = [], []; nt = len(xt); p = f1([e * e, (h or 1.) ** 2])
        if nt == 0: return np.zeros((0, 6)), np.zeros((0, 4))
        if nt < 16: xt = np.concatenate([xt, np.repeat(xt[-1:], 16 - nt, 0)]); et2 = np.r_[et2, np.repeat(et2[-1:], 16 - nt)]
        for k, e_ in chunks(len(xt)):
            t = mx.array(f4(xt[k:e_], et2[k:e_])); n = e_ - k; K = max(1, min(64, 8192 // n)); kw = dict(grid=(n, K, 1), threadgroup=(16, 1, 1))
            if h is None: o = _KG(inputs=[t, s.s, s.sc, s.se, p], output_shapes=[(n, K, 6)], output_dtypes=[mx.float32], **kw)
            else: o = _KV(inputs=[t, s.s, s.sc, s.se, s.sv, p], output_shapes=[(n, K, 6), (n, K, 4)], output_dtypes=[mx.float32] * 2, **kw)
            mx.eval(o); A.append(np.array(o[0]).astype(np.float64).sum(1)); U += [np.array(o[1]).astype(np.float64).sum(1)] if h is not None else []
        return np.concatenate(A)[:nt], (np.concatenate(U)[:nt] if h is not None else None)
def within(xt, X, C, h):
    """cold mass within h of each place"""
    s, sc, p = mx.array(f4(X, C)), f1(C), f1([h * h, 0.]); R = []; nt = len(xt); xt = np.concatenate([xt, np.repeat(xt[-1:], max(0, 16 - nt), 0)])
    for k, e_ in chunks(len(xt)): n = e_ - k; o = _KM(inputs=[mx.array(f4(xt[k:e_], 0.)), s, sc, p], grid=(n, 1, 1), threadgroup=(64, 1, 1), output_shapes=[(n,)], output_dtypes=[mx.float32]); mx.eval(o); R.append(np.array(o[0], np.float64))
    return np.concatenate(R)[:nt]
def push(D, D0, eta=.003):
    """E(D) of TCL2: nothing up to the limit, then max(D0, E/(1 + E)) + eta E = D"""
    b = 1 + eta - D; E = (-b + np.sqrt(b * b + 4 * eta * np.maximum(D, 0))) / (2 * eta); E = np.where(E / (1 + E) < D0, (D - D0) / eta, E); return np.where(D <= D0, 0., E)
# ---------------------------------------------------------------- the start
def spectrum(k):
    """Eisenstein and Hu 1998 without wiggles, k in 1/Mpc, any norm"""
    h = H0 * 10; om, ob = OM * h * h, OM * h * h / (1 + F); fb = ob / om; th = 2.7255 / 2.7; s = 44.5 * math.log(9.83 / om) / math.sqrt(1 + 10 * ob ** .75); al = 1 - .328 * math.log(431 * om) * fb + .38 * math.log(22.3 * om) * fb ** 2
    ge = OM * h * (al + (1 - al) / (1 + (.43 * k * s) ** 4)); q = k / h * th ** 2 / ge; L = np.log(2 * math.e + 1.8 * q); return k ** .965 * (L / (L + (14.2 + 731 / (1 + 62.5 * q)) * q * q)) ** 2
def noise(seed, n, base=128):
    """unit random modes. A finer grid keeps every mode of the 128 grid (below its edge) and gets new ones beyond, so that it is the same cluster seen finer"""
    a = np.fft.rfftn(np.random.default_rng(seed).normal(size=(base, base, base))) / base ** 1.5
    if n == base: return a
    b = np.fft.rfftn(np.random.default_rng(seed + 1000).normal(size=(n, n, n))) / n ** 1.5; h = base // 2; k = np.arange(-(h - 1), h); I = np.ix_(k % n, k % n, np.arange(h)); J = np.ix_(k % base, k % base, np.arange(h)); b[I] = a[J]; return b
def lumpy(kind, seed, n=128, L=81., zi=30., lumps=True):
    """points at zi: x, v (kpc, km/s, about the middle), mass of the place, true where fine"""
    B = BODY[kind]; M0 = (1 + F) * B["Mt"]; rho = RM * 1e9; ai, ao = 1 / (1 + zi), 1 / (1 + B["z"]); g = grow(ai) / grow(ao); f = (OM / ai ** 3 / (OM / ai ** 3 + OL)) ** .55; R = lambda M: (3 * M / (4 * math.pi * rho)) ** (1 / 3)
    kx = 2 * math.pi * np.fft.fftfreq(n, L / n); kz = 2 * math.pi * np.fft.rfftfreq(n, L / n); KX, KY, KZ = np.meshgrid(kx, kx, kz, indexing="ij"); K = np.sqrt(KX ** 2 + KY ** 2 + KZ ** 2); K[0, 0, 0] = 1
    P = spectrum(K); P[0, 0, 0] = 0; th = lambda y: 3 * (np.sin(y) - y * np.cos(y)) / y ** 3; q = np.linspace(-9, 4, 6000); kk = np.exp(q); s8 = np.trapz(spectrum(kk) * th(kk * 8 / (H0 * 10)) ** 2 * kk ** 3, q) / (2 * math.pi ** 2) if hasattr(np, "trapz") else np.trapezoid(spectrum(kk) * th(kk * 8 / (H0 * 10)) ** 2 * kk ** 3, q) / (2 * math.pi ** 2)
    P *= .81 ** 2 / s8 * (grow(ao) / grow(1.)) ** 2 / L ** 3                                     # power per mode at z_obs
    w = np.full(K.shape, 2.); w[..., 0] = 1; w[..., -1] = 1 if n % 2 == 0 else 2
    ph = np.exp(-1j * (KX + KY + KZ) * L / 2); W = th(K * R(M0)); s2 = (w * P * W ** 2).sum(); dk = noise(seed, n) * np.sqrt(P) if lumps else 0 * P + 0j
    c = (w * (dk * np.conj(ph)).real * W).sum(); dk = dk + P * W * ph / s2 * (1.686 - c)         # one condition: the mean excess in the ball of M0 round the middle
    psi = np.stack([np.fft.irfftn(1j * k / K ** 2 * dk, s=(n, n, n), axes=(0, 1, 2)) * n ** 3 for k in (KX, KY, KZ)], -1); x = (np.stack(np.meshgrid(*[np.arange(n) * L / n] * 3, indexing="ij"), -1) - L / 2)
    m = rho * (L / n) ** 3; blk = lambda a: a.reshape(n // 2, 2, n // 2, 2, n // 2, 2, 3).transpose(0, 2, 4, 1, 3, 5, 6).reshape(-1, 8, 3); xb, pb = blk(x), blk(psi); rb = np.linalg.norm(xb.mean(1), axis=1); fi = rb < R(1.5 * M0); co = ~fi & (rb < R(6 * M0))
    q_, p_, mm, fine = np.concatenate([xb[fi].reshape(-1, 3), xb[co].mean(1)]), np.concatenate([pb[fi].reshape(-1, 3), pb[co].mean(1)]), np.r_[np.full(8 * fi.sum(), m), np.full(co.sum(), 8 * m)], np.r_[np.ones(8 * fi.sum(), bool), np.zeros(co.sum(), bool)]
    H = Hof(ai); X = 1000 * ai * (q_ + g * p_); return X, H * X + 1000 * ai * H * f * g * p_, mm, fine, dict(sigma=math.sqrt(s2), drawn=float(c), m=m, places=len(mm))
def smooth(kind, e, n=128, L=81., zi=30.):
    """TCL2's round start on the same grid, fine and coarse as in lumpy(): mean excess 1.686 (M/M0)^-e inside M"""
    B = BODY[kind]; M0 = (1 + F) * B["Mt"]; rho = RM * 1e9; ai, ao = 1 / (1 + zi), 1 / (1 + B["z"]); g = grow(ai) / grow(ao); f = (OM / ai ** 3 / (OM / ai ** 3 + OL)) ** .55; R = lambda M: (3 * M / (4 * math.pi * rho)) ** (1 / 3); m = rho * (L / n) ** 3
    x = np.stack(np.meshgrid(*[np.arange(n) * L / n] * 3, indexing="ij"), -1) - L / 2 + L / n / 2; xb = x.reshape(n // 2, 2, n // 2, 2, n // 2, 2, 3).transpose(0, 2, 4, 1, 3, 5, 6).reshape(-1, 8, 3); rb = np.linalg.norm(xb.mean(1), axis=1); fi = rb < R(1.5 * M0); co = ~fi & (rb < R(6 * M0)); q = np.concatenate([xb[fi].reshape(-1, 3), xb[co].mean(1)]); fine = np.r_[np.ones(8 * fi.sum(), bool), np.zeros(co.sum(), bool)]
    M = 4 * math.pi / 3 * rho * np.linalg.norm(q, axis=1) ** 3; d = 1.686 * (np.maximum(M, .02 * M0) / M0) ** -e * g; y = 1000 * ai * q * ((1 + d) ** (-1 / 3))[:, None]; return y, Hof(ai) * y * (1 - f * d / 3)[:, None], np.where(fine, m, 8 * m), fine, dict(places=len(q), m=m)
# ---------------------------------------------------------------- the run
class Body:
    """the gas and stars of the cluster: one heavy point with the observed profile, which grows"""
    def __init__(s, B):
        s.lr, s.lm, s.Mt, s.Ho, s.M, s.x, s.v = np.log(np.array(B["r"], float)), np.log(np.array(B["m"], float) / B["m"][-1]), B["Mt"], Hof(1 / (1 + B["z"])), 0., np.zeros(3), np.zeros(3); s.tab = s.shape(np.arange(0, 4004) * .5)
    def R(s, H): return 2000 * (max(s.M, .01 * s.Mt) / s.Mt) ** (1 / 3) * ((s.Ho / H) ** (2 / 3) if H else 1.)
    def shape(s, r):
        l = np.log(np.maximum(r, 1e-9)); y = np.interp(l, s.lr, s.lm); return np.exp(np.where(l < s.lr[0], s.lm[0] + (l - s.lr[0]) * (s.lm[1] - s.lm[0]) / (s.lr[1] - s.lr[0]), y))
    def pull(s, d, Rb):
        """1/G times pull of the body on points at d from it; inside 10 kpc falling to nothing. The share inside from a table every half kpc"""
        q = np.maximum(np.sqrt(np.einsum("ij,ij->i", d, d)), 10.); u = np.minimum(q * (4000 / Rb), 4001.); j = u.astype(np.int32); w = s.tab[j]; w = w + (u - j) * (s.tab[j + 1] - w); return d * (-s.M * w / (q * q * q))[:, None]
def run(st, kind, foot, tau=0, pushon=True, y0=.08, eta=.003, eps=10., zs=2., seed_body=True, span=2., dsnap=.05, still=False, D0=None, t1=None, dtm=.05, acc=.05, hv=150., log=None, body=None, fixed=False):
    """st: x, v, m, fine. Returns the reading. Each point has its own step, a power of two of the common one (at most 1/512); every force is summed over all points"""
    B = BODY[kind]; X, V, m, fine = st[:4]; n = len(m); x = np.concatenate([X, X]); v = np.concatenate([V, V]); mt = np.concatenate([m * FC, m * (1 - FC)]); cold = np.r_[np.ones(n, bool), np.zeros(n, bool)]; ef = np.where(np.r_[fine, fine], 1., 2.)
    if still: k = np.r_[np.ones(n, bool), np.zeros(n, bool)]; x, v, mt, cold, ef = x[k], v[k], m.copy(), cold[k], ef[k]
    b = body or Body(B); a0 = A0[foot]; ao = 1 / (1 + B["z"]); t = 0. if still else tofa(1 / 31.); t1 = t1 if t1 else tofa(ao); D00 = y0 / (1 + y0) if D0 is None else D0; lam = 0. if still else H0 ** 2 * OL; ts = [t1 - k * dsnap / TU for k in range(int(round(span / dsnap)), -1, -1)]; tb = tofa(1 / (1 + zs)); extra = [tofa(1 / (1 + z)) for z in (4, 3, 2, 1.5, 1, .7, .5, .35, .2, .1) if tofa(1 / (1 + z)) < ts[0] - 1e-3] if not still else []; out, hist, w0, seeded = [], [], time.time(), body is not None; ev = [0, 0]; Z = Points(mt, cold, ef); LM, LB = 9, 4; NS = 2 ** LM
    def env(t):
        if still: return 0., D00, 0., 0., eps
        a = aoft(t); H = Hof(a); return H, D00 * H / H0, 4 * math.pi / 3 * RCOLD / a ** 3, 4 * math.pi / 3 * RM / a ** 3, min(eps, eps * 3 * a)
    def force(i, t):
        H, D, bc, bm, e = env(t); c0 = b.x if seeded else np.zeros(3); Z.place(x, c0); xi, ci, e2 = x[i], cold[i], ef[i] ** 2; W = None; ev[0] += len(i); ev[1] += 1
        if tau > 0:
            Z.speed(v); A = np.empty((len(i), 6)); W = np.zeros((len(i), 3)); A[ci], U = Z.sums(xi[ci] - c0, e2[ci], e, hv); W[ci] = U[:, :3] / np.maximum(U[:, 3:], 1e-30); A[~ci] = Z.sums(xi[~ci] - c0, e2[~ci], e)[0]
        else: A = Z.sums(xi - c0, e2, e)[0]
        ac = G * A[:, :3] + lam * xi
        if b.M > 0: ac += G * b.pull(xi - b.x, b.R(H))
        if pushon: ge = G * A[ci, 3:] + G * bc * xi[ci]; q = np.sqrt((ge * ge).sum(1)) + 1e-30; ac[ci] -= (a0 * push(q / a0, D, eta) / q)[:, None] * ge
        return ac, W
    def bodypull(t): return -G * (mt @ b.pull(x - b.x, b.R(env(t)[0]))) / max(b.M, 1.) + lam * b.x
    def pec(i, ac, t): _, _, _, bm, e = env(t); y = ac + (G * bm - lam) * x[i]; return acc ** .5 * np.sqrt(e * ef[i] / (np.sqrt(np.einsum("ij,ij->i", y, y)) + 1e-30))
    lev = lambda w: np.clip(np.ceil(np.log2(w)), 0, LM).astype(np.int8)
    def join(t):
        nonlocal x, v, mt, cold, ef, a, Z
        H = env(t)[0]; new = False
        while True:
            k = ~cold & (((x - b.x) ** 2).sum(1) < b.R(H) ** 2)
            if not k.any(): break
            dm = mt[k].sum(); b.v = (b.M * b.v + (mt[k, None] * v[k]).sum(0)) / (b.M + dm); b.M += dm; k = ~k; x, v, mt, cold, ef, a = x[k], v[k], mt[k], cold[k], ef[k], a[k]; new = True
        if new: Z = Points(mt, cold, ef)
    def read(t):
        H = env(t)[0]; r = np.sqrt(((x - b.x) ** 2).sum(1)); Rb = b.R(H); k = r < 700; xk = x[k & cold]; c = np.array([mt[cold & (r < R)].sum() for R in RAD]); o = np.array([mt[~cold & (r < R)].sum() for R in RAD]) + b.M * b.shape(RAD * 2000 / Rb); near = xk[((xk - b.x) ** 2).sum(1) < 500 ** 2]; dens = None
        if len(near): w = within(near - b.x, xk - b.x, mt[k & cold], 100.); j = int(w.argmax()); y = near[j]; ry = np.sqrt(((x - y) ** 2).sum(1)); dens = [float(np.linalg.norm(y - b.x)), float(w[j]), float(mt[~cold & (ry < 100)].sum() + b.M * b.shape(np.array([max(100., np.linalg.norm(y - b.x))]) * 2000 / Rb)[0])]
        rs = np.sort(r); o_ = np.argsort(r); Mc = np.cumsum(mt[o_]) + b.M * b.shape(rs * 2000 / Rb); rc = 3 * (H or H0) ** 2 / (8 * math.pi * G); z = np.flatnonzero(Mc / (4 * math.pi / 3 * rs ** 3) > 200 * rc); M200 = float(Mc[z[-1]]) if len(z) else 0.; return dict(t=t * TU, c=c.tolist(), o=o.tolist(), dens=dens, M200=M200, Mb=b.M)
    if fixed: b.x = np.zeros(3)
    a, W = force(np.arange(len(x)), t); marks = sorted(set(ts + extra + ([tb] if not still and seed_body else []))); marks = [q for q in marks if q > t + 1e-9]; ab = np.zeros(3); tops = 0
    while marks:
        H = env(t)[0]; top = min(dtm / TU, .02 / H if H else 1e9); k = max(1, math.ceil((marks[0] - t) / top - 1e-9)); top = (marks[0] - t) / k; h = top / NS; move = b.M > 0 and not fixed; hb = top / 2 ** LB
        lv = lev(top / pec(np.arange(len(x)), a, t)); dl = top / 2. ** lv; v += (.5 * dl)[:, None] * a; s = 0; tt = t; tops += 1
        if move: b.v = b.v + .5 * hb * ab
        while s < NS:
            j = 2 ** (LM - max(int(lv.max()), LB if move else 0)); s += j; x += (j * h) * v; t = tt + s * h if s < NS else tt + top; low = LM - ((s & -s).bit_length() - 1)
            if move: b.x = b.x + (j * h) * b.v
            e = np.flatnonzero(lv >= low)
            if len(e):
                ae, W = force(e, t); de = dl[e]; ve = v[e] + (.5 * de)[:, None] * ae
                if tau > 0: c = cold[e]; ve[c] = W[c] + (ve[c] - W[c]) * np.exp(-de[c] * TU / tau)[:, None]
                if s < NS: l = lv[e]; wn = lev(top / pec(e, ae, t)); up = (wn < l) & (l - 1 >= low); l = np.where(wn > l, wn, np.where(up, l - 1, l)).astype(np.int8); lv[e] = l; de = top / 2. ** l; dl[e] = de; ve += (.5 * de)[:, None] * ae
                v[e] = ve; a[e] = ae
            if move and LB >= low: ab = bodypull(t); b.v = b.v + (.5 if s == NS else 1.) * hb * ab
        if seeded: join(t)
        if marks and t >= marks[0] - 1e-9:
            q = marks.pop(0)
            if not seeded and seed_body and q >= tb - 1e-9:
                ic = np.flatnonzero(cold); w = within(x[ic], x[ic], mt[ic], 200.); b.x = x[ic[int(w.argmax())]].copy(); b.v = v[ic][((x[ic] - b.x) ** 2).sum(1) < 200 ** 2].mean(0); seeded = True; join(t); ab = bodypull(t); a, W = force(np.arange(len(x)), t)
            if seeded: o = read(t); (out if q >= ts[0] - 1e-9 else hist).append(o)
            if log and (q < ts[0] or len(out) % 10 == 1): log("  t %.2f Gyr, z %.2f: points %d, common steps %d, calls %d, all-point sums %.0f, deepest level %d%s, %.0f s" % (t * TU, 0 if still else 1 / aoft(t) - 1, len(x), tops, ev[1], ev[0] / len(x), lv.max(), "; M200 %.2e, body %.2f of the wanted, K/K_law at 100 kpc %.2f" % (o["M200"], b.M / b.Mt, G * o["c"][1] / (a0 * 1e4) / KL(G * o["o"][1] / (a0 * 1e4))) if seeded else "", time.time() - w0))
    if not out: return dict(_x=x, _v=v, _m=mt, _c=cold, steps=ev[1], sec=time.time() - w0)
    c, o = np.array([z["c"] for z in out]), np.array([z["o"] for z in out]); K, bb = G * c / (a0 * RAD ** 2), G * o / (a0 * RAD ** 2); q = K / KL(bb); d = np.array([[z["dens"][1], z["dens"][2], z["dens"][0]] for z in out if z["dens"]]); qd = G * d[:, 0] / (a0 * 1e4) / KL(G * d[:, 1] / (a0 * 1e4)) if len(d) else np.zeros(1)
    return dict(kind=kind, foot=foot, tau=tau, push=bool(pushon), q=q.mean(0).tolist(), qall=q.tolist(), qlast=q[len(q) // 2:].mean(0).tolist(), qmax=q.max(0).tolist(), qdens=float(qd.mean()), qdensall=qd.tolist(), off=float(d[:, 2].mean()) if len(d) else 0., K=K.mean(0).tolist(), b=bb.mean(0).tolist(), M200=out[-1]["M200"], body=b.M / b.Mt, hist=hist, last=out, steps=ev[1], evals=ev[0], sec=time.time() - w0, mom=float(np.linalg.norm((mt[:, None] * v).sum(0) + b.M * b.v) / (mt * np.sqrt((v * v).sum(1))).sum()), _x=x, _v=v, _m=mt, _c=cold, _b=(b.x, b.v, b.M))
