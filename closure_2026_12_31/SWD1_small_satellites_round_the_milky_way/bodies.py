# SWD1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""SWD1: the host's table and the satellites at the start. Units kpc, km/s, Msun. Host, satellites and orbits are those of LBL1's test_c.py (imported, its print kept shut).
Everything is enlarged: lengths f times, masses f^2, times and speeds sqrt(f); no pull changes.
   python3 -B bodies.py NAME RHBIG N DRAW WIDTH [ord]     NAME as in the list, RHBIG the half-light radius after enlarging (f = RHBIG/Rh), WIDTH edge of the halo in Rh
   python3 -B bodies.py cluster                           LBL3's own table in this format (only to check the copy against LBL3's program)"""
import sys, os, io, contextlib, importlib.util, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, '..', '..', '_external_data', 'swd1')
def quiet(path, name):
    sp = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(sp); a, sys.argv = sys.argv, [path]
    try:
        with contextlib.redirect_stdout(io.StringIO()): sp.loader.exec_module(m)
    finally: sys.argv = a
    return m
_T = []
def T():
    if not _T: _T.append(quiet(os.path.join(HERE, '..', 'LBL1_the_label_from_fields', 'test_c.py'), 'swd1_tc'))
    return _T[0]
G, a0, D0, eps, b = 4.30197e-6, 3490.54, 0.0740741, 0.003, 0.0752
def root(D):
    B = 1 + eps - D; S = np.sqrt(B * B + 4 * eps * D)
    return np.where(B > 0, 2 * D / np.maximum(B + S, 1e-300), (S - B) / (2 * eps))
def E(D):
    D = np.asarray(D, float); return np.where(D <= D0, 0.0, np.minimum((D - D0) / eps, root(D)))
def bSp(D):
    t = np.clip(2 * np.asarray(D, float) / D0 - 1, 0, 1); return 12 * b * t * (1 - t) / D0
def Dlaw(g):
    """at rest: E - D = g, D = max(D0, E/(1+E)) + eps E"""
    lo = np.zeros_like(g); hi = np.full_like(g, 1e4)
    for _ in range(200):
        e = .5 * (lo + hi); f = e - (np.maximum(D0, e / (1 + e)) + eps * e); lo = np.where(f < g, e, lo); hi = np.where(f < g, hi, e)
    return np.maximum(D0, e / (1 + e)) + eps * e
def cum(y, x): return np.concatenate([[0], np.cumsum(.5 * (y[1:] + y[:-1]) * np.diff(x))])
def info(name):
    V = T().V7; i = V.name.index(name); return dict(Rh=V.Rh[i], Ms=V.Ms[i], near=V.near[i], far=V.far[i])
# ---- the host
def host():
    """on LBL1's radii: stars, calm charge at rest on the law out to the edge, none beyond; pull, potential, push less wall, depths, climb, density of the calm charge"""
    H = T().H; r = H.r; M = H.ms + H.mc; g = G * M / r ** 2; c = cum(g, r); phi = -(c[-1] - c) - G * M[-1] / r[-1]; i = int(np.flatnonzero(r <= H.edge)[-1])
    rho = np.gradient(H.mc, r) / (4 * np.pi * r ** 2); rho[i - 1:] = np.where(r[i - 1:] <= H.edge, rho[i - 2], 0)
    return dict(r=r, M=M, g=g, phi=phi, D=H.D, Y=H.Y, W=H.W, P=H.P, rho=rho, edge=H.edge, pu=a0 * (E(H.D) - bSp(H.D)))
def write_host(f, reach, out):
    h = host(); n = 8192; dR = reach / (n - 2); x = np.arange(n) * dR; x[0] = h['r'][0]; L = lambda k: np.interp(x, h['r'], h[k]); z = np.zeros(n)
    D = L('D'); cols = [z, D, z, L('Y') * f, L('W') * f, L('P') * f, z, z, z + 1, L('g'), L('rho') / f, L('phi') * f, a0 * (E(D) - bSp(D))]
    with open(out, 'wb') as q:
        q.write(np.array([n, 13], np.int32).tobytes()); q.write(np.array([dR * f, 1.5 * h['edge'] * f, 1.3 * h['edge'] * f, h['edge'] * f / 5, f]).tobytes()); q.write(np.stack(cols, 1).astype(np.float64).tobytes())
def write_cluster():
    src = open(os.path.join(DATA, '..', 'lbl3', 'cluster.tab'), 'rb').read(); n, c = np.frombuffer(src[:8], np.int32); t = np.frombuffer(src[8:]).reshape(n, c).copy(); R = np.arange(n) * 1.
    pu = a0 * (np.where(R < 3200, E(t[:, 0] + t[:, 1]), 0) - bSp(t[:, 1])); t[:, 10] *= 6 / 7
    with open(os.path.join(DATA, 'cluster.tab'), 'wb') as q:
        q.write(np.array([n, 13], np.int32).tobytes()); q.write(np.array([1., 1600., 1400., 256., 1.]).tobytes()); q.write(np.concatenate([t, pu[:, None]], 1).tobytes())
# ---- a satellite
def profile(name, f, width, ordinary=False, p=4):
    """enlarged satellite on fine radii: stars Hernquist, cold charge at rest on the law out to width Rh (LBL1's Halo). ordinary: the same cold mass and the same
    density in the middle, its edge not cut but faded, density times exp(-(r/rc)^p), so that speeds from Eddington's formula exist"""
    o = info(name); Rh, M = o['Rh'] * f, o['Ms'] * f * f; a = Rh / 1.8153; r = np.unique(np.concatenate([np.geomspace(1e-4 * a, 3000 * a, 40001), [width * Rh]])); ms = M * (r / (r + a)) ** 2; ed = width * Rh
    inn = r <= ed * (1 + 1e-12); mc = np.where(inn, Dlaw(G * ms / (r * r * a0)) * a0 * r * r / G, 0.); mc = np.maximum.accumulate(mc); tot = mc[-1]
    if ordinary:
        full = Dlaw(G * ms / (r * r * a0)) * a0 * r * r / G; rho = np.gradient(full, r) / (4 * np.pi * r * r); lo, hi = .5 * ed, 2 * ed
        for _ in range(60):
            rc = .5 * (lo + hi); q = cum(4 * np.pi * r * r * rho * np.exp(-np.minimum((r / rc) ** p, 700)), r)[-1]; lo, hi = (rc, hi) if q < tot else (lo, rc)
        rho = rho * np.exp(-np.minimum((r / rc) ** p, 700)); mc = cum(4 * np.pi * r * r * rho, r)
    else: rho = None
    return dict(name=name, f=f, Rh=Rh, a=a, M=M, r=r, ms=ms, mc=mc, edge=ed, tot=tot, rho=rho, o=o)
def eddington(r, psi, g, dens, slope):
    """f(e) from density and its slope d rho/d r, isotropic, in the whole potential psi = -phi > 0"""
    d1 = slope / (-g); o = np.argsort(psi); p, d = psi[o], d1[o]; e = np.geomspace(psi[-1] * 1.001, psi[0] * .99999, 1500); w = np.linspace(0, np.pi / 2, 1201); F = np.zeros_like(e)
    for i, ee in enumerate(e): F[i] = np.trapz(np.interp(ee * np.sin(w) ** 2, p, d, left=0) * 2 * np.sqrt(ee) * np.sin(w), w)
    return e, np.gradient(F, e) / (np.sqrt(8) * np.pi ** 2)
def dirs(rng, n):
    z = 2 * rng.random(n) - 1; ph = 2 * np.pi * rng.random(n); s = np.sqrt(1 - z * z); return np.stack([s * np.cos(ph), s * np.sin(ph), z], 1)
def speeds(rng, ps, e, f):
    n = len(ps); f = np.maximum(f, 0); grid = np.linspace(0, 1, 201); fm = np.zeros(n); sp = np.zeros(n); todo = np.arange(n)
    for k in range(0, n, 1000): P = ps[k:k + 1000, None]; vv = grid * np.sqrt(2 * P); fm[k:k + 1000] = (vv ** 2 * np.interp(P - .5 * vv ** 2, e, f, left=0)).max(1) * 1.1
    while len(todo): vv = rng.random(len(todo)) * np.sqrt(2 * ps[todo]); ok = rng.random(len(todo)) * fm[todo] < vv ** 2 * np.interp(ps[todo] - .5 * vv ** 2, e, f, left=0); sp[todo[ok]] = vv[ok]; todo = todo[~ok]
    return sp
def satellite(name, f, N, draw, width, ordinary=False, Ns=8000):
    q = profile(name, f, width, ordinary); r, a, M = q['r'], q['a'], q['M']; seed = sum(ord(c) for c in name) * 1000 + draw * 17 + int(width); rng = np.random.default_rng(seed)
    g = G * (q['ms'] + q['mc']) / r ** 2; c = cum(g, r); psi = G * (M + q['mc'][-1]) / r[-1] + (c[-1] - c)
    rs = M * a / (2 * np.pi * r * (r + a) ** 3); e, fs = eddington(r, psi, g, rs, -rs * (1 / r + 3 / (r + a)))
    h = Ns // 2; u = (np.arange(h) + rng.random(h)) / h * (60 / 61) ** 2; rng.shuffle(u); k = np.sqrt(u); x = a * k / (1 - k)
    X = x[:, None] * dirs(rng, h); V = speeds(rng, np.interp(x, r, psi), e, fs)[:, None] * dirs(rng, h); X = np.concatenate([X, -X]); V = np.concatenate([V, -V])
    k = np.arange(N); g2 = 1.32471795724474602596; ok = np.concatenate([[True], np.diff(q['mc']) > 0]); Rk = np.interp((k + .5) / N * q['mc'][-1], q['mc'][ok], r[ok]); neg = 0.
    z = 2 * ((k / g2 + rng.random()) % 1) - 1; ph = 2 * np.pi * ((k / g2 ** 2 + rng.random()) % 1); s = np.sqrt(1 - z * z); Q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    Y = Rk[:, None] * (np.stack([s * np.cos(ph), s * np.sin(ph), z], 1) @ Q.T); W = np.zeros_like(Y)
    if ordinary:
        e, fc = eddington(r, psi, g, q['rho'], np.gradient(q['rho'], r)); i = (e > np.interp(3 * q['edge'], r, psi)); neg = float(-np.minimum(fc[i], 0).sum() / np.abs(fc[i]).sum())
        h = N // 2; W[:h] = speeds(rng, np.interp(Rk[::2], r, psi), e, fc)[:, None] * dirs(rng, h); Y[:h] = Y[::2]; Y[h:] = -Y[:h]; W[h:] = -W[:h]
    m = np.zeros((Ns + N, 7)); m[:Ns, :3] = X; m[:Ns, 3:6] = V; m[:Ns, 6] = M * (60 / 61) ** 2 / Ns; m[Ns:, :3] = Y; m[Ns:, 3:6] = W; m[Ns:, 6] = q['mc'][-1] / N
    return m, q, neg
def label(name, big, N, draw, width, ordinary=False): return '%s_R%g_w%g_N%d_d%d%s' % (name, big, width, N, draw, '_ord' if ordinary else '')
def write(name, big, N, draw, width, ordinary=False):
    o = info(name); f = big / o['Rh']; tag = label(name, big, N, draw, width, ordinary); out = os.path.join(DATA, 'ic_' + tag + '.bin'); tb = os.path.join(DATA, 'host_%s_R%g.tab' % (name, big))
    if not os.path.exists(tb): write_host(f, 3.2 * max(o['far'], T().H.edge), tb)
    m, q, neg = satellite(name, f, N, draw, width, ordinary)
    with open(out + '.part', 'wb') as w: w.write(np.array([8000, N], np.int32).tobytes()); w.write(np.array([q['Rh'], q['edge'], f]).tobytes()); w.write(m.tobytes())
    os.replace(out + '.part', out); return tag, q, neg, m
if __name__ == '__main__':
    if sys.argv[1] == 'cluster': write_cluster()
    else:
        ordi = len(sys.argv) > 6 and sys.argv[6] == 'ord'; tag, q, neg, m = write(sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), ordi); S = T().Halo(q['r'] / q['f'], q['ms'] / q['f'] ** 2, float(sys.argv[5]) * q['o']['Rh'])
        print('%s: f %.4f, stars %.3g, cold %.4g Msun (LBL1 %.4g, off %+.4f), edge %.3f kpc; orbit %g to %g kpc; %s' % (tag, q['f'], q['M'] / q['f'] ** 2, m[8000:, 6].sum() / q['f'] ** 2, S.N, m[8000:, 6].sum() / q['f'] ** 2 / S.N - 1, q['edge'] / q['f'], q['o']['near'], q['o']['far'], 'negative part of the speed law %.1e' % neg if ordi else 'at rest'))
