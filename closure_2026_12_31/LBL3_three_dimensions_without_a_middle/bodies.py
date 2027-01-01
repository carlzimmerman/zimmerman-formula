# LBL3; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""LBL3: the cluster's table and the galaxies at the start, as RULES.md section 5 asks. Units kpc, km/s, Msun.
   python3 -B bodies.py cluster            writes cluster.tab (used by lbl3.m)
   python3 -B bodies.py GAL N DRAW OUT     writes one galaxy at rest on the law, middle at nought"""
import sys, os, numpy as np
G, a0 = 4.30197e-6, 3490.54
D0, eps, b = 0.0740741, 0.003, 0.0752
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '_external_data', 'lbl3')
def root(D):
    B = 1 + eps - D; S = np.sqrt(B * B + 4 * eps * D)
    return np.where(B > 0, 2 * D / np.maximum(B + S, 1e-300), (S - B) / (2 * eps))
def E(D):
    D = np.asarray(D, float)
    return np.where(D <= D0, 0.0, np.minimum((D - D0) / eps, root(D)))
def bSp(D):
    t = np.clip(2 * np.asarray(D, float) / D0 - 1, 0, 1)
    return 12 * b * t * (1 - t) / D0
def cum(y, x):
    return np.concatenate([[0], np.cumsum(.5 * (y[1:] + y[:-1]) * np.diff(x))])
# ---- the cluster
M200, R200, conc, fcold = 5e14, 1600., 5., 6 / 7
rs = R200 / conc; mc = np.log(1 + conc) - conc / (1 + conc); rhos = M200 / (4 * np.pi * rs ** 3 * mc)
rho = lambda R: rhos / ((R / rs) * (1 + R / rs) ** 2)
Mnfw = lambda R: M200 / mc * (np.log1p(R / rs) - (R / rs) / (1 + R / rs))
LR, LP = [50, 150, 250, 400, 600, 720, 960, 1360, 2000], [0, .0015, .0126, .0534, .2683, .297, .371, .440, .611]
CR, CP = [50, 150, 250, 400, 600, 720], [.388, .2962, .0861, .0657, .0566, 0]
def cluster():
    R = np.concatenate([[1e-3], np.geomspace(1e-2, 20000, 60000)])
    R = np.unique(np.concatenate([R, LR, CR, [3200.]]))
    fl, fc = np.interp(R, LR, LP), np.interp(R, CR, CP)
    # mass: the share is straight between the radii, the profile is exact; integrate the share against dM
    Mt = Mnfw(R); dM = np.diff(Mt)
    Ml = np.concatenate([[0], np.cumsum(.5 * (fl[1:] + fl[:-1]) * dM)]) * fcold
    Mc = np.concatenate([[fc[0] * Mt[0]], fc[0] * Mt[0] + np.cumsum(.5 * (fc[1:] + fc[:-1]) * dM)]) * fcold
    Dl, Dc = G * Ml / (R * R * a0), G * Mc / (R * R * a0)
    def out(y):                       # integral from R outward
        c = cum(y, R); return c[-1] - c
    in_ = R <= 3200.
    yl1 = out(a0 * E(Dl) * in_)       # what the loose charge alone gives to the height of kind 1
    yl2 = out(a0 * E(Dl + Dc) * in_)  # yl of RULES.md: depth of push of the cluster's own settled charge
    w2 = out(a0 * bSp(Dc)) ; 
    p2 = out(a0 * Dc) + G * Mc[-1] / R[-1]
    g = G * Mt / (R * R)
    s2 = (out(rho(R) * g) + 0) / rho(R)
    phi = -G * M200 / mc * np.log1p(R / rs) / R
    return dict(R=R, Mt=Mt, Ml=Ml, Mc=Mc, Dl=Dl, Dc=Dc, y1=yl1, y2=yl2, w2=w2, p2=p2, sig=np.sqrt(s2), fl=fl, fc=fc, phi=phi, rho=rho(R), g=g)
def write_cluster():
    c = cluster(); n = 8192; x = np.arange(n) * 1.0; x[0] = 1e-2
    cols = ['Dl', 'Dc', 'y1', 'y2', 'w2', 'p2', 'sig', 'fl', 'fc', 'g', 'rho', 'phi']
    T = np.stack([np.interp(x, c['R'], c[k]) for k in cols], 1)
    with open(os.path.join(DATA, 'cluster.tab'), 'wb') as f:
        f.write(np.array([n, len(cols)], np.int32).tobytes()); f.write(T.astype(np.float64).tobytes())
    return c
if __name__ == '__main__' and sys.argv[1] == 'cluster':
    c = write_cluster()
    for R in [20, 50, 100, 150, 200, 300, 400, 500, 600, 720, 850, 1000, 1200, 1500, 2000, 2500, 3200, 4000]:
        i = np.searchsorted(c['R'], R)
        print('R %5d  g/a0 %.4f  Dl %.4f  Dc %.4f  Dl+Dc %.4f  y1 %8.0f y2 %8.0f w2 %8.0f p2 %8.0f  sig %6.1f  vround %6.1f  rho_cold %.3e Mc %.3e Ml %.3e' % (R, c['g'][i] / a0, c['Dl'][i], c['Dc'][i], c['Dl'][i] + c['Dc'][i], c['y1'][i], c['y2'][i], c['w2'][i], c['p2'][i], c['sig'][i], np.sqrt(c['g'][i] * R), c['rho'][i] * fcold, c['Mc'][i], c['Ml'][i]))
# ---- a galaxy at rest on the law
GAL = {'3e10': (3e10, 3.0), '1e11': (1e11, 5.0)}
def law(gal):
    M, Re = GAL[gal]; a = Re / 1.8153
    E1 = D0 / (1 - D0); ge = E1 - (D0 + eps * E1)
    Ms = lambda r: M * (r / (r + a)) ** 2
    lo, hi = 1., 2000.
    for _ in range(200):
        r = .5 * (lo + hi)
        if G * Ms(r) / (r * r * a0) > ge: lo = r
        else: hi = r
    return M, Re, a, r, Ms
def Dlaw(g):
    """E - D = g, D = max(D0, E/(1+E)) + eps E"""
    lo = np.zeros_like(g); hi = np.full_like(g, 1e4)
    for _ in range(200):
        e = .5 * (lo + hi); f = e - (np.maximum(D0, e / (1 + e)) + eps * e)
        lo = np.where(f < g, e, lo); hi = np.where(f < g, hi, e)
    return np.maximum(D0, e / (1 + e)) + eps * e
def galaxy(gal, N, draw, Ns=8000):
    M, Re, a, re, Ms = law(gal); rng = np.random.default_rng(1000 * draw + (3 if gal == '3e10' else 11))
    r = np.geomspace(1e-4 * a, 3000 * a, 40001); D = np.where(r <= re, Dlaw(G * Ms(r) / (r * r * a0)), 0)
    Mc = np.where(r <= re, D * a0 * r * r / G, D[r <= re][-1] * a0 * r[r <= re][-1] ** 2 / G)
    Mce = Mc[-1]
    # Eddington for the stars in the pull of stars and cold charge
    g = G * (Ms(r) + Mc) / r ** 2; psi = G * (M + Mce) / r[-1] + (cum(g, r)[-1] - cum(g, r))
    rho_ = M * a / (2 * np.pi * r * (r + a) ** 3); dr = -rho_ * (1 / r + 3 / (r + a))   # d rho / d r
    d1 = dr / (-g)                                                                # d rho / d psi
    o = np.argsort(psi); p, d = psi[o], d1[o]
    e = np.geomspace(psi[-1] * 1.001, psi[0] * .99999, 1500); F = np.zeros_like(e)
    # f(e) = 1/(sqrt8 pi^2) d/de int_0^e (d rho/d psi)/sqrt(e-psi) d psi ; with psi = e sin^2 w
    w = np.linspace(0, np.pi / 2, 1201)
    for i, ee in enumerate(e):
        F[i] = np.trapz(np.interp(ee * np.sin(w) ** 2, p, d, left=0) * 2 * np.sqrt(ee) * np.sin(w), w)
    f = np.gradient(F, e) / (np.sqrt(8) * np.pi ** 2); f = np.maximum(f, 0)
    h = Ns // 2; u = (np.arange(h) + rng.random(h)) / h * (60 / 61) ** 2; rng.shuffle(u); q = np.sqrt(u); rs_ = a * q / (1 - q)
    def dirs(n):
        z = 2 * rng.random(n) - 1; ph = 2 * np.pi * rng.random(n); s = np.sqrt(1 - z * z); return np.stack([s * np.cos(ph), s * np.sin(ph), z], 1)
    ps = np.interp(rs_, r, psi); sp = np.zeros(h); todo = np.arange(h)
    grid = np.linspace(0, 1, 201); fm = np.zeros(h)
    for k in range(0, h, 1000):
        P = ps[k:k + 1000, None]; vv = grid * np.sqrt(2 * P); fm[k:k + 1000] = (vv ** 2 * np.interp(P - .5 * vv ** 2, e, f)).max(1) * 1.1
    while len(todo):
        vv = rng.random(len(todo)) * np.sqrt(2 * ps[todo]); ok = rng.random(len(todo)) * fm[todo] < vv ** 2 * np.interp(ps[todo] - .5 * vv ** 2, e, f)
        sp[todo[ok]] = vv[ok]; todo = todo[~ok]
    X = rs_[:, None] * dirs(h); V = sp[:, None] * dirs(h); X = np.concatenate([X, -X]); V = np.concatenate([V, -V])
    # cold charge: radii evenly through the mass, directions spread evenly (a sequence with a random start, turned at random), at rest
    k = np.arange(N); Rk = np.interp((k + .5) / N * Mce, Mc[r <= re], r[r <= re]); g2 = 1.32471795724474602596
    z = 2 * ((k / g2 + rng.random()) % 1) - 1; ph = 2 * np.pi * ((k / g2 ** 2 + rng.random()) % 1); s = np.sqrt(1 - z * z)
    Y = np.stack([s * np.cos(ph), s * np.sin(ph), z], 1); Q, _ = np.linalg.qr(rng.normal(size=(3, 3))); Y = Rk[:, None] * (Y @ Q.T)
    ms = M * (60 / 61) ** 2 / Ns; b_ = np.zeros((Ns + N, 7)); b_[:Ns, :3] = X; b_[:Ns, 3:6] = V; b_[:Ns, 6] = ms; b_[Ns:, :3] = Y; b_[Ns:, 6] = Mce / N
    return b_, dict(M=M, Re=Re, a=a, re=re, Mc=Mce, sig=np.sqrt((V ** 2).mean()))
def write_galaxy(gal, N, draw, out):
    b_, i = galaxy(gal, N, draw)
    with open(out, 'wb') as f:
        f.write(np.array([8000, N], np.int32).tobytes()); f.write(np.array([i['Re']]).tobytes()); f.write(b_.tobytes())
    return i
if __name__ == '__main__' and sys.argv[1] in GAL:
    print(write_galaxy(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]))
