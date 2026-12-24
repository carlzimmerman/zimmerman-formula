"""WBM11, second program, part B: hidden stars as Gaia lets them through. Population numbers and the light and response scale
are those of DR4RW1 (rw1_comp.py); the rest is written here."""
import json
from base2 import *

HCS = os.path.join(ROOT, 'closure_2026_12_03/DR4CS1_shell_250_500pc')
LX = np.linspace(-3.2, 1.6, 4801)                      # ln mass
_c = lambda x: 4.887 - 5.693 * x + .4164 * x ** 2 + .9611 * x ** 3
_x0 = np.log(.232)
MGX = np.where(LX >= _x0, _c(np.clip(LX, _x0, .99)), _c(_x0) + 4.8 * (_x0 - LX)) + np.where(LX > .99, -5 * (LX - .99), 0)
MDARK = .075
T = 5.5
TR = {}


def MG(m):
    x = np.log(np.maximum(m, .041))
    return np.where(m < MDARK, 99., np.interp(x, LX, MGX))


CENTRAL = dict(sf=1., muP=5.03, sdP=2.28, gq=0., ecc='u09')
CORNERS = {'central': CENTRAL, 'more (record)': dict(sf=1.5, muP=4.6, sdP=2.28, gq=-.5, ecc='u05'),
           'fewer (record)': dict(sf=.75, muP=5.4, sdP=2.28, gq=.5, ecc='thermal')}


class Resp:
    def __init__(self):
        z = np.load(os.path.join(HCS, 'cs1_field_250pc_tables.npz'))
        eg, ev = np.asarray(z['dr4_spm_gbin']), np.asarray(z['dr4_spm_med'], float)
        cR = np.asarray(json.load(open(os.path.join(HCS, 'cs1_h4_calib.json')))['c_R'], float)
        self.G = np.arange(2, 21, .02)
        g = np.clip(np.floor((self.G - 2) / .5).astype(int), 0, 29)
        j = np.clip(np.searchsorted(eg, g), 0, len(eg) - 1)
        c = cR[np.clip(np.searchsorted([0, 6, 8, 10, 12, 14, 16, 99], self.G, 'right') - 1, 0, 6)]
        self.v = c * ev[j] * T

    def __call__(self, G):
        return self.v[np.clip(((G - 2) / .02).astype(int), 0, len(self.v) - 1)]


def stars(Ml, G, d, sep_au, pop, rng, resp, rlim=1.4, nt=36):
    """one try per star. Ml: mass its light tells; returns ok, dv (km/s, 2), mass over light mass, has companion."""
    n = len(Ml)
    ok = np.ones(n, bool)
    dv = np.zeros((2, n))
    mr = np.ones(n)
    core = 1 + .035 * rng.normal(size=n)
    # companion or not
    f = np.minimum(np.interp(Ml, [.6, .8], [.27, .46]) * pop['sf'], 1)
    has = rng.random(n) < f
    P = 10 ** rng.normal(pop['muP'], pop['sdP'], n) / 365.25
    g1 = pop['gq'] + 1
    q = (.1 ** g1 + rng.random(n) * (1 - .1 ** g1)) ** (1 / g1)
    a = (P ** 2 * Ml * (1 + q)) ** (1 / 3)
    has &= a < sep_au / 3
    i = np.flatnonzero(has)
    if len(i) == 0:
        return ok & (core < rlim), dv, mr, has
    m, P, q, a = len(i), P[i], q[i], a[i]
    u = rng.random(m)
    e = {'u09': .9 * u, 'u05': .5 * u, 'thermal': .95 * np.sqrt(u)}[pop['ecc']]
    e = np.where(P * 365.25 < 12, 0, e)
    # path on the sky, units of a
    ci, Om, om, M0 = rng.uniform(-1, 1, m), rng.uniform(0, 2 * np.pi, m), rng.uniform(0, 2 * np.pi, m), rng.uniform(0, 2 * np.pi, m)
    t = np.concatenate([(np.arange(nt) + rng.random((m, nt))) / nt * T - T / 2, np.zeros((m, 1))], 1)
    Mn = M0[:, None] + 2 * np.pi * t / P[:, None]
    ee = e[:, None]
    E = Mn + ee * np.sin(Mn)
    for _ in range(12):
        E = E - np.clip((E - ee * np.sin(E) - Mn) / (1 - ee * np.cos(E)), -1, 1)
    X, Y = np.cos(E) - ee, np.sqrt(1 - ee ** 2) * np.sin(E)
    cO, sO, co, so = np.cos(Om), np.sin(Om), np.cos(om), np.sin(om)
    no = (co * cO - so * sO * ci)[:, None] * X + (-so * cO - co * sO * ci)[:, None] * Y
    ea = (co * sO + so * cO * ci)[:, None] * X + (-so * sO + co * cO * ci)[:, None] * Y
    rho = a / d[i] * np.hypot(ea[:, -1], no[:, -1])            # arcsec
    t, ea, no = t[:, :-1], ea[:, :-1], no[:, :-1]
    psi = rng.uniform(0, np.pi, (m, nt))
    s, c = np.sin(psi), np.cos(psi)
    w = ea * s + no * c
    X4 = np.stack([s, c, t * s, t * c], -1)
    N4 = np.einsum('nki,nkj->nij', X4, X4)
    p = np.linalg.solve(N4, np.einsum('nki,nk->ni', X4, w)[..., None])[..., 0]
    var = ((w - np.einsum('nki,ni->nk', X4, p)) ** 2).sum(1) / (nt - 4)
    # masses: blended light is the light seen; a companion seen as its own star does not blend
    own = rho >= 1.2
    m1 = Ml[i].copy()
    Mseen = MG(Ml[i])
    for _ in range(25):
        lr = 10 ** (-.4 * (MG(q * m1) - MG(m1)))
        want = np.where(own, Mseen, Mseen + 2.5 * np.log10(1 + lr))
        m1 = .5 * m1 + .5 * np.exp(np.interp(-want, -MGX, LX))
    lr = 10 ** (-.4 * (MG(q * m1) - MG(m1)))
    a = (P ** 2 * m1 * (1 + q)) ** (1 / 3)
    G2 = MG(q * m1) + 5 * np.log10(d[i] / 10)
    G1 = MG(m1) + 5 * np.log10(d[i] / 10)
    B = q / (1 + q)
    fac = np.where(own, -B, lr / (1 + lr) - B)
    am = a * 1000 / d[i] * fac                                  # mas
    dv[0, i] = p[:, 2] * am * K * d[i] / 1000
    dv[1, i] = p[:, 3] * am * K * d[i] / 1000
    mr[i] = m1 * (1 + q) / Ml[i]
    ruwe = core.copy()
    ruwe[i] = np.sqrt(core[i] ** 2 + var * (am / resp(G[i])) ** 2)
    ok = ruwe < rlim
    ok[i] &= ~((rho >= .15) & ~own & (G2 - G1 < 4))
    ok[i] &= ~(own & (G2 < 20.7))
    return ok, dv, mr, has


def world(P, base, pop, rng, resp, mode='both', rlim=1.4, k2=1., noise=True, iso=0., vec=False, c=0.):
    """scaled speeds of one made-up list. base: noise-free Newton scaled speeds. mode: none, both, motion, mass."""
    n = len(P['s'])
    out = np.full(n, np.nan)
    XY = np.zeros((2, n))
    todo = np.arange(n)
    comp = np.zeros(n, bool)
    sep = P['sep_kAU'] * 1e3
    for _ in range(60):
        m = len(todo)
        ok = np.ones(m, bool)
        dv = np.zeros((2, m))
        M = np.ones(m)
        h = np.zeros(m, bool)
        if mode != 'none':
            tot = 0
            for j, sg in (('1', -1), ('2', 1)):
                Ml, G = P['M%s_msun' % j][todo], P['phot_g_mean_mag' + j][todo]
                o, w, mr, hh = stars(Ml, G, P['d_pc'][todo], sep[todo], pop, rng, resp, rlim)
                ok &= o
                h |= hh
                dv += sg * w
                tot = tot + mr * Ml
            M = tot / (P['M1_msun'] + P['M2_msun'])[todo]
            if mode == 'mass':
                dv[:] = 0
            if mode == 'motion':
                M = np.ones(m)
        v = rng.choice(base, m) * np.sqrt(M)
        t = rng.uniform(0, 2 * np.pi, m)
        if c:                                    # lined up with the pair: 1 + c cos 2 psi
            t = np.where(rng.random(m) > .5 * (1 + c * np.cos(2 * t)), t + np.pi / 2, t) + P['pa_en'][todo]
        vc = P['vc'][todo]
        x, y = v * np.cos(t) + dv[0] / vc, v * np.sin(t) + dv[1] / vc
        if noise:
            A = P['sa'][todo] * np.sqrt(k2) * rng.normal(size=m)
            Bn = P['sb'][todo] * np.sqrt(k2) * rng.normal(size=m)
            ax = P['ax'][todo]
            x = x + A * np.cos(ax) - Bn * np.sin(ax)
            y = y + A * np.sin(ax) + Bn * np.cos(ax)
        if iso:
            x = x + np.sqrt(iso) * P['s'][todo] * rng.normal(size=m)
            y = y + np.sqrt(iso) * P['s'][todo] * rng.normal(size=m)
        s = np.hypot(x, y)
        S = {k: P[k][todo] for k in ('Caa', 'Cdd', 'Cad', 'plx', 'theta')}
        ok &= s * vc / P['kd'][todo] < finder_limit(S, x / s, y / s)
        g = todo[ok]
        out[g] = s[ok]
        XY[:, g] = x[ok], y[ok]
        comp[g] = h[ok]
        todo = todo[~ok]
        if len(todo) == 0:
            break
    if vec:
        return XY
    return out, comp
