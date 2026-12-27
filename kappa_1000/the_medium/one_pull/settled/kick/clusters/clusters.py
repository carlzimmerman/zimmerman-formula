"""Clusters and groups against the kick (LINE_CLUSTERS.md). python3 clusters.py forecast | lumps | read
Prediction for a measured cluster from its ORDINARY matter alone: the lump of grid.py whose ordinary mass inside the outermost radius used equals the measured one; where the law is on in that lump the pull is the law's on the measured ordinary matter; elsewhere ordinary gravity of the measured ordinary matter and the lump's cold dark energy. D = ln(measured pull / predicted)."""
import json, math, pathlib, sys
import numpy as np
H = pathlib.Path(__file__).resolve().parent; ROOT = H.parents[5]; DAT = ROOT / 'real_research' / 'data'; EXT = ROOT / '_external_data' / 'kick_clusters'
G = 4.49850e-6; ACC = 3.0857e19 / 3.15576e16**2; A0 = {'canonical': 9.3603e-11 / ACC, 'alt': 1.1312e-10 / ACC}; SH = 5.41
law = lambda g, a: g / 2 + np.sqrt(g * g / 4 + a * g); U = np.geomspace(3e-4, .5, 60)      # radius over (lump's ordinary mass)^(1/3), kpc per Msun^(1/3)
class Lumps:
    """cold and ordinary mass profiles, and where the law is on, for any ordinary lump mass; the profiles are averaged over lumps within 0.3 in log mass at the same scaled radius, since one lump of 500 shells is spiky"""
    def __init__(s, f, w, v, z):
        o = np.load(EXT / f'{f}_{w}_{v:g}.npz'); n = np.load(EXT / f'{f}_{w}_0.npz'); s.x = [float(x) for x in o['lm'] if f'{x:.2f} {z:g}' in o]; s.q = {x: o[f'{x:.2f} {z:g}'] for x in s.x}; s.n = {}
        for x in n['lm']:
            k = f'{x:.2f} {z:g}'
            if k in n: d = n[k]; c = 10**(x / 3); s.n[float(x)] = [np.interp(U * c, d[:, 0], np.maximum.accumulate(d[:, j] * d[:, 0]**2 / G)) / 10**x for j in (1, 2)]
    def prof(s, x):
        w = {y: max(0, 1 - abs(y - x) / .4) for y in s.n}; t = sum(w.values()); return [np.exp(sum(w[y] * np.log(s.n[y][j]) for y in w if w[y]) / t) for j in (0, 1)]
    def mass(s, x, r, j): return 10**x * np.exp(np.interp(np.log(np.asarray(r) / 10**(x / 3)), np.log(U), np.log(s.prof(x)[j])))
    def match(s, R, mb, total=False):
        X = np.arange(12., 15.5, .02); m = np.array([s.mass(x, R, 0) + (s.mass(x, R, 1) if total else 0) for x in X]); return float(np.interp(math.log(mb), np.log(np.maximum.accumulate(m) * (1 + 1e-9 * np.arange(len(m)))), X))
    def on(s, x, r):
        """share of the law switched on at r: straight line in log mass between the two nearest lumps, radii scaled"""
        a = max([y for y in s.x if y <= x], default=s.x[0]); b = min([y for y in s.x if y >= x], default=s.x[-1]); g = lambda y: np.interp(np.asarray(r) * 10**((y - x) / 3), s.q[y][:, 0], s.q[y][:, 4]); w = 0 if a == b else (x - a) / (b - a); return (1 - w) * g(a) + w * g(b)
def nfw(r, m, R, c5):
    """cold mass inside r for the standard halo shape with m inside R = R500 and concentration c5 = R500/rs"""
    h = lambda y: np.log(1 + y) - y / (1 + y); return m * h(c5 * np.asarray(r) / R) / h(c5)
def pull(L, a, r, Mb, R, MbR, how='own'):
    r = np.asarray(r, float); Mb = np.asarray(Mb, float); x = L.match(R, MbR); gb = G * Mb / r**2; q = L.on(x, r); c = L.mass(x, r, 1) if how == 'own' else nfw(r, SH * MbR, R, 3.)
    return q * law(gb, a) + (1 - q) * (gb + G * c / r**2), x, q
def r_at(L, x, d=500):
    """where the lump holds d times the critical density"""
    r = np.geomspace(100, 4000, 80); m = L.mass(x, r, 0) + L.mass(x, r, 1); y = m / (4 * math.pi / 3 * r**3) / (3 * (.674 * .1022712)**2 / (8 * math.pi * G)); return float(np.interp(-d, -y, r))
li = lambda x, X, Y: np.exp(np.interp(np.log(x), np.log(X), np.log(Y)))
FR = (.1, .2, .3, .5, .7, 1.); IN, OUT_ = slice(0, 3), slice(3, 6)
def gas():
    """12 X-COP clusters: radii at FR of R500, total mass measured from the hot gas, ordinary mass (stars of the five without a star file: the others' median share of the gas)"""
    from astropy.io import fits
    I = json.load(open(DAT / 'xcop' / 'xcop_r500_ettori2019.json')); T = {}
    for n in I:
        p = DAT / 'xcop' / n
        if not (p / f'{n}_hydro_mass.fits').exists(): continue
        R = I[n]['R500'] * 1e3; h = fits.open(p / f'{n}_hydro_mass.fits')[1].data; f = fits.open(p / f'{n}_fgas_profile.fits')[1].data; r = np.array(FR) * R; g = lambda d, c: np.array(d[c], float); st = None
        if (p / f'{n}_mstar.fits').exists(): s = fits.open(p / f'{n}_mstar.fits')[2].data; st = li(r, g(s, 'RADIUS'), g(s, 'MSTAR'))
        T[n] = dict(R=R, r=r, M=li(r, g(h, 'RADIUS'), g(h, 'M_FORW')), gas=li(r, g(f, 'RADIUS') * R, g(f, 'MGAS')), st=st, z=I[n]['z'])
    m = np.median([t['st'] / t['gas'] for t in T.values() if t['st'] is not None], axis=0)
    for t in T.values(): t['Mb'] = t['gas'] + (t['st'] if t['st'] is not None else m * t['gas'])
    return T
RL = (100., 200., 400., 600.)
def light():
    """CLASH: clusters weighed by light bending; pulls at 100, 200, 400, 600 kpc as far as the table goes"""
    T = {}
    for l in open(DAT / 'clash_rar_tian2020_fig2.tsv'):
        w = [x.strip() for x in l.rstrip('\n').split('\t')]
        if l.startswith('#') or len(w) < 7 or not w[0].isdigit(): continue
        T.setdefault(w[1], []).append([float(x) for x in w[2:7]])
    o = {}
    for n, q in T.items():
        q = np.array(sorted(q)); q = q[q[:, 0] > 99]
        if len(q) > 1: r = q[:, 0]; o[n] = dict(r=r, R=r[-1], g=10**q[:, 2] / ACC, e=q[:, 4] * math.log(10), Mb=10**q[:, 1] / ACC * r * r / G)
    return o
def groups(star=1.4):
    rows = [l.rstrip('\n').split('\t') for l in open(DAT / 'lovisari2015_groups.tsv') if not l.startswith('#')]; h, rows = rows[0], rows[1:]; T = {}
    for w in rows: d = dict(zip(h, w)); T[d['name']] = dict(r=np.array([float(d['R2500_kpc']), float(d['R500_kpc'])]), M=1e13 * np.array([float(d['M2500_1e13']), float(d['M500_1e13'])]), Mb=star * 1e12 * np.array([float(d['Mgas2500_1e12']), float(d['Mgas500_1e12'])]))
    return T
if __name__ == '__main__' and sys.argv[1] == 'forecast':
    a = A0['canonical']
    for f in A0:
        for v in (200, 300, 350, 400, 500, 650, 900):
            if not (EXT / f'{f}_usual_{v}.npz').exists(): continue
            L = Lumps(f, 'usual', v, 0.); print(f'{f}, v_k {v}: predicted pull over ordinary gravity with the cold dark energy (1 = law off, off = 1, law alone in brackets):')
            for x in (13., 13.5, 14., 14.25, 14.5):
                R = r_at(L, x); r = np.array(FR) * R; gb = G * L.mass(x, r, 0) / r**2; gc = G * L.mass(x, r, 1) / r**2; q = L.on(x, r); print(f'   ordinary mass 1e{x:g}, R500 {R:.0f} kpc, at .1 .2 .3 .5 .7 1 of it: ' + ' '.join(f'{(k * law(g, A0[f]) + (1 - k) * (g + c)) / (g + c):.2f} ({law(g, A0[f]) / (g + c):.2f})' for k, g, c in zip(q, gb, gc)))

if __name__ == '__main__' and sys.argv[1] == 'lumps':
    """how much of a cluster comes in inside lumps light enough to have the law all over: extended Press-Schechter, no measured cluster used"""
    from scipy.special import erfc
    h, Om, ns, s8 = .674, .315, .965, .811; k = np.geomspace(1e-4, 200, 4000); q = k / (Om * h * math.exp(-.049 * (1 + math.sqrt(2 * h) / Om))); T = np.log(1 + 2.34 * q) / (2.34 * q) * (1 + 3.89 * q + (16.1 * q)**2 + (5.46 * q)**3 + (6.71 * q)**4)**-.25; P = k**ns * T**2
    def sig(R): x = k * R; W = 3 * (np.sin(x) - x * np.cos(x)) / x**3; return math.sqrt(np.trapz(P * W**2 * k**3, np.log(k)))
    n8 = s8 / sig(8.); S = lambda M: (n8 * sig((3 * M * h / (4 * math.pi * 2.775e11 * Om))**(1 / 3)))**2
    def D(z): a = np.geomspace(1e-3, 1 / (1 + z), 2000); E = lambda x: np.sqrt(Om / x**3 + 1 - Om); return float(E(a[-1]) * np.trapz(1 / (a * E(a))**3, a))
    d = lambda z: 1.686 * D(0) / D(z); f = lambda m, M0, z: float(erfc((d(z) - d(0)) / math.sqrt(2 * (S(m) - S(M0)))))      # share of M0 already in lumps above m at z
    for M0 in (5e14, 1e15):
        for v, hi in ((200, 11.75), (300, 12.6), (400, 13.1), (500, 13.6)):
            m = 10**hi * 6.41; print(f'cluster of {M0:.0e} Msun in all; lumps under {m:.1e} have the law all over at v_k {v}: share of the cluster in such lumps (1e10 and up) at z = 0.5, 1, 2: ' + ', '.join(f'{f(1e10, M0, z) - f(m, M0, z):.2f}' for z in (.5, 1., 2.)) + '; in heavier lumps: ' + ', '.join(f'{f(m, M0, z):.2f}' for z in (.5, 1., 2.)), flush=True)
