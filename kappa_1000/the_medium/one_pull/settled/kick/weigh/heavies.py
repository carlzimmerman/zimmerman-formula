"""E and T of LINE_WEIGH.md: seven heavy ellipticals weighed by their hot gas (Humphrey and others 2006), small groups, clusters. python3 -W ignore heavies.py [<row of runs_weigh.py for galaxies> <row for heavier lumps>]
E: ln(measured pull / predicted) at 4 Re, 8 Re and the last measured radius. Predicted: at rest the pull g solves g = n + the law's part, n = ordinary pull + the cold pull not counted: g = n/2 + sqrt(n^2/4 + a n), c = min(1, 2h), a = a0 max(0, 2h - 1), h = q s(M). Star weights and hot gas: EIM1's (measured where they exist). Lump: the run with the same ordinary mass, or with the same total mass at the last radius, whichever is kinder. First reading: the lumps and h of these runs (weigh.c). Second: standard halo shape (NFW, cold share 5.41, concentration of Duffy and others 2008), h from its own pull and tide, the clock's limit of strain and mark by formula"""
import csv, math, pathlib, sys
import numpy as np
H = pathlib.Path(__file__).resolve().parent; REPO = H.parents[5]; W_ = REPO / '_external_data' / 'one_pull_settled_weigh'; mine = sys.argv[1:] or ['main', 'heavy']; sys.path[:0] = [str(H.parent / 'zones' / 'travel'), str(H.parent / 'zones'), str(H.parent / 'clusters')]; sys.argv = ['x', 'none']
p = REPO / 'closure_2026_12_07' / 'EIM1_elliptical_imf_and_hot_gas_regrade' / 'eim1.py'; t = p.read_text(); E = {'__name__': 'eim1', '__file__': str(p)}; exec(compile(t[:t.index('P(f"EIM1 ')], str(p), 'exec'), E)
import travel_sum as Q; K = Q.K; G, A0 = K.G, K.A0; LO, HI = 12.5, 13.28; END = dict(NGC720=98.5, NGC1407=95.1, NGC4125=44., NGC4261=191., NGC4472=60.6, NGC4649=23.3, NGC6482=84.9)      # last measured radius: EIM2
RC, H0, C = 3 * (.674 * .1022712)**2 / (8 * math.pi * G), .674 * .1022712, 3.06601e5; MARK = 100 * .315 * H0**2; TOP = 1.3 * .1 * H0**2 * C**2 / 4
def s_(lM, lo=LO, hi=HI): y = np.clip((lM - lo) / (hi - lo), 0, 1); return 1 - y * y * (3 - 2 * y)
def pull(gb, gc, h, a0): n = gb + (1 - np.minimum(1, 2 * h)) * gc; a = a0 * np.maximum(2 * h - 1, 0); return n / 2 + np.sqrt(n * n / 4 + a * n)
class Runs:
    """lumps of weigh.c at z = 0"""
    def __init__(s, f):
        s.d = {}
        for n in mine:
            if not (W_ / f'more_{n}.npz').exists(): continue
            z = np.load(W_ / f'more_{n}.npz')
            for k in z:
                w = k.split()
                if w[0] == f and w[-1] == '0': s.d[float(w[2])] = z[k]
        s.x = np.array(sorted(s.d))
    def at(s, x, r):
        """cold mass and h at r for a lump of 10^x of ordinary matter; between two runs radii go as mass^(1/3)"""
        x = float(np.clip(x, s.x[0], s.x[-1])); i = min(np.searchsorted(s.x, x, 'right') - 1, len(s.x) - 2); u = (x - s.x[i]) / (s.x[i + 1] - s.x[i]); o = []
        for y in s.x[i:i + 2]: q, k = s.d[y], 10**((x - y) / 3); rr = q[:, 0] * k; o.append((np.interp(np.log(r), np.log(rr), np.log(np.maximum(q[:, 2] * q[:, 0]**2 / G, 1))) + (x - y) * math.log(10), np.interp(r, rr, q[:, 4] * q[:, 6])))
        return np.exp((1 - u) * o[0][0] + u * o[1][0]), (1 - u) * o[0][1] + u * o[1][1]
class Halo:
    """standard shape: cold mass 5.41 x 10^x inside r200"""
    x = np.arange(10.5, 14.01, .05)
    def __init__(s, f): s.a0 = A0[f]
    def at(s, x, r, mb=None):
        M = 6.41 * 10**x; c = 5.71 * (M * .674 / 2e12)**-.084; R = (3 * M / (800 * math.pi * RC))**(1 / 3); f = lambda y: np.log(1 + y) - y / (1 + y); mc = 5.41 * 10**x * f(c * r / R) / f(c)
        if mb is None: return mc, None
        e = 1.02; tot = lambda q: mb(q) + s.at(x, q)[0]; a = np.log(tot(r * e) / tot(r / e)) / math.log(e * e); m = tot(r); h = s_(np.log10(m / np.maximum(1 - a / 3, .03)**2)) * (G * m / r**3 > MARK); gb, gc = G * mb(r) / r**2, G * mc / r**2; lim = np.minimum(1, 2 * h) * pull(gb, gc, h, s.a0) * gc < TOP; return mc, h * lim
def ellipticals(f, L, star='C', halo=False):
    out, txt = [], []
    for g in E['GAL']:
        n = g['name']; ms, gas = E['Mstar_factory'](g, star), E['GAS'][n]; r = np.array([4 * g['Re'], 8 * g['Re'], END[n]]); mb = np.vectorize(lambda q: ms(float(q)) + gas(float(q)), otypes=[float]); Mb, Mo = mb(r), np.array([g['Mobs'](q) for q in r]); best = None
        for way in ('ordinary', 'total'):
            if way == 'ordinary': x = math.log10(Mb[-1])
            else: q = np.array([math.log10(Mb[-1] + L.at(y, r[-1:])[0][0]) for y in L.x]); x = float(np.interp(math.log10(Mo[-1]), np.maximum.accumulate(q) + 1e-9 * np.arange(len(q)), L.x))
            mc, h = L.at(x, r, mb) if halo else L.at(x, r); d = np.log(G * Mo / r**2 / pull(G * Mb / r**2, G * mc / r**2, h, A0[f]))
            if best is None or abs(d.mean()) < abs(best[0].mean()): best = d, way, x, h
        out.append(best[0]); txt.append(f'{n} {best[1]} 10^{best[2]:.1f}: ' + ' '.join(f'{a:+.2f}(h {b:.1f})' for a, b in zip(best[0], best[3])))
    d = np.array(out); m = d.mean(); e = math.hypot(d.mean(1).std(ddof=1) / math.sqrt(7), .2); return m, e, abs(m) / e, d.mean(0), txt
word = lambda s: 'PASS' if s <= 2 else 'STRAINED' if s <= 3 else 'FAIL'
if __name__ == '__main__':
    for f in A0:
        for name, L, halo in (('first reading, lumps of these runs', Runs(f), False), ('second reading, standard halo shape', Halo(f), True)):
            for star, tell in (('C', 'measured star weights'), ('K', 'light stars (Kroupa)'), ('S', 'heavy stars (Salpeter)')):
                m, e, s, by, txt = ellipticals(f, L, star, halo); print(f'[{f}] E, {name}, {tell}: ln(measured/predicted) {m:+.2f} +- {e:.2f}, {s:.1f} errors -> {word(s)}; at 4 Re, 8 Re, last radius ' + ' '.join(f'{y:+.2f}' for y in by), flush=True)
                if star == 'C': print('      ' + '; '.join(txt))
        o, lit, n = Q.measured(f, LO, HI, 1); print(f'[{f}] T: {K.line(o)}; law on at most {lit:.2f} in any cluster at the radii used, on at all in {n} of 20 groups at R2500', flush=True)
