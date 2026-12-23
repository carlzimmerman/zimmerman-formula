"""TCL1 blind second program. Written from FROZEN_CRITERIA.md alone, own loaders.
Run: python3 tcl1b.py            -> tcl1b.out          (exit 0 if the known answers pass)
     python3 tcl1b.py MUTATE     -> tcl1b_MUTATE.out   (cold mass cut to 0.9 of the ceiling, exit 1)
"""
import csv, glob, json, os, sys, zlib
import numpy as np
from astropy.io import fits
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', '..', '..', 'real_research', 'data')
MAIN = __name__ == '__main__'          # an import computes nothing and writes nothing
MUT = MAIN and len(sys.argv) > 1 and sys.argv[1] == 'MUTATE'
OUT = open(os.path.join(HERE, 'tcl1b_MUTATE.out' if MUT else 'tcl1b.out') if MAIN else os.devnull, 'w')
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); OUT.write(s + '\n')

G = 6.6743e-11; MSUN = 1.98841e30; KPC = 3.0856776e19
FOOT = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
STAR7 = 'A1795 A2029 A2142 A2319 A644 A85 ZW1215'.split()
XC = STAR7 + 'A1644 A2255 A3158 A3266 RXC1825'.split()
MERGE = {'MACS0416', 'MACS0647', 'MACS0717', 'MACS1149'}
RAD = [50, 100, 150, 200, 300, 500, 700, 1000]
FLOOR, NDRAW = 0.05, 1000

def acc(m, r):           # Msun, kpc -> m/s^2
    return G * m * MSUN / (np.asarray(r, float) * KPC) ** 2
def lin(x, xp, fp):      # log-log interpolation; nan outside the table
    ok = np.asarray(fp) > 0
    return np.exp(np.interp(np.log(x), np.log(np.asarray(xp)[ok]), np.log(np.asarray(fp)[ok]),
                            left=np.nan, right=np.nan))

# ---------------------------------------------------------------- loaders
R5 = json.load(open(os.path.join(DATA, 'xcop', 'xcop_r500_ettori2019.json')))
def tab(n, kind, hdu):
    with fits.open(os.path.join(DATA, 'xcop', n, f'{n}_{kind}.fits')) as h:
        d = h[hdu].data
        return {c: np.array(d[c], float) for c in d.columns.names}
X = {}
STARS = {n: tab(n, 'mstar', 2) for n in STAR7}
for n in XC:
    h, g = tab(n, 'hydro_mass', 1), tab(n, 'fgas_profile', 1)
    X[n] = dict(r=h['RADIUS'], FORW=h['M_FORW'], eFORW=h['EM_FORW'], NFW=h['M_NFW'], eNFW=h['EM_NFW'],
                rg=g['RADIUS'] * R5[n]['R500'] * 1e3, gas=g['MGAS'],
                egas=0.5 * (np.abs(g['MGAS_LO']) + np.abs(g['MGAS_HI'])), R500=R5[n]['R500'] * 1e3)
def stars(n, r):
    if n in STARS: return lin(r, STARS[n]['RADIUS'], STARS[n]['MSTAR'])
    return np.nanmax([lin(r, s['RADIUS'], s['MSTAR']) for s in STARS.values()], axis=0)

CL = {}
with open(os.path.join(DATA, 'clash_rar_tian2020_fig2.tsv')) as f:
    for ln in f:
        c = ln.rstrip('\n').split('\t')
        if ln[0] == '#' or not c[0].strip().isdigit(): continue
        if c[1].strip() not in MERGE:
            CL.setdefault(c[1].strip(), []).append([float(v) for v in c[2:7]])
CL = {k: np.array(sorted(v)) for k, v in CL.items()}

# ---------------------------------------------------------------- one cluster at one radius
def xcop_parts(n, r, model='FORW'):
    d = X[n]
    return (lin(r, d['r'], d[model]), lin(r, d['r'], d['e' + model]),
            lin(r, d['rg'], d['gas']), lin(r, d['rg'], d['egas']), stars(n, r))
def cold(g, gb, a0, mode):
    """cold part's pull in units of a0 from the total g and the ordinary gb (m/s^2)."""
    if mode == 'newton': return (g - gb) / a0
    if mode == 'law_all':            # g = nu(gN) gN with gN from ALL matter: gN = g^2/(g + a0)
        return (g * g / (g + a0) - gb) / a0
    if mode == 'law_ord':            # the law's extra pull made by ordinary matter only
        return (g - gb * (0.5 + np.sqrt(0.25 + a0 / gb))) / a0
def one(meth, n, r, a0, model='FORW', mstar=1., mtot=1., mode='newton'):
    """K, k, own error of k, total over cold (Newton mass of all matter over cold mass)."""
    rng = np.random.default_rng(zlib.crc32(n.encode()) + 12)
    z = rng.standard_normal((3, NDRAW))
    if meth == 'X':
        m, em, gas, eg, st = xcop_parts(n, r, model); st *= mstar
        g0, gb0 = acc(m * mtot, r), acc(gas + st, r)
        g = acc((m + em * z[0]) * mtot, r); gb = acc(np.maximum(gas + eg * z[1], 0) + st * np.maximum(1 + .3 * z[2], 0), r)
        g = np.maximum(g, 1e-14); gb = np.maximum(gb, 1e-16)
    else:
        t = CL[n]; v = [np.interp(np.log(r), np.log(t[:, 0]), t[:, j], left=np.nan, right=np.nan) for j in range(1, 5)]
        # stars are not split off in this table: 'stars twice as heavy' doubles ALL ordinary matter (upper limit)
        g0, gb0 = 10 ** v[1] * mtot, 10 ** v[0] * mstar
        g, gb = g0 * 10 ** (v[3] * z[0]), gb0 * 10 ** (v[2] * z[1])
    if not np.isfinite(g0 + gb0): return None
    if MUT:                          # sabotage: cold part = 0.9 of the ceiling, same relative noise in the total
        s = g / g0; g0 = gb0 + 0.9 * a0; g = g0 * s
    K = cold(g0, gb0, a0, mode); Kd = cold(g, gb, a0, mode)
    kd = np.log(np.where(Kd > 0, Kd, FLOOR))
    K1 = K if K > 0 else FLOOR
    return K, np.log(K1), kd.std(), (K + gb0 / a0) / K1

def verdict(a0, r=100., common=.2, shared=False, drop=(), only=None, **kw):
    res = {}
    for meth, names in (('X', XC), ('C', list(CL))):
        if meth == 'X': names = [n for n in names if n not in drop and (only is None or n in only)]
        ckw = kw if meth == 'X' else {k: v for k, v in kw.items() if k != 'model'}
        t = [one(meth, n, r, a0, **ckw) for n in names]
        t = np.array([x for x in t if x is not None]); N = len(t)
        own = np.sqrt((t[:, 2] ** 2).sum()) / N; com = common * t[:, 3].mean()
        res[meth] = dict(N=N, k=t[:, 1].mean(), own=own, com=com, e=np.hypot(own, com),
                         n2=int((t[:, 1] > 2 * t[:, 2]).sum()), scat=t[:, 1].std(ddof=1), K=t[:, 0])
    a, b = res['X'], res['C']; w = np.array([1 / a['e'] ** 2, 1 / b['e'] ** 2]); w /= w.sum()
    k = w @ [a['k'], b['k']]
    e = np.sqrt((w[0] * a['own']) ** 2 + (w[1] * b['own']) ** 2 +
                ((w[0] * a['com'] + w[1] * b['com']) ** 2 if shared else (w[0] * a['com']) ** 2 + (w[1] * b['com']) ** 2))
    C = k / e; Ca, Cb = a['k'] / a['e'], b['k'] / b['e']
    ok = a['n2'] >= .75 * a['N'] and b['n2'] >= .75 * b['N']
    word = 'SHUT' if C >= 5 and min(Ca, Cb) >= 3 and ok else 'WINDOW' if C < 3 else 'CANNOT TELL'
    return word, C, k, e, Ca, Cb, res

ROWS = [('baseline', {}), ('radius 50', dict(r=50.)), ('radius 150', dict(r=150.)), ('radius 200', dict(r=200.)),
        ('stars twice as heavy', dict(mstar=2.)), ('all masses 20% lower', dict(mtot=.8)), ('without A2319', dict(drop=('A2319',))),
        ('7 with measured stars', dict(only=STAR7)), ('M_NFW', dict(model='NFW')), ('common error 0.3', dict(common=.3)),
        ('one shared common error', dict(shared=True)), ("law's pull on top, from all matter", dict(mode='law_all'))]
XROWS = [('(no vote) law pull from ordinary matter only', dict(mode='law_ord'))]

def main():
    # ---------------------------------------------------------------- units
    say('TCL1 blind second program', '(SABOTAGE: cold mass = 0.9 of the ceiling)' if MUT else '')
    say('\nUNITS. M_FORW and M_NFW at R500 over the listed M500; and listed M500 against 500 rho_crit (H0 70, Om 0.3)')
    for n in XC:
        z, Rm, Mm = R5[n]['z'], R5[n]['R500'], R5[n]['M500'] * 1e14
        H = 70e3 / (KPC * 1e3); rc = 3 * H * H * (.3 * (1 + z) ** 3 + .7) / (8 * np.pi * G)
        m5 = 500 * rc * 4 / 3 * np.pi * (Rm * 1e3 * KPC) ** 3 / MSUN
        say(f"  {n:8s} FORW {lin(Rm*1e3, X[n]['r'], X[n]['FORW'])/Mm:5.2f}  NFW {lin(Rm*1e3, X[n]['r'], X[n]['NFW'])/Mm:5.2f}"
            f"  M500/500rhoc {Mm/m5:5.2f}  gas/M500 {lin(Rm*1e3, X[n]['rg'], X[n]['gas'])/Mm:5.3f}  stars/M500 {stars(n, Rm*1e3)/Mm:5.3f}")
    say('  CLASH clusters kept:', len(CL), ' without a point at exactly 100 kpc:', [n for n in CL if 100. not in CL[n][:, 0]])

    say('  X-COP at 100 kpc in 1e12 Msun, total / gas / stars (the last five borrow the largest stellar profile):')
    say('   ' + '; '.join('{} {:.1f}/{:.1f}/{:.1f}'.format(n, *[xcop_parts(n, 100.)[i] / 1e12 for i in (0, 2, 4)]) for n in XC))

    words = {}
    for fn, a0 in FOOT.items():
        say(f'\n==== FOOTING {fn}, a0 = {a0:.4e} ====')
        say(f"  {'row':46s} {'word':12s} {'C':>6s} {'k':>6s} {'e':>5s} | X-COP {'k':>5s} {'e':>5s} {'C':>5s} n>2s | CLASH {'k':>5s} {'e':>5s} {'C':>5s} n>2s")
        for nm, kw in ROWS + XROWS:
            w, C, k, e, Ca, Cb, res = verdict(a0, **kw); a, b = res['X'], res['C']
            if nm == 'baseline': base, bres = w, res; turn = []
            elif w != base and 'no vote' not in nm: turn.append(f'{nm} -> {w}')
            say(f"  {nm:46s} {w:12s} {C:6.2f} {k:6.3f} {e:5.3f} | {a['k']:11.3f} {a['e']:5.3f} {Ca:5.2f} {a['n2']:2d}/{a['N']:2d} | {b['k']:11.3f} {b['e']:5.3f} {Cb:5.2f} {b['n2']:2d}/{b['N']:2d}")
        words[fn] = base
        say(f"  WORD {fn}: {base}{' FRAGILE' if turn else ''}   turned by: {turn if turn else 'none'}")
        say(f"  own/common error: X-COP {bres['X']['own']:.3f}/{bres['X']['com']:.3f}, CLASH {bres['C']['own']:.3f}/{bres['C']['com']:.3f};"
            f" scatter of k {bres['X']['scat']:.3f} / {bres['C']['scat']:.3f}")
        say('  k at 100 kpc, X-COP: ' + ', '.join(f'{n} {np.log(max(K, FLOOR)):.2f}' for n, K in zip(XC, bres['X']['K'])))
        say('  k at 100 kpc, CLASH: ' + ', '.join(f'{n} {np.log(max(K, FLOOR)):.2f}' for n, K in zip(CL, bres['C']['K'])))

    if MUT:
        good = all(w == 'WINDOW' for w in words.values())
        say('\nSABOTAGE', 'caught: both footings read WINDOW' if good else 'NOT CAUGHT', '; exit 1' if good else '; exit 2')
        OUT.close(); sys.exit(1 if good else 2)

    # ---------------------------------------------------------------- extras
    def K_x(n, r, a0, model='FORW'):
        m, _, gas, _, st = xcop_parts(n, r, model); return cold(acc(m, r), acc(gas + st, r), a0, 'newton')
    def K_c(n, r, a0):
        t = CL[n]; f = lambda j: 10 ** np.interp(np.log(r), np.log(t[:, 0]), t[:, j], left=np.nan, right=np.nan)
        return cold(f(2), f(1), a0, 'newton')
    def nfw(M200, c, r, H0=70.):
        rc = 3 * (H0 * 1e3 / (KPC * 1e3)) ** 2 / (8 * np.pi * G)
        R = (3 * M200 * MSUN / (800 * np.pi * rc)) ** (1 / 3) / KPC; f = lambda x: np.log1p(x) - x / (1 + x)
        return M200 * f(np.asarray(r) * c / R) / f(c)
    for fn, a0 in FOOT.items():
        say(f'\n==== NO VOTE, FOOTING {fn} ====')
        say('  K(r): median (lowest, highest) and how many above 1')
        for r in RAD + ['R500']:
            s = f'  r {r!s:>5s}'
            for lab, v in (('X-COP', [K_x(n, X[n]['R500'] if r == 'R500' else float(r), a0) for n in XC]),
                           ('CLASH', [] if r == 'R500' else [K_c(n, float(r), a0) for n in CL])):
                v = np.array(v); v = v[np.isfinite(v)]
                s += f"   {lab} " + (f'{np.median(v):5.2f} ({v.min():5.2f},{v.max():5.2f}) {int((v > 1).sum()):2d}/{len(v):2d}' if len(v) else 'no points')
            say(s)
        rr = np.geomspace(31, 2500, 600); s = []
        for n in XC:
            K = np.array([K_x(n, q, a0) for q in rr]); up = np.where(K > 1)[0]
            s.append((rr[up[-1]] if len(up) else 0., (rr[up[-1]] / X[n]['R500']) if len(up) else 0.))
        s = np.array(s)
        say(f'  X-COP outermost radius with K > 1: median {np.median(s[:,0]):.0f} kpc = {np.median(s[:,1]):.2f} R500, range {s[:,0].min():.0f} to {s[:,0].max():.0f} kpc')
        s = []
        for n in CL:
            q = np.geomspace(CL[n][0, 0], CL[n][-1, 0], 300); K = np.array([K_c(n, x, a0) for x in q]); up = np.where(K > 1)[0]
            s.append((q[up[-1]] if len(up) else 0, len(up) > 0 and up[-1] >= 298))
        say(f'  CLASH outermost radius with K > 1: median {np.median([x[0] for x in s]):.0f} kpc; still above 1 at their last point: {sum(x[1] for x in s)} of {len(s)}')
        say('  share of cold mass above the ceiling, 1 - 1/K, median (lowest, highest):')
        for r in (100., 200., 300.):
            t = f'  r {r:5.0f}'
            for lab, v in (('X-COP', [K_x(n, r, a0) for n in XC]), ('CLASH', [K_c(n, r, a0) for n in CL])):
                v = np.array(v); v = v[np.isfinite(v)]; q = np.where(v > 1, 1 - 1 / np.maximum(v, 1), 0)
                t += f'   {lab} {np.median(q):.2f} ({q.min():.2f},{q.max():.2f}) N {len(q)}'
            say(t)
        al, cl, laws, names = [], [], [], []
        for p in sorted(glob.glob(os.path.join(DATA, 'sparc_data', '*_rotmod.dat'))):
            d = np.loadtxt(p, comments='#', ndmin=2); d = d[(d[:, 0] > 0) & (d[:, 1] > 0)]
            if not len(d): continue
            gb = (np.abs(d[:, 3]) * d[:, 3] + .5 * d[:, 4] ** 2 + .7 * d[:, 5] ** 2) * 1e6 / (d[:, 0] * KPC)
            go = d[:, 1] ** 2 * 1e6 / (d[:, 0] * KPC); ego = 2 * go * d[:, 2] / d[:, 1]
            K = (go - gb) / a0; al.append(K.max()); names.append(os.path.basename(p)[:-11])
            q = d[:, 2] < .1 * d[:, 1]; cl.append(K[q].max() if q.any() else np.nan)
            laws.append(((K - 1) * a0 > 3 * np.hypot(ego, .25 * np.abs(gb))).any())
        al, cl = np.array(al), np.array(cl)
        say(f'  SPARC, {len(al)} galaxies, largest K over radius: median {np.median(al):.2f}, 16/84% {np.percentile(al,16):.2f}/{np.percentile(al,84):.2f}, above 1: {(al>1).sum()}, above 2: {(al>2).sum()}')
        say(f'    points with speed error under 10% only: {np.isfinite(cl).sum()} galaxies, median {np.nanmedian(cl):.2f}, above 1: {(cl>1).sum()}, above 2: {(cl>2).sum()}')
        say(f'    above 1 by 3 errors anywhere (speed error and 25% on ordinary matter): {sum(laws)}: ' + ', '.join(n for n, q in zip(names, laws) if q))
        say('    highest five: ' + ', '.join(f'{names[i]} {al[i]:.2f}' for i in np.argsort(-al)[:5]))
        for lab, M, c in (('main', 1.5e15, 2.), ('bullet', 1.5e14, 7.2)):
            say(f'  Bullet {lab} (NFW M200 {M:.1e}, c {c}; from memory of Springel and Farrar 2007, NOT CXC2, page not opened): K at 100, 200, 300, 500 kpc: '
                + ' '.join(f'{acc(nfw(M, c, r), r)/a0:.2f}' for r in (100., 200., 300., 500.)))

    # ---------------------------------------------------------------- known answers
    say('\n==== KNOWN ANSWERS ====')
    okall = True
    for fn, a0 in FOOT.items():
        worst, kmax, dev = 0, 0, 0
        for n in XC:
            d = X[n]
            gb = lambda r: lin(r, d['rg'], d['gas']) + stars(n, r)
            g_in = np.clip(d['r'], d['rg'][0], None); msk = np.isfinite(gb(g_in))
            rt = d['r'][msk]; b = gb(g_in[msk])
            test = np.array([50, 100, 150, 200, 300, 500, 700, 1000.])
            sv = d['r'], d['FORW'], d['eFORW']; d['eFORW'] = d['eFORW'][msk]
            d['r'], d['FORW'] = rt, nfw(1e15, 4, rt) + b                      # (a)
            for r in test: worst = max(worst, abs(K_x(n, r, a0) / (acc(nfw(1e15, 4, r), r) / a0) - 1))
            y = acc(b, rt) / a0; E = y * (0.5 + np.sqrt(.25 + 1 / y))         # (b) at rest: a0 E = pull of all; D = E/(1+E); E^2/(1+E) = y
            d['FORW'] = E * a0 * (rt * KPC) ** 2 / G / MSUN
            for r in np.geomspace(max(31, rt[0]), min(1500, rt[-1] * .99), 80):
                K = K_x(n, r, a0); kmax = max(kmax, K); yy = acc(gb(max(r, d['rg'][0])), r) / a0
                EE = yy * (0.5 + np.sqrt(.25 + 1 / yy)); dev = max(dev, abs(K - EE / (1 + EE)))
            d['r'], d['FORW'], d['eFORW'] = sv
        a, b_ = worst < .01, kmax < 1; okall &= a and b_
        say(f'  {fn}: (a) NFW 1e15 (M200), c 4 round real gas and stars, 12 clusters, 8 radii: worst K error {100*worst:.2f}% {"PASS" if a else "FAIL"};'
            f'  (b) on the law at rest: largest K {kmax:.3f}, off E/(1+E) by at most {dev:.4f} {"PASS" if b_ else "FAIL"}')
    say('  (c) sabotage: see tcl1b_MUTATE.out')

    # ---------------------------------------------------------------- trying to break the ceiling
    say('\n==== TRYING TO BREAK THE CEILING (no vote) ====')
    U = lambda D: -np.log1p(-D) - D                 # field energy per volume, integral of E dD, in a0^2/(4 pi G)
    I = quad(lambda x: U(x ** -2) * x * x, 1, 2, limit=400)[0] + quad(lambda x: U(x ** -2) * x * x, 2, np.inf)[0]
    say(f'  A layer with K held at its own label: work to reach K = 1 - eps grows as ln(1/eps): it never arrives (no crossing).')
    say(f'  A THIN shell alone (what meets sticks): push energy at K = 1 is {I:.3f}, own gravity gives back 0.500, in a0^2 R^3/G: FINITE.')
    for fn, a0 in FOOT.items():
        v = np.sqrt(max(0, 2 * (I - .5)) * a0 * 100 * KPC) / 1e3
        r0 = 1000.; m = a0 * (100 * KPC) ** 2 / G / MSUN; n = 'A1795'
        pot = quad(lambda r: acc(lin(r, X[n]['rg'], X[n]['gas']) + stars(n, r), r) * KPC, 100, r0, limit=300)[0]
        push = quad(lambda x: U(x ** -2) * x * x, 1, 2, limit=400)[0] + quad(lambda x: U(x ** -2) * x * x, 2, 10)[0]
        v2 = 2 * (pot + (0.5 * (1 - .1) - push) * a0 * 100 * KPC)
        say(f'  {fn}: shell of {m:.2e} Msun reaches K = 1 at 100 kpc if it falls in from far with {v:.0f} km/s and nothing else pulls;'
            f' let go at rest at 1000 kpc round A1795 gas and stars alone it gets there still moving at {np.sqrt(max(v2,0))/1e3:.0f} km/s')
        rho = .26 * 3 * (70e3 / (KPC * 1e3)) ** 2 / (8 * np.pi * G)
        say(f'  {fn}: the mean density, left out of K, shifts it by {4*np.pi*G*rho*100*KPC/3/a0:.1e} at 100 kpc and {4*np.pi*G*rho*1000*KPC/3/a0:.1e} at 1000 kpc')
    say('  At K >= 1 the rule gives no push at all (no solution). So the ceiling is a limit of the equation, not of the motion.')
    say('\nKnown answers', 'PASS' if okall else 'FAIL')
    OUT.close(); sys.exit(0 if okall else 3)

if __name__ == '__main__': main()
