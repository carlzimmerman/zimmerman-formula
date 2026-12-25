"""NLG2 tools: orbits in the measured pull, the clock, the excused dwarfs, and the generous cluster spreads. See FROZEN_CRITERIA.md."""
import csv, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'NLG1_can_any_law_of_ordinary_matter_do_it'))
import nlg1_lib as L
KM = 1.022712e-3                      # km/s -> kpc per million years
PULLS = {'main': (230., 0.15), 'flat': (230., 0.0), 'steep': (230., 0.30)}
LMC = ('carina_2', 'carina_3', 'horologium_1', 'hydrus_1', 'reticulum_2', 'phoenix_2', 'pictor_2')
SUN = np.array([-8.18, 0, 0.02]); VSUN = np.array([11., 248., 7.])
# galactic axes from J2000
AG = np.array([[-0.0548755604, -0.8734370902, -0.4838350155], [0.4941094279, -0.4448296300, 0.7469822445], [-0.8676661490, -0.1980763734, 0.4559837762]])

def vc2(R, p):
    v, s = PULLS[p]; return v*v*np.where(R < 20, 1., (np.maximum(R, 20)/20)**(-2*s))
def phi(R, p):                        # (km/s)^2, from the same circular speed
    v, s = PULLS[p]; out = np.log(np.maximum(R, 20)/20) if s == 0 else (1-(np.maximum(R, 20)/20)**(-2*s))/(2*s)
    return v*v*np.where(R < 20, np.log(np.minimum(R, 20)/20), out)
def start(rows, n, seed):
    rg = np.random.default_rng(seed); X = []; V = []
    f = lambda x, k: float(x[k] or 0)
    for x in rows:
        g = rg.standard_normal((4, n)); g[:, 0] = 0
        side = lambda k, z: np.where(z > 0, f(x, k+'_ep') or f(x, k+'_em'), f(x, k+'_em') or f(x, k+'_ep'))*z
        d = np.maximum(float(x['distance'])+side('distance', g[0]), 1.); vr = float(x['vlos_systemic'])+side('vlos_systemic', g[1])
        a, b = np.radians(float(x['ra'])), np.radians(float(x['dec'])); pa = float(x['pmra'])+side('pmra', g[2]); pd = float(x['pmdec'])+side('pmdec', g[3])
        e = np.array([np.cos(b)*np.cos(a), np.cos(b)*np.sin(a), np.sin(b)]); ea = np.array([-np.sin(a), np.cos(a), 0]); eb = np.array([-np.sin(b)*np.cos(a), -np.sin(b)*np.sin(a), np.cos(b)])
        v = vr[:, None]*e+4.74047*d[:, None]*(pa[:, None]*ea+pd[:, None]*eb)
        X.append(SUN+(d[:, None]*e)@AG.T); V.append(VSUN+v@AG.T)
    return np.array(X), np.array(V)   # body, draw, axis
def nearest(X, V, p):
    """nearest approach from energy and spin, by halving below today's distance."""
    R = np.linalg.norm(X, axis=-1); E = 0.5*(V**2).sum(-1)+phi(R, p); J2 = (np.cross(X, V)**2).sum(-1)
    lo = np.full(R.shape, 1e-3); hi = R.copy()
    for _ in range(60):
        c = 0.5*(lo+hi); ok = 2*(E-phi(c, p))-J2/c**2 > 0; hi = np.where(ok, c, hi); lo = np.where(ok, lo, c)
    return 0.5*(lo+hi)
Y1 = 1/(2-2**(1/3)); Y0 = 1-2*Y1
def back(X, V, p, T=6000., dt=0.5, keep=4):
    """run backwards; returns times (Myr ago), distances every keep steps, worst energy drift."""
    x = X.copy(); v = -V.copy(); E0 = 0.5*(v**2).sum(-1)+phi(np.linalg.norm(x, axis=-1), p); out = []; worst = 0; h = dt*KM
    acc = lambda x: -(vc2(np.sqrt((x**2).sum(-1)), p)/(x**2).sum(-1))[..., None]*x      # (km/s)^2 / kpc
    a = acc(x)
    for k in range(int(T/dt)+1):
        if k % keep == 0:
            R = np.linalg.norm(x, axis=-1); out.append(R)
            if k % 400 == 0: worst = np.maximum(worst, np.abs(0.5*(v**2).sum(-1)+phi(R, p)-E0)/PULLS[p][0]**2)
        for c in (Y1, Y0, Y1):        # fourth order, three leaps
            v = v+0.5*c*h*a; x = x+c*h*v; a = acc(x); v = v+0.5*c*h*a
    return np.arange(len(out))*dt*keep, np.array(out), worst
def dwarf_rows():
    names = [d['name'] for d in L.dwarfs()]; t = {x['key']: x for x in csv.DictReader(open(L.DW, encoding='utf-8'))}
    return [t[n] for n in names]
def clock(D, p='main', n=400, seed=21):
    """for each dwarf: share of draws excused, farthest point, time since leaving the zone, share of its past it would be excused."""
    X, V = start(dwarf_rows(), n, seed); rp = nearest(X, V, p); t, R, w = back(X, V, p)
    win = np.array([5*d['r']/d['s']*0.978 for d in D]); zone = R < 1.5*rp[None]; m = zone.any(0)
    since = np.where(m, t[np.argmax(zone, axis=0)], np.inf)
    ex = since <= win[:, None]
    k = np.maximum((win/(t[1]-t[0])).astype(int), 0); share = np.zeros(len(D))
    for i in range(len(D)):           # excused at time t if in the zone at any moment within the window before it
        z = np.cumsum(np.vstack([np.zeros((1, n)), zone[:, i]]), axis=0); q = len(t)-1-k[i]
        share[i] = ((z[k[i]+1:k[i]+1+q]-z[:q]) > 0).mean() if q > 0 else 1
    return dict(excused=ex.mean(1), draws=ex, peri=np.median(rp, 1), apo=np.minimum(np.median(R.max(0), 1), 300.), since=np.median(since, 1), window=win, share=share, drift=float(np.max(w)), now=R[0].mean(1))
def clusters():
    """NLG1's clusters with the largest of three spreads: star-weighted, light-weighted, the table's central one."""
    C, _ = L.clusters(); prof = {}
    for ln in open(L.GV, encoding='utf-8'):
        q = ln.rstrip('\n').split('\t')
        if q[-1].strip() == 'RV': prof.setdefault(q[0].strip(), []).append([float(z) for z in q[1:4]])
    tab = {}
    for ln in open(L.GP, encoding='utf-8'):
        if ln[0] == '#' or ln.startswith('ClusterName'): continue
        q = ln.rstrip('\n').split('\t'); tab[L.re.split(r'\s{2,}', q[0].strip())[0]] = (q[0].strip(), L.first(q[3]), L.first(q[21]))
    out = []
    for c in C:
        full, d, s0 = tab[c['name']]
        P = np.array(sorted(prof.get(full) or prof.get(c['name']) or prof['Sgr 2'])); R = P[:, 0]/206265*d*1e3
        ed = np.concatenate([[0], 0.5*(R[1:]+R[:-1]), [1e9]]); F = ed**2/(ed**2+c['r']**2); w = np.diff(F)
        lw = np.sqrt((w*P[:, 2]**2).sum()/w.sum()); s = max(c['s'], lw, s0); k = s/c['s']
        out.append(dict(c, s=s, up=c['up']*k, lo=c['lo']*k, which=int(np.argmax([c['s'], lw, s0])), star=c['s'], light=lw, mid=s0))
    return out
def read(B, room=L.ROOM, n=1000, seed=31, cls=1):
    M, r, R, dw = L.arrays(B); e = L.errs(B); y = np.log([b['s'] for b in B])
    if dw.sum() < 1: return 0, 1., y*0, y
    t, al, s, p, m = L.chance(y, e, L.bound(M, r, R, cls, room), dw, n, seed)
    return t, p, ((s-y)/e)**2, s
