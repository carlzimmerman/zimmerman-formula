"""Step 2a. Made-up skies: orbits, view, the boost, hidden stars, errors, the finder's cut.
Units inside an orbit: GM = a = 1. Orbits are drawn even in eccentric anomaly and carry a weight
(1 - e cos E) for time, times p_a(s/r)/r for a pair seen at separation s = a r (r = projected distance over size)."""
from common import *
import json
_w = json.load(open(REPO + '/_external_data/wbm8/wbm8_fit.json'))['main']
SHAPE_C = np.array(_w['c']); SHAPE_V = np.array(_w['V'])
SIZE_X = np.array([1.48, 1.83, 1.99]); SIZE_E = np.array([.05, .05, .07])
LS = np.log([0.6, 2.5, 8., 20.])
OUR = {'alpha': SHAPE_C, 'x': SIZE_X}
PUB = {'alpha': np.full(4, 1.3), 'x': SIZE_X}      # row 7: e^1.3 at every separation
S16 = {'alpha': SHAPE_C, 'x': np.full(3, 1.6)}     # row 8

def drawn(shape, rng):
    c = rng.multivariate_normal(shape['alpha'], SHAPE_V)
    return {'alpha': np.clip(c, -.8, 4), 'x': shape['x'] + SIZE_E*rng.standard_normal(3)}

def ln_pa(a, x):
    l = np.log(a); l5, l15 = np.log(5.), np.log(15.)
    return -(x[0]*np.minimum(l, l5) + x[1]*np.clip(l - l5, 0, l15 - l5) + x[2]*np.maximum(l - l15, 0))

def kepler(M, e, n=14):
    M = np.mod(M + np.pi, 2*np.pi) - np.pi; s = np.sign(M); M = abs(M); E = np.full_like(M, np.pi)
    for _ in range(n):
        E -= (E - e*np.sin(E) - M)/(1 - e*np.cos(E))
    return s*E

def view(shape, rng):
    """two unit vectors at right angles, any direction in space"""
    P = rng.standard_normal((3,) + shape); P /= np.sqrt((P**2).sum(0))
    Q = rng.standard_normal((3,) + shape); Q -= (P*Q).sum(0)*P; Q /= np.sqrt((Q**2).sum(0))
    return P, Q

def hidden(m, s, eo, mo, rng, quiet=False, d=None):
    """an unseen star at one of mass m (mass read from the light of both).
    Returns the factor on its mass and the kick on the sky, km/s"""
    q = np.minimum(np.maximum(rng.random(m.shape), .08/m), 1.)
    lum = q**4; f = (1 + q)/(1 + lum)**.25          # true mass of the two over the mass read from their light
    mt = m*f
    lim = s*1000*(1 - eo)/(2.8*((1 + mo/mt)*(1 + eo)/np.sqrt(1 - eo))**.4); lim = np.maximum(lim, .1001)
    ai = .1*(lim/.1)**rng.random(m.shape); ei = np.minimum(np.sqrt(rng.random(m.shape)), .97)
    P, Q = view(m.shape, rng); T = 5.5; n = 2*np.pi*np.sqrt(mt/ai**3)
    M0 = rng.random(m.shape)*2*np.pi
    def xy(t):
        E = kepler(M0 + n*t, ei); return (np.cos(E) - ei)*P[:2] + np.sqrt(1 - ei**2)*np.sin(E)*Q[:2]
    A, B = xy(0), xy(T); w = ai*abs(q/(1 + q) - lum/(1 + lum))
    kick = (B - A)*w/T*4.740470464
    if quiet:                                       # shown only: Gaia would have seen a bend above 0.3 mas
        bend = np.sqrt(((xy(T/2) - (A + B)/2)**2).sum(0))*w/d*1000
        kick = np.where(bend < .3, kick, np.nan)
    return f, kick

def orbits(p, k, shape, rng):
    """k orbits for each pair of the list p (dict of columns), with Newton's speed"""
    n = len(p['sep']); S = (n, k)
    C = lambda q: p[q][:, None]
    d = 1000/(C('plx') + C('splx')*rng.standard_normal(S)); s = C('th')*d/1000
    al = np.interp(np.log(p['sep']), LS, shape['alpha'])[:, None]
    e = .99*rng.random(S)**(1/(al + 1)); E = rng.random(S)*2*np.pi
    c = np.cos(E); sn = np.sin(E); b = np.sqrt(1 - e*e); w = 1 - e*c
    P, Q = view(S, rng); pos = (c - e)*P + b*sn*Q; vel = (-sn*P + b*c*Q)/w
    r = np.hypot(pos[0], pos[1])
    W = w*np.exp(ln_pa(s/r, shape['x']) - ln_pa(s, shape['x']))/r
    par = (vel[0]*pos[0] + vel[1]*pos[1])/r; per = (vel[1]*pos[0] - vel[0]*pos[1])/r
    f1 = np.exp(np.where(C('ca') > 0, .12, .05)*rng.standard_normal(S))
    f2 = np.exp(np.where(C('cb') > 0, .12, .05)*rng.standard_normal(S))
    return dict(d=d, s=s, e=e, W=W, rr=r, par=par, per=per, z=pos[2]/r*s, m1=C('m1')*f1, m2=C('m2')*f2,
                r3s=w/r*s, n1=rng.standard_normal((3,) + S))     # r3s: true distance of the two stars, kAU

def observe(p, o, foot, betas, rng, hid=None, errf=1., quiet=False):
    """x (observed speed over circular speed), cos 2 psi and weight for every beta in the list.
    hid: None, or a mask of the orbits with a further star"""
    C = lambda q: p[q][:, None]
    d, s = o['d'], o['s']; m1, m2 = o['m1'], o['m2']; W = o['W']; kick = None
    if hid is not None:
        at1 = rng.random(s.shape) < .5
        f, kk = hidden(np.where(at1, m1, m2), s, o['e'], np.where(at1, m2, m1), rng, quiet, d)
        if quiet:
            W = np.where(np.isnan(kk[0]) & hid, 0, W); kk = np.nan_to_num(kk)
        m1 = np.where(hid & at1, m1*f, m1); m2 = np.where(hid & ~at1, m2*f, m2); kick = np.where(hid, kk, 0.)
    Mt = m1 + m2; vu = np.sqrt(GMS*Mt*o['rr']/(s*KAU))/1000; f = K*d/1000
    u0, u1 = C('u0'), C('u1'); g = GMS*Mt/(o['r3s']*KAU)**2
    N = o['n1']; cv = p['cov']
    fa = np.where(p['ca'] > 0, errf, 1.)**2; fb = np.where(p['cb'] > 0, errf, 1.)**2
    a11 = (cv[:, 0]*fa + cv[:, 3]*fb)[:, None]; a22 = (cv[:, 1]*fa + cv[:, 4]*fb)[:, None]
    a12 = (cv[:, 2]*fa + cv[:, 5]*fb)[:, None]
    l1 = np.sqrt(a11); l2 = a12/l1; l3 = np.sqrt(np.maximum(a22 - l2**2, 1e-14))
    zd = o['z']/(d*206.264806)                      # depth of the orbit over the distance
    rvm = np.where(p['hasrv'], 0., 30.)[:, None]*N[2]*C('ang')/f    # radial speed not known: 30 km/s
    nx = l1*N[0] - p['common'][:, :1]*zd + rvm*u0
    ny = l2*N[0] + l3*N[1] - p['common'][:, 1:]*zd + rvm*u1
    cut = .44428*C('plxraw')**1.5*C('th')**-.5
    out = []
    for b in betas:
        B = vu*boost(g, foot, b)
        vx = B*(o['par']*u0 - o['per']*u1); vy = B*(o['par']*u1 + o['per']*u0)
        if kick is not None:
            vx = vx + kick[0]; vy = vy + kick[1]
        px = vx/f + nx; py = vy/f + ny
        rx, ry = px + p['per'][:, :1], py + p['per'][:, 1:]; r_ = np.hypot(rx, ry)
        ok = r_ < cut + 2*np.sqrt((cv[:, 0] + cv[:, 3])[:, None]*rx**2 + (cv[:, 1] + cv[:, 4])[:, None]*ry**2)/r_
        v = np.hypot(px, py); cp = (px*u0 + py*u1)/v
        out.append((v*C('d')*K/1000/C('vc'), 2*cp**2 - 1, W*ok))
    return out

def pick(p, shape, foot, beta, h, rng, k=64, errf=1., quiet=False):
    """one made-up reading: x and cos 2 psi for each pair; orbits that fail the cut have no weight"""
    n = len(p['sep']); o = orbits(p, k, shape, rng); has = np.repeat(rng.random(n)[:, None] < h, k, 1)
    x, q, W = observe(p, o, foot, [beta], rng, has, errf, quiet)[0]
    c = np.cumsum(W, 1); j = (c < rng.random(n)[:, None]*c[:, -1:]).sum(1).clip(0, k - 1); i = np.arange(n)
    return x[i, j], q[i, j]

BETAS = [-1., 0., 1., 2.]
LO, HI, NF = -4., 1.6, 280                          # fine steps of ln x, 0.02 wide

def table(p, shape, seed, k=1600, errf=1., quiet=False):
    """spread of ln x of every pair: [footing, no / with a further star, boost, pair, step]"""
    rng = np.random.default_rng(seed); n = len(p['sep']); H = np.zeros((2, 2, 4, n, NF), np.float32)
    nk = min(k, 200)
    for lo in range(0, n, 1000):
        q = {a: v[lo:lo + 1000] for a, v in p.items()}; m = len(q['sep']); row = np.repeat(np.arange(m), nk)
        for _ in range(k//nk):
            o = orbits(q, nk, shape, rng)
            for h in (0, 1):
                st = rng.bit_generator.state
                for fi, foot in enumerate(A0):
                    rng.bit_generator.state = st
                    hid = np.ones(o['s'].shape, bool) if h else None
                    for bi, (x, _c, W) in enumerate(observe(q, o, foot, BETAS, rng, hid, errf, quiet)):
                        i = ((np.log(x).ravel() - LO)/(HI - LO)*NF).astype(int).clip(0, NF - 1)
                        H[fi, h, bi, lo:lo + 1000] += np.bincount(row*NF + i, W.ravel(), m*NF).reshape(m, NF).astype(np.float32)
    H /= H.sum(-1, keepdims=True)
    return H

def load(ordinary=False):
    z = dict(np.load(BIG + ('/pairs_ord.npz' if ordinary else '/pairs.npz')))
    z['u0'], z['u1'] = z['u'][:, 0], z['u'][:, 1]; del z['u']
    return z

def sub(p, m):
    return {a: v[m] for a, v in p.items()}
