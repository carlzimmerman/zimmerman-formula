"""WPS1: how many wide pairs, with what follow-up, would settle Newton against the law's boost? A forecast on made-up companions; no real pair's speed is read
(only distance, separation, brightness, mass and RUWE of the pairs in WBM20's catalogue). Usage: wps1.py can|alt [seed]"""
import sys, numpy as np
foot = sys.argv[1]; rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
A0 = {'can': 9.3603e-11, 'alt': 1.1312e-10}[foot]; GEXT = 233e3**2/(8.12*3.0857e19)   # Milky Way's pull at the Sun
def gN(M, s): return 5.930e-3*M/(s*1e3)**2                                               # m/s^2, s in kau
def boost(M, s):                                                                        # speed factor of the law g^2/(a0+g)=gN inside the Milky Way's pull, averaged over directions
    ye = (GEXT/A0)**2/(1+GEXT/A0); y = np.hypot(gN(M, s)/A0, ye); r = np.sqrt(.25+1/y); nu = .5+r; return np.sqrt(nu*(1-(1/y)/(2*r*nu)/3))
z = np.load('../../_external_data/wbm20/census.npz'); C = {k: z[k] for k in ('d', 's', 'th', 'G1', 'G2', 'M1', 'M2', 'ruwe1', 'ruwe2')}
th = C['s']*1e3/C['d']; M = C['M1']+C['M2']; y = gN(M, C['s'])/A0; ok = (th >= 4) & (np.maximum(C['ruwe1'], C['ruwe2']) < 1.10) & (C['s'] < 30)
faint = np.maximum(C['G1'], C['G2']); weak, strong = ok & (y < 1), ok & (y > 4) & (y < 60)
def kep(MA, e):
    E = MA+e*np.sin(MA)
    for _ in range(7): E = E-(E-e*np.sin(E)-MA)/(1-e*np.cos(E))
    return E
def angles(n): return rng.uniform(0, 2*np.pi, n), np.arccos(rng.uniform(-1, 1, n)), rng.uniform(0, 2*np.pi, n)
def frame(om, inc, Om):
    c, s = np.cos, np.sin
    return (np.array([c(Om)*c(om)-s(Om)*s(om)*c(inc), s(Om)*c(om)+c(Om)*s(om)*c(inc), s(om)*s(inc)]), np.array([-c(Om)*s(om)-s(Om)*c(om)*c(inc), -s(Om)*s(om)+c(Om)*c(om)*c(inc), c(om)*s(inc)]))
def outer(n):                                                                           # wide orbits, free of scale: speed in units of sqrt(GM/s): along the separation, across it, along the sight; e uniform, reweighted later
    e = rng.uniform(0, .995, n); E = kep(rng.uniform(0, 2*np.pi, n), e); P, Q = frame(*angles(n)); b = np.sqrt(1-e*e)
    r = P*(np.cos(E)-e)+Q*b*np.sin(E); v = (-P*np.sin(E)+Q*b*np.cos(E))/(1-e*np.cos(E)); s = np.hypot(r[0], r[1]); v = v*np.sqrt(s)
    return (v[0]*r[0]+v[1]*r[1])/s, (v[1]*r[0]-v[0]*r[1])/s, v[2], e, s**.6             # s**.6: a^-1.6 law of orbit sizes at given s
def companions(Mh, d, n, ql, lpm=5.03, lps=2.28):
    """one hidden star each: what Gaia keeps, and what follow-up would see. q law: slope in three zones (WBM27) + ql"""
    lP = np.empty(n); q = np.empty(n); todo = np.arange(n)
    while len(todo): x = rng.normal(lpm, lps, len(todo)); g = (x > 0) & (x < 8.5); lP[todo[g]] = x[g]; todo = todo[~g]
    P = 10**lP/365.25; a0_ = (Mh*1.4*P*P)**(1/3); g = np.where(a0_ < 30, .62, np.where(a0_ < 100, -.12, -.50))+ql; u = rng.random(n); k = np.where(abs(g+1) < 1e-6, 1e-6, g+1); q = (.08**k+u*(1-.08**k))**(1/k)
    a = (Mh*(1+q)*P*P)**(1/3); l = q**5.; pc = q/(1+q)-l/(1+l); e = np.where(P < .03, 0, rng.uniform(0, .9, n)); b = np.sqrt(1-e*e); F1, F2 = frame(*angles(n)); T0 = rng.random(n); w = 2*np.pi*a/P*4.74047
    def at(t): E = kep(2*np.pi*((t/P+T0) % 1), e); cE, sE = np.cos(E), np.sin(E); return cE, sE, 1-e*cE
    ts = np.sort(rng.uniform(-2.75, 2.75, 36)); X = np.zeros((2, 36, n))
    for i, t in enumerate(ts): cE, sE, _ = at(t); X[:, i] = (F1[:2]*(cE-e)+F2[:2]*b*sE)*a
    Z = np.c_[np.ones(36), ts, np.sin(2*np.pi*ts), np.cos(2*np.pi*ts)]; H = np.linalg.pinv(Z); co = np.einsum('ki,cin->ckn', H, X); res = X-np.einsum('ik,ckn->cin', Z, co)
    kick = co[:, 1]*pc*4.74047; rms = np.sqrt((res**2).sum((0, 1))/72)*pc/d*1e3          # km/s; mas
    return dict(lP=lP, P=P, q=q, a=a, l=l, pc=pc, e=e, b=b, F1=F1, F2=F2, w=w, at=at, kick=kick, rms=rms, ang=np.hypot(*X[:, 18])/d)
def sees_ir(ang, dG):                                                                    # sharp infrared picture (adaptive optics, 5 to 10 m): faintest companion seen, magnitudes in K
    return .5*dG < np.interp(ang, [.05, .1, .2, .5, 1., 2.], [.5, 3., 5., 7., 8., 8.5])*(ang > .05)
def make(sel, n, gmax, dmax, ql=0., s1=.15, lpm=5.03):
    i = np.where(sel & (faint < gmax) & (C['d'] < dmax))[0]; i = rng.choice(i, n); d, s, m = C['d'][i], C['s'][i], M[i]; Mh = np.where(rng.random(n) < .5, C['M1'][i], C['M2'][i]); vc = 29.785*np.sqrt(m/(s*1e3))
    ur, ut, uz, e, w = outer(n); be = boost(m, s)-1; noise = .03*np.sqrt(2)*4.74047*d/1e3/vc; no = rng.normal(size=(2, n))*noise; H = companions(Mh, d, n, ql, lpm); dG = -2.5*np.log10(H['l'])
    keep = (H['rms'] < s1*np.sqrt(1.1**2-1)) & ~((H['ang'] > .8) & (dG < 8)) & (H['a'] < s*1e3/5); f = np.sqrt((m+Mh*H['q'])/(m+Mh*((1+H['l'])**.2-1))); ms = np.exp(rng.normal(size=n)*.03); f = f*ms; ph = rng.uniform(0, 2*np.pi, n); K = H['kick']/vc; kr, kt = K[0]*np.cos(ph)-K[1]*np.sin(ph), K[0]*np.sin(ph)+K[1]*np.cos(ph)
    return dict(ur=ur, ut=ut, uz=uz, e=e, w=w, be=be, no=no, vc=vc, H=H, dG=dG, keep=keep, f=f, ms=ms, kr=kr, kt=kt, n=n)
def follow(D, sig, K, T, ir, offs=.15):
    """which hidden stars would be found: speeds changing over K visits in T years (error sig km/s), the two stars' speeds along the sight too different for any bound pair (scatter offs km/s from the stars' own surfaces), a picture"""
    H, n = D['H'], D['n']; found = np.zeros(n, bool)
    if K:
        V = []
        for t in np.linspace(0, T, K)+rng.uniform(-.05, .05, K)*(K > 1): cE, sE, r = H['at'](t+3); V.append((-H['F1'][2]*sE+H['F2'][2]*H['b']*cE)/r*H['w']*H['pc'])
        V = np.array(V); O = V+rng.normal(size=V.shape)*sig
        if K > 1: from scipy.stats import chi2; found |= ((O-O.mean(0))**2).sum(0)/sig**2 > chi2.isf(1e-3, K-1)
        found |= np.abs(O.mean(0)+D['uz']*D['vc']*(1+D['be']/2)*D['f']+rng.normal(size=n)*offs) > 1.7*D['vc']+3*offs
    return found | (sees_ir(H['ang'], D['dG']) if ir else False)
UB = np.r_[0, np.linspace(.1, 1.8, 18), 2.2, 2.8, 3.6, 5, 8]; NA = 4
def hist(ur, ut, w): u = np.hypot(ur, ut); a = np.minimum((np.arctan2(np.abs(ut), np.abs(ur))/(np.pi/2)*NA).astype(int), NA-1); h = np.histogram2d(u, a, bins=[UB, np.arange(NA+1)], weights=w)[0].ravel(); return h
def templ(D, found, B, al, phi, A, fr):
    """chance of each cell; phi multiplies the odds of a hidden star left over; fr = companions per star; 1 pair in 100 is taken as unexplained, spread evenly: without it nearly empty cells give false precision"""
    w = D['w']*(1+al)*np.clip(D['e'], 1e-3, 1)**al; sc = A*(1+B*D['be']); c = hist(D['ur']*sc*D['ms']+D['no'][0], D['ut']*sc*D['ms']+D['no'][1], w); c /= w.sum()
    k = D['keep'] & ~found; h = hist((D['ur']*sc*D['f']+D['kr']+D['no'][0])[k], (D['ut']*sc*D['f']+D['kt']+D['no'][1])[k], w[k])/w.sum(); p1 = 2*fr/(1-fr); T = c+phi*p1*h; T = T/T.sum(); return .99*T+.01/len(T), phi*p1*h.sum()/(c.sum()+phi*p1*h.sum())
def forecast(Dw, Ds, fw, fs, Dws, Dss, fr=.45, ratio=1., sphi=.5, sdal=.3, spop=()):
    """errors of B for one weak pair (scale as N^-1/2) with everything else free, and the shift of B if the hidden stars are other than told"""
    th0 = np.array([0., 1., 0., 1., 1.]); st = np.array([.25, .15, .15, .2, .03])          # B, eccentricity slope, its change in the weak pairs, odds of hidden stars, mass scale
    P = lambda t: (templ(Dw, fw, t[0], t[1]+t[2], t[3], t[4], fr)[0], templ(Ds, fs, t[0], t[1], t[3], t[4], fr)[0]); p0 = P(th0); J = []
    for i in range(5): a, b = th0.copy(), th0.copy(); a[i] += st[i]; b[i] -= st[i]; x, y_ = P(a), P(b); J.append([(x[k]-y_[k])/(2*st[i]) for k in (0, 1)])
    F = sum(r*np.einsum('ic,jc,c->ij', np.array([j[k] for j in J]), np.array([j[k] for j in J]), 1/p0[k]) for k, r in ((0, 1.), (1, ratio))); pri = np.array([0, 0, sdal**-2, sphi**-2, 0])
    def err(N): return np.sqrt(np.linalg.inv(N*F+np.diag(pri))[0, 0])
    def bias(N, alt):
        g = sum(r*np.array([(j[k]*(alt[k]-p0[k])/p0[k]).sum() for j in J]) for k, r in ((0, 1.), (1, ratio))); return (np.linalg.inv(N*F+np.diag(pri))@(N*g))[0]
    return err, bias, p0
