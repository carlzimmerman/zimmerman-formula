"""OCL1 second program: shared tools.
Width of a cluster: from the empirical characteristic function (ECF) of PAIR differences of the motion across the
bulk motion.  Q(t) = mean over pairs of cos(t (u_i-u_j)) x exp(t^2 (e_i^2+e_j^2)/2) is an unbiased reading of
|phi(t)|^2 with the errors taken out star by star; the bulk speed drops out; a stray star counts at most as one star."""
import os, glob, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
D = os.path.join(ROOT, 'real_research', 'data')
G = 4.30091e-3; ACC = 3.2408e-11; K = 4.74047
A0 = {'canonical': 9.360e-11/ACC, 'alt': 1.130e-10/ACC}

def tsv(path):
    L = [l.rstrip('\n') for l in open(path) if not l.startswith('#') and l.strip()]
    h = L[0].split('\t'); rows = []
    for l in L[1:]:
        p = l.split('\t')
        if len(p) < len(h) or p[0].startswith('--') or not p[0].strip(): continue
        rows.append(p)
    return h, rows
def fl(x):
    x = x.strip()
    try: return float(x)
    except ValueError: return np.nan
def clusters():
    h, r = tsv(os.path.join(D, 'oc_hunt2024_clusters.tsv'))
    T = {k: np.array([fl(p[i]) for p in r]) for i, k in enumerate(h) if k not in ('Name', 'Type')}
    T['Name'] = np.array([p[h.index('Name')].strip() for p in r]); T['Type'] = np.array([p[h.index('Type')].strip() for p in r])
    return T
COL = ['inrj','Prob','RA_ICRS','DE_ICRS','pmRA','e_pmRA','pmDE','e_pmDE','pmRApmDECor','Plx','e_Plx','RUWE','NSS','Gmag','BP-RP','RV','e_RV','Mass50']
def members(T, cache=None):
    """all stars with inrj=1; cid = row in the cluster table"""
    if cache and os.path.exists(cache):
        z = np.load(cache); return {k: z[k] for k in z.files}
    idx = {n: i for i, n in enumerate(T['Name'])}; out = {k: [] for k in COL}; cid = []
    for f in sorted(glob.glob(os.path.join(D, 'opencluster_hr24', 'members', '*.tsv'))):
        h, r = tsv(f); ii = [h.index(k) for k in COL]; nm = h.index('Name')
        for p in r:
            if p[h.index('inrj')].strip() != '1': continue
            cid.append(idx[p[nm].strip()])
            for k, i in zip(COL, ii): out[k].append(fl(p[i]))
    S = {k: np.array(v) for k, v in out.items()}; S['cid'] = np.array(cid)
    if cache: np.savez(cache, **S)
    return S

# ---------------------------------------------------------------- sky geometry
def basis(ra, de):
    ra, de = np.radians(ra), np.radians(de)
    n = np.stack([np.cos(de)*np.cos(ra), np.cos(de)*np.sin(ra), np.sin(de)], -1)
    ea = np.stack([-np.sin(ra), np.cos(ra), 0*ra], -1)
    ed = np.stack([-np.sin(de)*np.cos(ra), -np.sin(de)*np.sin(ra), np.cos(de)], -1)
    return n, ea, ed
def tukey_loc(x, s):
    m = np.median(x)
    for _ in range(12):
        w = np.clip(1-((x-m)/(5*s))**2, 0, None)**2; m = np.sum(w*x)/max(np.sum(w), 1e-9)
    return m
def across(S, sel, dist, pm=None, rv=None):
    """bulk velocity in space, then u = part across it, v = part along it (km/s) for the stars sel of one cluster.
    Radial bulk speed: robust centre of the members' RVs if 3 or more, combined with the narrowing on the sky."""
    ra, de = S['RA_ICRS'][sel], S['DE_ICRS'][sel]
    a = K*dist/1000.*(S['pmRA'][sel] if pm is None else pm[0]); b = K*dist/1000.*(S['pmDE'][sel] if pm is None else pm[1])
    n, ea, ed = basis(ra, de); n0 = n.mean(0); n0 /= np.linalg.norm(n0)
    r0 = np.degrees(np.arctan2(n0[1], n0[0])); d0 = np.degrees(np.arcsin(n0[2])); _, a0, dd0 = basis(np.array(r0), np.array(d0))
    r = S['RV'][sel] if rv is None else rv; er = S['e_RV'][sel]; g = np.isfinite(r) & np.isfinite(er) & (er < 5)
    if g.sum() >= 3:
        m = np.median(r[g]); sm = max(1.48*np.median(abs(r[g]-m)), 0.7); vr = tukey_loc(r[g], sm); evr = np.hypot(1.2*sm/np.sqrt(g.sum()), 0.3)
    else: vr, evr = 0., 40.
    va, vd = np.median(a), np.median(b); w0 = 1/evr**2; p0 = vr
    for _ in range(8):
        V = va*a0+vd*dd0+vr*n0
        x, y = a-ea@V, b-ed@V
        sx = max(1.48*np.median(abs(x-np.median(x))), .05); sy = max(1.48*np.median(abs(y-np.median(y))), .05)
        dx, dy = tukey_loc(x, sx), tukey_loc(y, sy); va += dx; vd += dy
        tx, ty = ea@n0, ed@n0; tx = tx-tx.mean(); ty = ty-ty.mean()   # d(motion)/d(vr)
        x, y = x-dx, y-dy; wx = np.clip(1-(x/(5*sx))**2, 0, None)**2/sx**2; wy = np.clip(1-(y/(5*sy))**2, 0, None)**2/sy**2
        dv = (np.sum(wx*x*tx)+np.sum(wy*y*ty)+w0*(p0-vr))/(np.sum(wx*tx*tx)+np.sum(wy*ty*ty)+w0); vr += dv
        if abs(dv) < 1e-4: break
    V = va*a0+vd*dd0+vr*n0; pa, pd = ea@V, ed@V; q = np.hypot(pa, pd); ca, cd = pa/q, pd/q
    f = K*dist/1000.; s1, s2, c = S['e_pmRA'][sel]*f, S['e_pmDE'][sel]*f, S['pmRApmDECor'][sel]
    eu = np.sqrt(cd**2*s1**2+ca**2*s2**2-2*ca*cd*c*s1*s2); ev = np.sqrt(ca**2*s1**2+cd**2*s2**2+2*ca*cd*c*s1*s2)
    rr = (S['RV'][sel] if rv is None else rv)-n@V
    # distance across the sky from the centre, pc
    R = dist*np.arccos(np.clip(n@n0, -1, 1))
    return dict(u=-cd*a+ca*b, eu=eu, v=ca*a+cd*b-q, ev=ev, w=rr, R=R, V=np.array([va, vd, vr]), evr=evr)

# ---------------------------------------------------------------- speeds, law and Newton
def _layout(kind, c):
    """density at x = r/R_half(sky), for x on a log grid; c = tidal radius / half radius"""
    x = np.logspace(-2.5, np.log10(c) if kind == 'king' else 2.5, 500)
    if kind == 'plummer': return x, (1+x*x)**-2.5
    if kind == 'hernquist': a = 1/1.8153; return x, 1/(x*(x+a)**3)
    # King 1962 with core rc and edge c; rc set so that half the stars on the sky lie inside 1
    def half(rc):
        y = np.linspace(0, c, 4000)[1:]; s = (1/np.sqrt(1+(y/rc)**2)-1/np.sqrt(1+(c/rc)**2))**2
        m = np.cumsum(s*y); return np.interp(.5*m[-1], m, y)
    lo, hi = 1e-3, 50.*c
    for _ in range(45):
        mid = np.sqrt(lo*hi)
        if half(mid) > 1: hi = mid
        else: lo = mid
    rc = np.sqrt(lo*hi); z = np.sqrt((1+(x/rc)**2)/(1+(c/rc)**2)); z = np.minimum(z, 1-1e-12)
    return x, np.clip((np.arccos(z)/z-np.sqrt(1-z*z))/z**2, 0, None)
_C = {}
def shape_tab(kind, c):
    c = round(float(np.clip(c, 1.7, 12)), 1) if kind == 'king' else 0
    if (kind, c) not in _C:
        x, rho = _layout(kind, c if c else 1); dm = rho*x**3; l = np.log(x)
        M = np.concatenate([[0], np.cumsum(.5*(dm[1:]+dm[:-1])*np.diff(l))]); M += dm[0]/3; dm = dm/M[-1]; M = M/M[-1]
        _C[kind, c] = (x, dm, M, l)
    return _C[kind, c]
def speed(M, R, c, a0, kind='king'):
    """sigma of one part of the speed, whole cluster; a0=0 is Newton"""
    x, dm, m, l = shape_tab(kind, c); gn = G*M*m/(x*R)**2
    g = gn/2+np.sqrt(gn**2/4+gn*a0)
    return np.sqrt(np.trapz(g*x*R*dm, l)/np.trapz(dm, l)/3)
def speeds(T, ids, fm=1., fr=1., kind='king'):
    out = {}
    for key, a in [('newton', 0.), ('canonical', A0['canonical']), ('alt', A0['alt'])]:
        out[key] = np.array([speed(T['MassJ'][i]*fm, T['r50Jpc'][i]*fr, T['rJpc'][i]/T['r50Jpc'][i]/fr, a, kind) for i in ids])
    return out

# ---------------------------------------------------------------- doubles
def doubles(n, rng, recipe, mass, dist, gmag, los=False):
    """one part of the extra motion of the light centre of n double stars (km/s), a Gaia-like straight-line fit over 34 months.
    returns v, keep (RUWE-like below 1.4)"""
    if recipe == 'raghavan':   P = 10**rng.normal(5.03, 2.28, n); q = rng.uniform(.1, 1, n); e = rng.uniform(0, .9, n)
    elif recipe == 'dm':       P = 10**rng.normal(4.8, 2.3, n); q = np.clip(rng.normal(.45, .3, n), .08, 1); e = np.sqrt(rng.uniform(0, .9, n))
    elif recipe == 'opik':     # flat in log axis 0.02..3000 au, light partners preferred
        a = 10**rng.uniform(np.log10(.02), np.log10(3000), n); q = .08+.92*rng.uniform(0, 1, n)**1.6; P = 365.25*np.sqrt(a**3/(mass*(1+q))); e = rng.uniform(0, .8, n)
    P = np.clip(P, 1, 1e9); mt = mass*(1+q); a = (mt*(P/365.25)**2)**(1/3.)
    e = np.where(P < 10, 0, e)
    res = a/dist > 0.7                      # seen as two stars: each has its own motion
    l2 = q**4; fac = np.where(res, q/(1+q), q/(1+q)-l2/(1+l2))
    t = np.linspace(-517, 517, 24)[None, :]; Mn = 2*np.pi*(t/P[:, None]+rng.uniform(0, 1, n)[:, None]); E = Mn+e[:, None]*np.sin(Mn)
    for _ in range(12): E = E-(E-e[:, None]*np.sin(E)-Mn)/(1-e[:, None]*np.cos(E))
    X = np.cos(E)-e[:, None]; Y = np.sqrt(1-e**2)[:, None]*np.sin(E)
    ci = rng.uniform(-1, 1, n); w = rng.uniform(0, 2*np.pi, n); O = rng.uniform(0, 2*np.pi, n); si = np.sqrt(1-ci**2)
    x1 = X*np.cos(w)[:, None]-Y*np.sin(w)[:, None]; y1 = X*np.sin(w)[:, None]+Y*np.cos(w)[:, None]
    amp = (fac*a)[:, None]
    p1 = amp*(x1*np.cos(O)[:, None]-y1*(ci*np.sin(O))[:, None]); p2 = amp*(x1*np.sin(O)[:, None]+y1*(ci*np.cos(O))[:, None])
    tt = t-t.mean(); s1 = (p1*tt).sum(1)/(tt**2).sum(); s2 = (p2*tt).sum(1)/(tt**2).sum()   # au/day
    r = np.hypot(p1-p1.mean(1)[:, None]-s1[:, None]*tt, p2-p2.mean(1)[:, None]-s2[:, None]*tt)
    rms = np.sqrt((r**2).mean(1)/2)/dist*1000.    # mas
    sig = np.interp(gmag, [6, 13, 15, 17, 19, 21], [.12, .12, .2, .5, 1.5, 4.])
    keep = np.sqrt(1+(rms/sig)**2) < 1.4
    v = np.stack([s1, s2], 1)*1731.457
    if los:                                       # speed along the line of sight, middle of 12 visits, primary's light
        vz = amp*0; z = (q/(1+q)*a)[:, None]*y1*si[:, None]
        dt = 0.001*P[:, None]; M2 = Mn+2*np.pi*.001; E2 = M2+e[:, None]*np.sin(M2)
        for _ in range(12): E2 = E2-(E2-e[:, None]*np.sin(E2)-M2)/(1-e[:, None]*np.cos(E2))
        X2 = np.cos(E2)-e[:, None]; Y2 = np.sqrt(1-e**2)[:, None]*np.sin(E2)
        z2 = (q/(1+q)*a)[:, None]*(X2*np.sin(w)[:, None]+Y2*np.cos(w)[:, None])*si[:, None]; vz = (z2-z)/dt*1731.457
        return np.median(vz[:, ::2], 1), np.std(vz[:, ::2], 1)*1.25/np.sqrt(12), keep
    return v, keep
_B = {}
def bank(recipe, los=False):
    """motions of doubles left after the RUWE cut, for the fit; stars drawn like members (no motion used)"""
    if (recipe, los) not in _B:
        rng = np.random.default_rng(77); n = 30000
        m = np.clip(np.exp(rng.normal(np.log(.75), .4, n)), .2, 4); d = rng.uniform(150, 1000, n); g = np.clip(rng.normal(15., 2., n), 7, 18)
        if los:
            v, ev, k = doubles(n, rng, recipe, np.clip(m*1.5, .8, 5), d, np.clip(g-3, 6, 13), True); _B[recipe, los] = v[k & (ev < 1)]
        else:
            v, k = doubles(n, rng, recipe, m, d, g); _B[recipe, los] = v[k].ravel()
        x = np.sort(abs(_B[recipe, los])); T = np.logspace(-2.5, 3, 500)
        x = x[::max(1, len(x)//6000)]; _B[recipe, los] = (T, np.cos(T[:, None]*x[None, :]).mean(1), np.percentile(x, [25, 50, 75, 90]))
    return _B[recipe, los]
def cfB(t, recipe, los=False):
    T, c, _ = bank(recipe, los); return np.interp(np.log(np.maximum(abs(t), 1e-9)), np.log(T), c)

# ---------------------------------------------------------------- the width
LS = np.linspace(-2.2, 1.0, 81); FS = np.linspace(0, .6, 13); KS = np.array([.35, .7, 1.15, 1.8])
def table(u, e, sref, recipe, fixf=None, los=False):
    """log chance of the four Q's of one cluster on the grid (width, share of doubles)"""
    t = KS/max(sref, .8*np.median(e)); fs = FS if fixf is None else np.array([fixf]); m = len(t)
    te = t[:, None]*e[None, :]; a = np.exp(-te**2); a /= a.sum(1)[:, None]
    z = a*np.exp(1j*t[:, None]*(u-np.median(u))[None, :]+te**2/2)
    Q = (abs(z.sum(1))**2-(abs(z)**2).sum(1))/(1-(a**2).sum(1))
    W0 = a@a.T; E = e**2; W1 = np.einsum('ai,bi,abi->ab', a, a, np.exp(-np.multiply.outer(np.outer(t, t), E))); W2 = np.einsum('ai,bi,abi->ab', a, a, np.exp(np.multiply.outer(np.outer(t, t), E)))
    s = 10**LS; P = lambda x: np.exp(-.5*np.multiply.outer(s**2, x**2))[:, None]*((1-fs)[None, (slice(None))].reshape(1, -1, *([1]*np.ndim(x)))+fs.reshape(1, -1, *([1]*np.ndim(x)))*cfB(x, recipe, los)[None, None])
    p = P(t); pp = P(np.add.outer(t, t)); pm = P(np.subtract.outer(t, t)); pq = p[..., :, None]*p[..., None, :]
    Cr = .5*(pp*W1+pm*W2)-pq*W0; Ci = .5*(pm*W2-pp*W1); C = 4*pq*Cr+2*(Cr**2+Ci**2)+1e-7*np.eye(m)
    C = C*(1+1e-6*np.eye(m)); r = Q-p**2
    sg, ld = np.linalg.slogdet(C); x = np.linalg.solve(C, r[..., None])[..., 0]
    return -.5*(r*x).sum(-1)-.5*ld
_x, _w = np.polynomial.hermite_e.hermegauss(9); _w = _w/_w.sum()
AG = np.linspace(-.6, 1.8, 121); TG = np.array([.02, .05, .08, .12, .16, .2, .26, .34])
def cube(L, l0, l1):
    """log chance of one cluster over (A, own scatter, share of doubles)"""
    mu = l0+AG*(l1-l0); x = mu[:, None, None]+TG[None, :, None]*_x; i = np.clip((x-LS[0])/(LS[1]-LS[0]), 0, len(LS)-1.001); j = i.astype(int); f = (i-j)[..., None]
    y = L[j]*(1-f)+L[j+1]*f; top = y.max(2, keepdims=True)
    return (top[:, :, 0]+np.log((np.exp(y-top)*_w[:, None]).sum(2)))
def peak(c):
    pr = c.max((1, 2)); k = int(np.clip(pr.argmax(), 1, len(AG)-2)); a, b, d = pr[k-1:k+2]
    j = np.unravel_index(c[k].argmax(), c[k].shape); h = a-2*b+d
    return AG[k]+(AG[1]-AG[0])*(.5*(a-d)/h if h < 0 else 0), TG[j[0]], j[1], pr
def fitA(us, es, sp, foot=('canonical', 'alt'), recipe='raghavan', fixf=None, los=False, nboot=300, sref=None, rng=None):
    """us, es: lists over clusters; sp: speeds. One fit for all clusters."""
    ln, lc = np.log10(sp['newton']), np.log10(sp['canonical']); A = .5
    for it in range(4):
        sr = 10**(ln+A*(lc-ln))
        Ls = [table(u, e, s, recipe, fixf, los) for u, e, s in zip(us, es, sr)]
        cu = np.array([cube(L, a, b) for L, a, b in zip(Ls, ln, lc)]); An, tau, jf, _ = peak(cu.sum(0)); An = np.clip(An, -.1, 1.3)
        if abs(An-A) < .06: break
        A = An
    rng = rng or np.random.default_rng(5); out = {}
    for ft in foot:
        if ft != 'canonical': cu = np.array([cube(L, a, b) for L, a, b in zip(Ls, ln, np.log10(sp[ft]))])
        a, tau, jf, pr = peak(cu.sum(0)); n = len(cu)
        bs = [peak(np.tensordot(np.bincount(rng.integers(0, n, n), minlength=n).astype(float), cu, 1))[0] for _ in range(nboot)] if nboot else [np.nan]
        out[ft] = dict(A=a, e=np.std(bs), tau=tau, f=(FS if fixf is None else [fixf])[jf], jf=jf, cu=cu)
    # width of each cluster at the common share of doubles
    jf = out[foot[0]]['jf']; P = np.array([L[:, jf] for L in Ls]); k = P.argmax(1); w = 10**LS[k]
    out['L'] = P; out['w'] = w; out['n'] = len(us)
    return out
def shape(us, es, ws, nboot=200, seed=3):
    """90th over 50th hundredth of |u - middle| / total width, stars of all clusters together; errors by drawing clusters"""
    x = [abs(u-np.median(u))/np.sqrt(w**2+e**2) for u, e, w in zip(us, es, ws)]
    f = lambda L: np.divide(*np.percentile(np.concatenate(L), [90, 50])); r = np.random.default_rng(seed)
    return f(x), np.std([f([x[i] for i in r.integers(0, len(x), len(x))]) for _ in range(nboot)])
# ---------------------------------------------------------------- choice of stars
def choose(T, S, small=True, ecut=.15, ruwe=1.4, nmin=20, extra=None, cl=None):
    d = T['dist50'][S['cid']]; em = K*d/1000*np.sqrt((S['e_pmRA']**2+S['e_pmDE']**2)/2)
    ok = (S['RUWE'] < ruwe) & (S['NSS'] == 0) & (em < ecut) & np.isfinite(S['pmRA'])
    if extra is not None: ok &= extra
    good = np.isfinite(T['MassJ']) & np.isfinite(T['r50Jpc']) & np.isfinite(T['rJpc']) & (T['MassJ'] > 0)
    if small is True: good &= T['NJ'] <= 250
    elif small == 'big': good &= T['NJ'] > 250
    if cl is not None: good &= cl
    cnt = np.bincount(S['cid'][ok], minlength=len(T['Name'])); ids = np.where(good & (cnt >= nmin))[0]
    o = np.argsort(S['cid'], kind='stable'); o = o[ok[o]]; c = S['cid'][o]
    return ids, [o[np.searchsorted(c, i):np.searchsorted(c, i, 'right')] for i in ids]
