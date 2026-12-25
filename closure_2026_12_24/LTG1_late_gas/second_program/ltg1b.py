#!/usr/bin/env python3
"""LTG1, second program. Do gas-rich discs turn slowly at their edge because their gas came late?

Written from FROZEN_CRITERIA.md and the stores alone, without the first program or its reading.
Modes:
  paper             part 1: histories against star birth, no measured speed is loaded
  cal FOOT          strengths of the made-up causes (no measured speed)
  plan FOOT WORLD N made-up skies of one world (no measured speed)
  lines             weights, lines and power from the skies (no measured speed)
  seal              write SEAL.json (hashes of rules, program, lines)
  read              the real discs; refuses to run unless SEAL.json fits the files on disk
"""
import os, sys, json, hashlib, datetime
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_k, '1')
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
EXT = os.path.join(ROOT, '_external_data')
LINES = os.path.join(HERE, 'lines_b.json')
KPC = 3.0857e19
A0 = {'can': 9.36e-11 * KPC / 1e6, 'alt': 1.13e-10 * KPC / 1e6}     # (km/s)^2 per kpc
G = 4.30091e-6
RET = 0.41          # share of new star mass given back to gas (Chabrier)
TSTART = 13.0       # billion years since star birth began
WANT = -0.055       # slope on gas share at the edge that has to be explained
LAST = {'T2': (2, 0.0), 'T3': (3, 0.0), 'T4l': (4, -0.15), 'T1': (1, 0.0)}
NOAGE = ['law', 'field', 'kink', 'loss', 'lossflat', 'lossred+', 'lossred-', 'lossrough', 'halo1', 'halo2']
LATE = ['T2', 'T2m', 'T3', 'T4l']      # T2m: T = 2 with rates set so that gas share alone reads WANT
SHOWN = ['T1', 'notrace', 'T2loose', 'T2ml', 'lossml', 'halored']
WORLDS = ['main', 'field', 'st+', 'st-', 'gas+', 'red+', 'red-', 'image']
SAMPLES = ['all', 'lastout', 'rd2', 'mb95', 'tilt', 'nobulge']


# ------------------------------------------------------------------ data
def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


def seal_ok():
    p = os.path.join(HERE, 'SEAL.json')
    if not os.path.exists(p):
        return False
    s = json.load(open(p))
    return all(sha(os.path.join(HERE, f)) == h for f, h in s['sha256'].items()) and \
        {'RULES_B.md', 'ltg1b.py', 'lines_b.json'} <= set(s['sha256'])


def stores(speeds=False):
    """All arrays of the 288 discs. V is handed out only when the seal fits."""
    d = np.load(os.path.join(EXT, 'rgo1_rings.npz'), allow_pickle=True)
    c = np.load(os.path.join(EXT, 'ltg1_curves.npz'))
    fb = np.load(os.path.join(EXT, 'dsp1_layout.npz'))['fb']
    ms, mg, inc = d['ms'], d['mg'], d['inc']
    mb = np.log10(10**ms + 10**mg)
    ok = (mb >= 9) & (inc >= 30) & (d['inter'] == 0) & np.isfinite(c['gr'])
    assert ok.sum() == 288
    new = -np.ones(443, int)
    new[ok] = np.arange(288)
    keep = ok[d['id']]
    o = np.lexsort((d['r'][keep], new[d['id'][keep]]))
    D = dict(id=new[d['id'][keep]][o])
    for k in ('r', 'eV', 'st', 'gs', 'sti', 'shc', 'sha'):
        D[k] = d[k][keep][o].astype(float)
    if speeds:
        if not seal_ok():
            raise SystemExit('SEAL.json is missing or does not fit the files: measured speeds stay shut')
        D['V'] = d['V'][keep][o].astype(float)
    for k in ('ms', 'mg', 'Rd', 'inc', 'ei', 'eD', 'src', 'new', 'beam', 'name', 'Rdi'):
        D[k] = d[k][ok]
    D['last'] = d['last'][ok].astype(float)
    for k in ('gr', 'd4', 'outer', 'inner'):
        D[k] = c[k][ok].astype(float)
    D['fb'] = fb[ok]
    D['n'] = 288
    # discs with a bulge share of nan (none expected) count as bulge
    return D


def usual_line():
    """Usual log(gas/stars) at an ordinary mass: robust cubic through 8,523 discs."""
    w = np.load(os.path.join(EXT, 'ltg1_widths.npz'))
    mb = np.log10(10**w['ms'] + 10**w['mg'])
    y = w['mg'] - w['ms']
    X = np.vander(mb - 10.3, 4)
    W = np.ones(len(y))
    for _ in range(30):
        b = np.linalg.lstsq(X * W[:, None]**.5, y * W**.5, rcond=None)[0]
        e = y - X @ b
        s = 1.4826 * np.median(abs(e))
        W = 1 / np.maximum(1, abs(e) / (1.5 * s))
    return b, s


UB, US = usual_line()


def usual(mb):
    return np.polyval(UB, np.clip(mb, 9.0, 11.4) - 10.3)


def link_line():
    """log10(birth rate per star mass, per year) at a colour: robust straight line, own scale of the rates."""
    w = np.load(os.path.join(EXT, 'ltg1_widths.npz'))
    q = np.isfinite(w['ls']) & np.isfinite(w['lm']) & (w['es'] < 0.4) & (w['gr'] > 0.2) & (w['gr'] < 0.85)
    y = (w['ls'] - w['lm'])[q]
    X = np.c_[np.ones(q.sum()), w['gr'][q] - 0.5]
    W = np.ones(len(y))
    for _ in range(50):
        b = np.linalg.lstsq(X * W[:, None]**.5, y * W**.5, rcond=None)[0]
        e = y - X @ b
        s = 1.4826 * np.median(abs(e))
        W = 1 / (1 + (e / (2.5 * s))**2)**2
    xg = (w['mg'] - w['ms'] - usual(np.log10(10**w['ms'] + 10**w['mg'])))[q]
    k = abs(e) < 4 * s
    more = np.linalg.lstsq(np.c_[X[k], xg[k]], y[k], rcond=None)[0]
    return b, s, int(q.sum()), float(np.median((w['ms'] - w['lm'])[q])), more


LB, LS, LN, LOFF, LMORE = link_line()


def rate(gr):
    return LB[0] + LB[1] * (np.clip(gr, 0.15, 1.0) - 0.5)


# ------------------------------------------------------------------ law and histories
def law(gn, a0):
    return gn / 2 + np.sqrt(gn**2 / 4 + a0 * gn)


def jump_shares(lss, ms, mg, T):
    """Gas and star birth jump once, T billion years ago. Rate steady before and after, gas in step with rate.
    Old ordinary mass = stars and gas that were there before the jump; nothing thrown out.
    lss: log rate per star mass per year on the star-mass scale of ms. Returns old share of stars and of gas."""
    p = 10**(lss + 9) * (1 - RET)                 # net new stars per star mass per billion years
    newst = np.minimum(p * T, 0.97)
    before = (1 - newst) / (TSTART - T)           # net rate before the jump
    back = before / p                             # rate then over rate now = gas then over gas now
    fg = np.minimum(1, back)
    gs = 10**(mg - ms)
    late_st = np.maximum(0, newst - np.maximum(0, back - 1) * gs)   # new stars not covered by gas already there
    return 1 - late_st, fg


def smooth_shares(lss, ms, mg, T, power=1.0):
    """Birth rate exp(t/tau) since TSTART, tau set by today's rate per star mass; gas in step with rate**power."""
    p = 10**(lss + 9) * (1 - RET)
    lo, hi = -60 * np.ones_like(p), 60 * np.ones_like(p)      # k = 1/tau times TSTART
    f = lambda k: np.where(abs(k) < 1e-6, 1.0, k / -np.expm1(-k)) / TSTART
    for _ in range(80):
        m = (lo + hi) / 2
        up = f(m) < p
        lo, hi = np.where(up, m, lo), np.where(up, hi, m)
    k = np.clip((lo + hi) / 2, -60, 60) / TSTART
    k = np.where(abs(k) < 1e-6, 1e-6, k)
    fs = np.expm1(k * (TSTART - T)) / np.expm1(k * TSTART)
    back = np.exp(-k * T * power)
    newst = 1 - fs
    gs = 10**(mg - ms)
    return 1 - np.maximum(0, newst - np.maximum(0, back - 1) * gs), np.minimum(1, back)


def late_dv(st, gs, r, a0, fs, fg):
    gn = np.maximum((st + gs) / r, 1e-3)
    old = np.maximum((fs * st + fg * gs) / r, 1e-4)
    return 0.5 * np.log10((gn + law(old, a0) - old) / law(gn, a0))


# ------------------------------------------------------------------ halos
def moster(ms):
    lm = np.linspace(9.5, 15, 1200)
    y = lm + np.log10(2 * 0.0351 / ((10**(lm - 11.59))**-1.376 + (10**(lm - 11.59))**0.608))
    return np.interp(ms, y, lm)


def halo_v2(r, lmh, dc, rc=None):
    m = 10**lmh
    r2 = (m / (4 / 3 * np.pi * 200 * 136.))**(1 / 3)
    c = 10**(0.905 - 0.101 * (lmh - 12 + np.log10(0.7)) + dc)
    u = r / r2
    mu = lambda t: np.log1p(t) - t / (1 + t)
    v2 = 0.84 * G * m * mu(c * u) / mu(c) / r
    if rc is not None:
        v2 = v2 * np.tanh(r / rc)
    return v2


# ------------------------------------------------------------------ a world: what the listed values are taken to be
class World:
    def __init__(s, D, foot, name='main'):
        s.D, s.foot, s.a0, s.name = D, foot, A0[foot], name
        s.id, s.r = D['id'], D['r']
        s.ms, s.mg, s.gr = D['ms'].astype(float).copy(), D['mg'].astype(float).copy(), D['gr'].copy()
        s.st, s.gs = D['st'].copy(), D['gs'].copy()
        s.use = np.ones(D['n'], bool)
        s.sh = np.zeros(len(s.r))
        dms, dmg = 0.0, 0.0
        if name == 'field': s.sh = D['shc' if foot == 'can' else 'sha']
        if name == 'st+': dms = 0.15
        if name == 'st-': dms = -0.15
        if name == 'gas+': dmg = 0.15
        if name == 'red+': dms = 0.3 * (s.gr - 0.5)
        if name == 'red-': dms = -0.3 * (s.gr - 0.5)
        if name == 'image':
            s.use = np.isfinite(D['Rdi'])
            s.st = np.where(np.isfinite(D['sti']), D['sti'], D['st'])
        dms = dms * np.ones(D['n']); dmg = dmg * np.ones(D['n'])
        s.ms += dms; s.mg += dmg
        s.st = s.st * 10**dms[s.id]; s.gs = s.gs * 10**dmg[s.id]
        s.Rd, s.inc, s.src = D['Rd'], D['inc'], D['src'].astype(int)
        s.ei, s.eD = D['ei'], 0.4343 * D['eD']
        s.es = np.where(s.src == 0, 0.10, 0.15)
        s.esz = np.where(s.src == 0, 0.04, 0.08)
        n = D['n']
        s.first = np.searchsorted(s.id, np.arange(n))
        s.end = np.searchsorted(s.id, np.arange(n), side='right') - 1
        # slope of (star pull times r) for a wrong disc length
        s.sl = np.zeros(len(s.r))
        for i in range(n):
            a = slice(s.first[i], s.end[i] + 1)
            s.sl[a] = np.gradient(np.log(np.maximum(s.st[a] * s.r[a], 1e-9)), np.log(s.r[a]))
        s.sl = np.clip(s.sl, -0.5, 3)
        ins = (s.r >= s.Rd[s.id]) & (s.r <= 0.5 * D['last'][s.id])
        s.ins, s.nin = ins, np.bincount(s.id[ins], minlength=n)
        s.has = s.nin > 0
        mb = np.log10(10**s.ms + 10**s.mg)
        s.samples = {
            'all': np.ones(n, bool), 'lastout': np.ones(n, bool),
            'rd2': D['last'] >= 2 * s.Rd, 'mb95': mb >= 9.5,
            'tilt': (s.inc >= 45) & (s.inc <= 75), 'nobulge': ~(D['fb'] > 0.1)}
        lv = np.log10(np.sqrt(law(np.maximum((s.st + s.gs) / s.r, 1e-3), s.a0) * s.r))
        s.enr = np.clip(np.maximum(0.014, 0.4343 * D['eV'] / 10**lv), 0, 0.1)
        s._errors(lv)
        s.tz = (s.inc - s.inc.mean()) / s.inc.std()
        s.gains(1.0)

    def _errors(s, lv):
        def f(dms, dmg, dd):
            gn = np.maximum((s.st * 10**(dms - dd) + s.gs * 10**(dmg - dd)) / (s.r * 10**dd), 1e-3)
            return 0.5 * np.log10(law(gn, s.a0) * s.r * 10**dd)
        h = 0.05
        gs_, gg, gd = (f(h, 0, 0) - lv) / h, (f(0, h, 0) - lv) / h, (f(2 * h, 2 * h, h) - lv) / h
        i = s.id
        t = np.radians(s.ei) / np.tan(np.radians(np.minimum(s.inc, 88)))
        fix = (0.4343 * t)**2 + 0.045**2
        v = (gs_ * s.es[i])**2 + (gg * 0.05)**2 + (gd * s.eD[i])**2 + fix[i] + (0.03 * s.r / s.D['last'][i])**2
        s.sig_e = np.sqrt(v + s.enr**2)[s.end]
        s.sig_p = np.sqrt(v + s.enr**2)[np.maximum(s.end - 1, s.first)]
        s.sig_i = np.sqrt(np.bincount(i[s.ins], v[s.ins] + s.enr[s.ins]**2 / s.nin[i[s.ins]], minlength=s.D['n'])
                          / np.maximum(s.nin, 1))
        s.sig_i[~s.has] = 1.0

    def gains(s, rough):
        """Truth behind the listed (star mass, gas mass, colour): normal population per survey, errors taken off."""
        z = np.c_[s.ms, s.mg, s.gr - 0.03 * s.tz]
        m = np.array([z[s.src == k].mean(0) for k in range(3)])[s.src]
        C = np.cov((z - m).T)
        n = len(z)
        H = np.zeros((n, 3, 4))                          # errors: distance, stars, gas, colour
        H[:, 0, 0] = H[:, 1, 0] = 2 * s.eD
        H[:, 0, 1] = s.es * rough
        H[:, 1, 2] = 0.05
        H[:, 2, 3] = 0.03
        S = H @ H.transpose(0, 2, 1)
        P = C - S.mean(0)
        w, v = np.linalg.eigh(P)
        P = (v * np.maximum(w, 1e-4)) @ v.T
        Q = np.linalg.inv(P[None] + S)
        s.pop = dict(z=z, m=m, L=np.linalg.cholesky(P), H=H, Kz=P[None] @ Q, Ke=H.transpose(0, 2, 1) @ Q)

    def usual_gr(s, ms):
        return np.polyval(np.polyfit(s.ms, s.gr, 1), ms)

    def truth(s, g):
        """One draw of the true discs behind the listed ones (Matheron's rule)."""
        p = s.pop
        n = len(s.ms)
        zt = p['m'] + g.standard_normal((n, 3)) @ p['L'].T
        e = g.standard_normal((n, 4))
        gap = p['z'] - zt - np.einsum('nij,nj->ni', p['H'], e)
        zt = zt + np.einsum('nij,nj->ni', p['Kz'], gap)
        e = e + np.einsum('nij,nj->ni', p['Ke'], gap)
        dd = -e[:, 0] * s.eD                             # true distance over listed, dex
        ms, mg, gr = zt.T
        i = s.id
        return dict(ms=ms, mg=mg, gr=gr, dd=dd, r=s.r * 10**dd[i], Rd=s.Rd * 10**dd,
                    st=s.st * 10**(ms - s.ms - dd)[i], gs=s.gs * 10**(mg - s.mg - dd)[i],
                    x=mg - ms - usual(np.log10(10**ms + 10**mg)))

    def speeds(s, t, cause, K, g):
        """True log speed at every ring under one cause."""
        i, a0 = s.id, s.a0
        st, extra = t['st'], 0.0
        base = cause
        if cause.startswith('lossred'):
            k = 0.3 if cause.endswith('+') else -0.3
            st = st * 10**(k * (t['gr'] - 0.5))[i]
            base = 'loss'
        if cause in ('lossrough', 'lossml'):
            base = 'loss'
        if cause == 'T2ml':
            base = 'T2m'
        gn = np.maximum((st + t['gs']) / t['r'], 1e-3)
        gg = law(gn, a0)
        if base == 'field':
            extra = s.D['shc' if s.foot == 'can' else 'sha'] - s.sh
        elif base == 'loss':
            extra = K['loss'] * t['x'][i] * (1 - gn / gg)
        elif base == 'lossflat':
            extra = K['lossflat'] * t['x'][i]
        elif base == 'kink':
            extra = -K['kink'] * np.maximum(0, np.log10(0.1 * a0 / gn))
        elif base in ('halo1', 'halo2', 'halored'):
            lmh = moster(t['ms']) + 0.15 * g.standard_normal(len(t['ms']))
            if base == 'halored':                        # redder discs of one star mass sit in heavier halos
                lmh = lmh + 1.5 * (t['gr'] - s.usual_gr(t['ms']))
            dc = 0.11 * g.standard_normal(len(t['ms']))
            rc = (2.94 * t['Rd'])[i] if base == 'halo2' else None
            v2 = np.maximum(st + t['gs'], 0) + halo_v2(t['r'], lmh[i], dc[i], rc)
            return 0.5 * np.log10(np.maximum(v2, 1.0))
        elif base in LAST or base in ('T2m', 'T2loose'):
            T, off = LAST[base] if base in LAST else (2, K['t2m'])
            lss = rate(t['gr']) + 0.17 * g.standard_normal(len(t['ms'])) + off
            if base == 'T2loose':                        # flatter link, and gas that jumps 0.2 dex more or less than the rate
                lss = lss + 0.5 * (t['gr'] - 0.5)
            fs, fg = jump_shares(lss, t['ms'], t['mg'], T)
            if base == 'T2loose':
                fg = np.minimum(1, fg * 10**(0.2 * g.standard_normal(len(fg))))
            extra = late_dv(st, t['gs'], t['r'], a0, fs[i], fg[i])
        elif base == 'notrace':
            extra = late_dv(st, t['gs'], t['r'], a0, 1.0, 0.12)
        return 0.5 * np.log10(gg * t['r']) + s.sh + extra

    def listing(s, t, lv, g, rough=1.0, mlcol=0.0):
        """What a survey would list: new errors on every value and on the speeds."""
        n, i = len(s.ms), s.id
        N = lambda k=n: g.standard_normal(k)
        d = s.eD * N()
        ec = 0.03 * N() + 0.03 * s.tz
        es = s.es * rough * N() + mlcol * ec
        eg = 0.05 * N()
        ez = s.esz * N()
        inc = s.inc + s.ei * N()
        inc = np.where(inc > 90, 180 - inc, inc)
        inc = np.maximum(inc, 20)
        tilt = np.log10(np.sin(np.radians(s.inc)) / np.sin(np.radians(inc)))
        rl = s.r / s.D['last'][i]
        lvo = lv + (tilt + 0.045 * N())[i] + 0.03 * N()[i] * rl + s.enr * N(len(i))
        return dict(ms=t['ms'] + es + 2 * d, mg=t['mg'] + eg + 2 * d, gr=t['gr'] + ec, r=t['r'] * 10**d[i],
                    st=t['st'] * 10**((es + d)[i] - ez[i] * s.sl), gs=t['gs'] * 10**(eg + d)[i], lv=lvo)

    def listed(s, lv):
        return dict(ms=s.ms, mg=s.mg, gr=s.gr, r=s.r, st=s.st, gs=s.gs, lv=lv)

    # ---------------------------------------------------------------- measure
    def misses(s, L):
        gn = np.maximum((L['st'] + L['gs']) / L['r'], 1e-3)
        m = L['lv'] - 0.5 * np.log10(law(gn, s.a0) * L['r']) - s.sh
        n = len(s.ms)
        inside = np.bincount(s.id[s.ins], m[s.ins], minlength=n) / np.maximum(s.nin, 1)
        mb = np.log10(10**L['ms'] + 10**L['mg'])
        # forecast of full late gas (T = 2) from the listed values, for the second number
        fs, fg = jump_shares(rate(L['gr']), L['ms'], L['mg'], 2)
        f = late_dv(L['st'], L['gs'], L['r'], s.a0, fs[s.id], fg[s.id])
        fi = np.bincount(s.id[s.ins], f[s.ins], minlength=n) / np.maximum(s.nin, 1)
        return dict(e=m[s.end], p=m[np.maximum(s.end - 1, s.first)], i=inside, mb=mb,
                    x=L['mg'] - L['ms'] - usual(mb), gr=L['gr'], fe=f[s.end], fi=fi)

    def slopes(s, M, sample='all', clock=None, pick=None, w=None):
        """Four slopes: gas share and colour at the edge, the same inside; and the second number (raw)."""
        q = s.use & s.samples[sample]
        if pick is not None: q = q & pick
        c = M['gr'] if clock is None else clock
        q = q & np.isfinite(c)
        lev = np.eye(3)[s.src]
        lev = lev[:, lev[q].sum(0) >= 4]
        q = q & (lev.sum(1) > 0)
        X = np.c_[lev, M['mb'] - 10, (M['mb'] - 10)**2, M['x'], c - 0.5]
        ye, se = (M['p'], s.sig_p) if sample == 'lastout' else (M['e'], s.sig_e)
        qi = q & s.has
        W = np.ones(len(q)) if w is None else w
        be = wls(X[q], ye[q], se[q], W[q])
        bi = wls(X[qi], M['i'][qi], s.sig_i[qi], W[qi])
        # second number: forecast in place of colour, one strength for edge and inside
        k = X.shape[1] - 1
        Xe, Xi = X[q][:, :k], X[qi][:, :k]
        XX = np.block([[Xe, np.zeros((len(Xe), k)), M['fe'][q][:, None]],
                       [np.zeros((len(Xi), k)), Xi, M['fi'][qi][:, None]]])
        b2 = wls(XX, np.r_[ye[q], M['i'][qi]], np.r_[se[q], s.sig_i[qi]], np.r_[W[q], W[qi]])
        return np.array([be[-2], be[-1], bi[-2], bi[-1], b2[-1]])

    def gas_only(s, M, w=None):
        q = s.use
        X = np.c_[np.eye(3)[s.src], M['mb'] - 10, (M['mb'] - 10)**2, M['x']]
        X = X[:, (abs(X[q]).sum(0) > 0)]
        qi = q & s.has
        W = np.ones(len(q)) if w is None else w
        return np.array([wls(X[q], M['e'][q], s.sig_e[q], W[q])[-1],
                         wls(X[qi], M['i'][qi], s.sig_i[qi], W[qi])[-1]])


def wls(X, y, sig, w=None, k=2.0, it=8):
    """Weighted least squares; discs beyond k own errors are held back (Huber)."""
    w0 = (1 if w is None else w) / sig**2
    h = np.ones(len(y))
    for _ in range(it):
        ww = w0 * h
        A = X.T @ (X * ww[:, None])
        b = np.linalg.solve(A + 1e-10 * np.trace(A) * np.eye(len(A)), X.T @ (y * ww))
        z = abs(y - X @ b) / sig
        h = 1 / np.maximum(1, z / k)
    return b


# ------------------------------------------------------------------ part 1
def paper(out):
    D = stores()
    say = out.append
    say('PART 1, pen and paper. No measured speed is loaded.')
    say('usual gas share line (cubic in ordinary mass - 10.3): ' + ' '.join('%.3f' % b for b in UB) + ', scatter %.2f dex' % US)
    say('link: log(birth rate / star mass per year) = %.2f %+.2f (g - r - 0.5), scatter %.2f, %d discs; our star masses are %.2f dex heavier than the rates\' own'
        % (LB[0], LB[1], LS, LN, LOFF))
    say('at one colour the rate goes with gas share by %+.2f dex per dex' % LMORE[2])
    J = {}
    for foot in ('can', 'alt'):
        W = World(D, foot)
        i = W.id
        mb0 = np.log10(10**W.ms + 10**W.mg)
        rows = []
        say('')
        say('footing %s: gas and star birth jump once; slope on gas share of the forecast, edge / inside; old share of gas, gas-rich third / all' % foot)
        for lab, dm in (('rates\' own, 0.3 lighter', -0.3), ('as listed', 0.0), ('0.2 heavier', 0.2)):
            for T in (1, 2, 3):
                ms = W.ms + dm
                lss = rate(W.gr) - 0.3 - dm                       # rate itself is fixed, star mass moves
                fs, fg = jump_shares(lss, ms, W.mg, T)
                st = W.st * 10**dm
                f = late_dv(st, W.gs, W.r, W.a0, fs[i], fg[i])
                M = pack(W, f, ms)
                a = W.gas_only(M)
                full = W.slopes(M)
                rich = M['x'] > np.percentile(M['x'], 66.7)
                gg = 10**W.mg
                say('  %-25s T=%d  %+.3f / %+.3f   old gas %.2f / %.2f by mass, %.2f / %.2f disc by disc   beside colour: gas %+.3f colour %+.3f, inside %+.3f %+.3f' % (
                    lab, T, a[0], a[1], (fg * gg)[rich].sum() / gg[rich].sum(), (fg * gg).sum() / gg.sum(), fg[rich].mean(), fg.mean(), *full[:4]))
                rows.append((lab, T, a.tolist(), full[:4].tolist()))
        say('  all gas late alike, no trace in stars (12 per cent old): edge %+.3f' % W.gas_only(pack(W, late_dv(W.st, W.gs, W.r, W.a0, 1.0, 0.12), W.ms))[0])
        # what if rates also go with gas share at one colour
        lss = rate(W.gr) + LMORE[2] * pack(W, 0 * W.r, W.ms)['x']
        fs, fg = jump_shares(lss, W.ms, W.mg, 2)
        say('  rates\' own rate per star mass on our star masses, T=2: edge %+.3f; with the rate also going with gas share: %+.3f' % (
            W.gas_only(pack(W, late_dv(W.st, W.gs, W.r, W.a0, *[u[i] for u in jump_shares(rate(W.gr), W.ms, W.mg, 2)]), W.ms))[0],
            W.gas_only(pack(W, late_dv(W.st, W.gs, W.r, W.a0, fs[i], fg[i]), W.ms))[0]))
        say('  smooth histories (rate rises or falls by one e-fold time, gas in step with rate); slope at the edge for T = 1, 2, 3, 4, 6, 9')
        for lab, dm in (('rates\' own, 0.3 lighter', -0.3), ('as listed', 0.0), ('0.2 heavier', 0.2)):
            for pw in (1.0, 0.7):
                v = []
                for T in (1, 2, 3, 4, 6, 9):
                    fs, fg = smooth_shares(rate(W.gr) - 0.3 - dm, W.ms + dm, W.mg, T, pw)
                    v.append(W.gas_only(pack(W, late_dv(W.st * 10**dm, W.gs, W.r, W.a0, fs[i], fg[i]), W.ms + dm))[0])
                say('  %-25s gas ~ rate^%.1f  ' % (lab, pw) + ' '.join('%+.3f' % u for u in v))
                rows.append(('smooth ' + lab, pw, v))
        J[foot] = rows
    return J


def pack(W, f, ms):
    """A noise-free 'miss' f as if measured, for discs with star masses ms."""
    n = len(ms)
    mb = np.log10(10**ms + 10**W.mg)
    ins = np.bincount(W.id[W.ins], f[W.ins], minlength=n) / np.maximum(W.nin, 1)
    return dict(e=f[W.end], p=f[np.maximum(W.end - 1, W.first)], i=ins, mb=mb, x=W.mg - ms - usual(mb), gr=W.gr,
                fe=np.random.default_rng(0).standard_normal(n), fi=np.random.default_rng(1).standard_normal(n))


# ------------------------------------------------------------------ made-up skies
def skypath(foot, world):
    return os.path.join(EXT, 'ltg1b_skies_%s_%s.npz' % (foot, world.replace('+', 'p').replace('-', 'm')))


def one_sky(W, cause, K, g):
    t = W.truth(g)
    lv = W.speeds(t, cause, K, g)
    return W.misses(W.listing(t, lv, g, 1.4 if cause == 'lossrough' else 1.0,
                              1.3 if cause in ('T2ml', 'lossml') else 0.0))


def calibrate(D, foot, n=60):
    """Strength of the gas-share loss and of the kinked curve so that gas share alone reads WANT at the edge."""
    W = World(D, foot)
    K = dict(loss=0.0, lossflat=0.0, kink=0.0, t2m=0.0)
    def edge(K, cause):
        return np.mean([W.gas_only(one_sky(W, cause, K, np.random.default_rng([7, k])))[0] for k in range(n)])
    b = edge(K, 'law')
    a = edge(dict(loss=-0.08, kink=0), 'loss')
    K['lossflat'] = float(-0.06 * (WANT - b) / (edge(dict(lossflat=-0.06), 'lossflat') - b))
    kk = edge(dict(loss=0, kink=0.15), 'kink')
    K['loss'] = float(-0.08 * (WANT - b) / (a - b))
    K['kink'] = float(np.clip(0.15 * (WANT - b) / (kk - b), 0, 0.3))
    off = np.array([0.0, -0.1, -0.2, -0.3])
    e2 = [edge(dict(t2m=o), 'T2m') for o in off]
    K['t2m'] = float(np.interp(WANT, e2, off))
    return K, dict(T2_at_offsets=[float(u) for u in e2], T1=float(edge(K, 'T1')), T3=float(edge(K, 'T3')), T4l=float(edge(K, 'T4l')),
                   notrace=float(edge(K, 'notrace')), halo1=float(edge(K, 'halo1')), halo2=float(edge(K, 'halo2')), law=float(b), kink_at_strength=float(b + (kk - b) * K['kink'] / 0.15))


def plan(foot, world, n):
    D = stores()
    K = json.load(open(os.path.join(EXT, 'ltg1b_cal.json')))[foot]['K']
    W = World(D, foot, world)
    names = NOAGE + LATE + SHOWN
    samples = SAMPLES if world == 'main' else ['all']
    S = np.zeros((len(names), n, len(samples), 5))
    GO = np.zeros((len(names), n, 2))
    for a, c in enumerate(names):
        W.gains(1.4 if c == 'lossrough' else 1.0)
        for k in range(n):
            g = np.random.default_rng([20261224, {'can': 1, 'alt': 2}[foot], WORLDS.index(world), a, k])
            M = one_sky(W, c, K, g)
            GO[a, k] = W.gas_only(M)
            for b, q in enumerate(samples):
                S[a, k, b] = W.slopes(M, q)
    np.savez(skypath(foot, world), S=S, GO=GO, names=names, samples=samples)


# ------------------------------------------------------------------ the number A and its lines
def weights(S, names, cols):
    """w.(s - s0): 0 for a gas-share loss without age, 1 for a jump at T = 2 that makes just the wanted trend (T2m).
    Least spread over noise plus the ways in which a world without age could differ."""
    X = S[..., cols]
    mu = {c: X[k].mean(0) for k, c in enumerate(names)}
    C = np.mean([np.cov(X[names.index(c)].T) for c in NOAGE + LATE], 0)
    N = [mu[c] - mu['loss'] for c in NOAGE if c not in ('loss', 'law')] + [0.5 * (mu['law'] - mu['loss'])]
    Q = C + sum(np.outer(v, v) for v in N) / 2
    d = mu['T2m'] - mu['loss']
    w = np.linalg.solve(Q, d)
    w /= w @ d
    return w, mu['loss']


COLS = {'A': [0, 1, 2, 3, 4], 'B': [0, 1, 2, 3]}


def numbers(s, P):
    """Main number A: four slopes and the forecast fit together. Second number B: the four slopes alone."""
    return np.array([(s[..., COLS[l]] - P[l]['s0']) @ np.array(P[l]['w']) for l in 'AB'])


def lines_for(S, names, real=None):
    names = list(names)
    P = {}
    for l in 'AB':
        w, s0 = weights(S, names, COLS[l])
        P[l] = dict(w=w.tolist(), s0=s0.tolist())
    V = numbers(S, P)
    for j, lab in enumerate('AB'):
        tab = {c: [float(V[j, k].mean()), float(V[j, k].std(ddof=1)), float(np.quantile(V[j, k], .05)), float(np.quantile(V[j, k], .95))]
               for k, c in enumerate(names)}
        P[lab].update(tab=tab, **draw_lines(tab))
        no, la = P[lab]['noage'], P[lab]['late']
        up, dn = max(no, la), min(no, la)
        P[lab]['right_late'] = {c: float((V[j, names.index(c)] >= up).mean()) for c in LATE}
        P[lab]['right_noage'] = {c: float((V[j, names.index(c)] < dn).mean()) for c in NOAGE}
        P[lab]['shown_high'] = {c: float((V[j, names.index(c)] >= up).mean()) for c in SHOWN}
        P[lab]['shown_low'] = {c: float((V[j, names.index(c)] < dn).mean()) for c in SHOWN}
        P[lab]['power'] = [float(np.mean(list(P[lab]['right_late'].values()))), float(np.mean(list(P[lab]['right_noage'].values())))]
        P[lab]['votes'] = bool(P[lab]['right_late']['T2m'] >= 0.75 and P[lab]['power'][1] >= 0.75)
    return P


def draw_lines(tab, err=0.0):
    """No-age line: 95 of 100 skies of every no-age cause lie below it. Late line: 95 of 100 of every late cause above it.
    When the real error is larger than the spread of the skies, the real error is used."""
    f = lambda c, sg: tab[c][0] + sg * 1.645 * max(tab[c][1], err)
    no = max(max(f(c, 1), tab[c][3]) if err <= tab[c][1] else f(c, 1) for c in NOAGE)
    la = min(min(f(c, -1), tab[c][2]) if err <= tab[c][1] else f(c, -1) for c in LATE)
    return dict(noage=float(no), late=float(la))


def word(a, no, la):
    return 'LATE GAS SHOWS' if a >= max(no, la) else 'NO LATE GAS SEEN' if a < min(no, la) else 'CANNOT TELL'


def lines(out):
    say = out.append
    P = {}
    for foot in ('can', 'alt'):
        P[foot] = {}
        for world in WORLDS:
            z = np.load(skypath(foot, world))
            for b, q in enumerate(z['samples']):
                key = world if q == 'all' else str(q)
                P[foot][key] = lines_for(z['S'][:, :, b], z['names'])
        z = np.load(skypath(foot, 'main'))
        n = list(z['names'])
        say('')
        say('footing %s, %d made-up skies per cause. Mean slopes: gas alone (edge, inside); beside each other: gas, colour (edge), gas, colour (inside), forecast fit; A mean, spread; B mean, spread' % (foot, z['S'].shape[1]))
        m = P[foot]['main']
        for k, c in enumerate(n):
            say('  %-10s %+.3f %+.3f | %+.3f %+.3f | %+.3f %+.3f | %+.2f | A %+.2f %.2f | B %+.2f %.2f' % (
                c, *z['GO'][k].mean(0), *z['S'][k, :, 0].mean(0), *m['A']['tab'][c][:2], *m['B']['tab'][c][:2]))
        say('  spread of one sky (law): ' + ' '.join('%.3f' % u for u in z['S'][0, :, 0, :4].std(0)))
        for l in 'AB':
            say('  weights of %s: ' % l + ' '.join('%+.2f' % u for u in m[l]['w']) + '; values at 0: ' + ' '.join('%+.3f' % u for u in m[l]['s0']))
            say('  %s, skies read right: ' % l + ', '.join('%s %.2f' % u for u in list(m[l]['right_late'].items()) + list(m[l]['right_noage'].items())))
            say('  %s, shown only, share read LATE / NO LATE: ' % l + ', '.join('%s %.2f / %.2f' % (c, m[l]['shown_high'][c], m[l]['shown_low'][c]) for c in SHOWN))
        say('  row        A: no-age line, late line; right word late (T2m, mean) / no age (mean, worst); votes | B: the same')
        for key, p in P[foot].items():
            t = '  %-9s' % key
            for lab in 'AB':
                u = p[lab]
                t += ' %.2f %.2f ; %.2f %.2f / %.2f %.2f %s |' % (u['noage'], u['late'], u['right_late']['T2m'], u['power'][0], u['power'][1],
                                                               min(u['right_noage'].values()), 'votes' if u['votes'] else 'shown')
            say(t)
    json.dump(P, open(LINES, 'w'), indent=0)
    return P


def seal():
    fs = ['RULES_B.md', 'ltg1b.py', 'lines_b.json']
    json.dump(dict(time=datetime.datetime.now().astimezone().isoformat(timespec='seconds'),
                   note='sealed before any measured speed was set beside colour by this program',
                   sha256={f: sha(os.path.join(HERE, f)) for f in fs}), open(os.path.join(HERE, 'SEAL.json'), 'w'), indent=1)


# ------------------------------------------------------------------ the real discs
def boot_w(n, src, g):
    return np.bincount(g.integers(0, n, n), minlength=n).astype(float)


def read_row(W, M, P, sample='all', nb=400, clock=None, pick=None, seed=5):
    s = W.slopes(M, sample, clock, pick)
    g = np.random.default_rng(seed)
    B = np.array([W.slopes(M, sample, clock, pick, boot_w(len(W.ms), W.src, g)) for _ in range(nb)])
    v, e = numbers(s, P), numbers(B, P)
    r = dict(slopes=s[:4].tolist(), err=B[:, :4].std(0, ddof=1).tolist(), fit=[float(s[4]), float(B[:, 4].std(ddof=1))])
    for j, lab in enumerate('AB'):
        er = float(e[j].std(ddof=1))
        L = draw_lines(P[lab]['tab'], er)
        r[lab] = dict(value=float(v[j]), err=er, **L, word=word(v[j], L['noage'], L['late']), votes=P[lab]['votes'])
    return r


def read(out):
    D = stores(speeds=True)
    P = json.load(open(LINES))
    say = out.append
    R = {}
    for foot in ('can', 'alt'):
        R[foot] = {}
        say('')
        say('REAL DISCS, footing %s' % foot)
        for world in WORLDS:
            W = World(D, foot, world)
            M = W.misses(W.listed(np.log10(D['V'])))
            if world == 'main':
                g = np.random.default_rng(3)
                a = W.gas_only(M)
                b = np.array([W.gas_only(M, boot_w(288, W.src, g)) for _ in range(400)]).std(0, ddof=1)
                R[foot]['gas_only'] = [a.tolist(), b.tolist()]
                R[foot]['trend'] = bool(a[0] < -2 * b[0])
                say('  gas share alone: edge %+.3f +- %.3f, inside %+.3f +- %.3f%s' % (a[0], b[0], a[1], b[1], '' if a[0] < -2 * b[0] else '  NO TREND TO EXPLAIN'))
                say('  row        slopes: gas, colour at the edge; gas, colour inside | A, error, lines (no-age, late), word | B the same')
            for q in (SAMPLES if world == 'main' else ['all']):
                key = world if q == 'all' else q
                r = read_row(W, M, P[foot][key], q)
                R[foot][key] = r
                say('  %-9s ' % key + ' '.join('%+.3f+-%.3f' % u for u in zip(r['slopes'], r['err'])) + ' | fit %+.2f+-%.2f | ' % tuple(r['fit']) + ' | '.join(
                    '%s %+.2f +- %.2f (%.2f, %.2f) %s%s' % (l, r[l]['value'], r[l]['err'], r[l]['noage'], r[l]['late'], r[l]['word'], '' if r[l]['votes'] else ' (no vote)') for l in 'AB'))
        w0 = R[foot]['main']['A']['word']
        bad = [k for k, r in R[foot].items() if isinstance(r, dict) and k != 'main' and r['A']['votes'] and r['A']['word'] not in (w0, 'CANNOT TELL')]
        R[foot]['word'], R[foot]['fragile'] = w0, bad
        say('  WORD %s: %s%s' % (foot, w0, ', FRAGILE (' + ', '.join(bad) + ')' if bad else ', no voting row gives another word'))
    return R


def main():
    mode = sys.argv[1]
    outp, jsp = os.path.join(HERE, 'ltg1b.out'), os.path.join(HERE, 'ltg1b.json')
    if mode == 'plan':
        return plan(sys.argv[2], sys.argv[3], int(sys.argv[4]))
    if mode == 'cal':
        K = {f: dict(zip(('K', 'check'), calibrate(stores(), f))) for f in ('can', 'alt')}
        json.dump(K, open(os.path.join(EXT, 'ltg1b_cal.json'), 'w'), indent=1)
        return print(json.dumps(K, indent=1))
    if mode == 'seal':
        return seal()
    out = []
    J = {'paper': paper, 'lines': lines, 'read': read}[mode](out)
    print('\n'.join(out))
    A = json.load(open(jsp)) if os.path.exists(jsp) else {}
    A[mode] = J if mode != 'lines' else 'see lines_b.json'
    A['text_' + mode] = out
    json.dump(A, open(jsp, 'w'), indent=0)
    with open(outp, 'w') as f:
        f.write('LTG1, second program\n\n' + '\n\n'.join('\n'.join(A['text_' + m]) for m in ('paper', 'lines', 'read') if 'text_' + m in A) +
                '\n\nInformation only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n')


if __name__ == '__main__':
    main()
