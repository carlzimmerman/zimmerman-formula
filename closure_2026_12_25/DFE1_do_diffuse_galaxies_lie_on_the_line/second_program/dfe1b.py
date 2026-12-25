#!/usr/bin/env python3
"""DFE1, second program, written blind to the first.
Do the listed gas-rich ultra-diffuse galaxies lie on the line that ordinary ALFALFA galaxies draw?

  table          raw tables -> _external_data/dfe1b_table.npz (no width printed)
  lines          widths the law asks for, as a function of (sin tilt x 10^offset) -> _external_data/dfe1b_lines.npz
  skies A B FOOT made-up skies number A to B-1 (no real width used)
  read FOOT ROW,ROW,...   the reading (needs SEAL.json)
  words          puts the readings together -> dfe1b.json

Method. For every galaxy the law gives a line width W(s), s = sin(tilt) x 10^offset. The axis ratio seen gives
a spread of tilts. So each galaxy has a forecast spread of widths, cut off at the width where its line would be
lost in the noise. u = place of the width seen inside that spread (0 to 1). If the offset is right, u is even.
The offset (level, or level and slopes) is the one that makes sum of weight x (u - 1/2) x (1, gas share, mass,
spread of stars) zero: a rank fit, not a likelihood of the widths. The free things (thickness, shape error, lean
to round or flat, share of gas discs with a tilt of their own, spread of speeds, gas's own motion) are walked over
by a Markov chain that asks only two things: the axis ratios seen are reproduced, and u is even in five bins for
flat and for round galaxies.
"""
import sys, os, json, re, hashlib, time
import numpy as np
from scipy.special import ndtr, j0, j1
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
EXT = os.path.join(ROOT, '_external_data')
G = 4.30091e-6            # kpc km2/s2/Msun
KPC = 3.0856776e16        # km
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}   # m/s2
A0K = {k: v * 1e-3 * KPC for k, v in A0.items()}     # km2/s2/kpc
CC = 299792.458
SGRID = np.arange(0, 2.0001, 0.05)
SIGS = (6., 8., 11.)

# ------------------------------------------------------------------ table
def vizier(fn):
    L = [l.rstrip('\n') for l in open(fn) if not l.startswith('#') and l.strip()]
    h = L[0].split('\t'); rows = [[x.strip() for x in l.split('\t')] for l in L[3:]]
    return {k: [r[i] for r in rows] for i, k in enumerate(h)}
def num(a): return np.array([float(x) if x != '' else np.nan for x in a])
def xyz(r, d):
    r, d = np.radians(r), np.radians(d)
    return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
STAR = (1.082, 1.159)     # logM*(Durbala, Taylor) = -0.4 M_r + 1.082 + 1.159 (g-r), fitted on 6,715 small galaxies, scatter 0.10

def table(tag=''):
    """tag '_f2': also the others whose SDSS picture Durbala et al. flag as poor (no Taylor star mass); theirs is the McGaugh mass less 0.28, the middle offset of the others. For the attack only."""
    from scipy.spatial import cKDTree
    R = os.path.join(ROOT, 'real_research/data/')
    A = vizier(R + 'alfalfa_a100_haynes2018.tsv'); T1 = vizier(R + 'alfalfa_sdss_durbala2020_t1.tsv')
    T2 = vizier(R + 'alfalfa_sdss_durbala2020_t2.tsv'); H = vizier(R + 'alfalfa_huds_leisman2017.tsv')
    ag = np.array([int(x) for x in A['AGC']])
    def pull(T, k):
        c = num(T[k]); ix = {int(a): i for i, a in enumerate(T['AGC'])}
        return np.array([c[ix[a]] if a in ix else np.nan for a in ag])
    ra, de, ba, eba, fl = [pull(T1, k) for k in ('RAJ2000', 'DEJ2000', 'b/a', 'e_b/a', 'Flag')]
    msT, msM = pull(T2, 'logMsT'), pull(T2, 'logMsM')
    v, D, sn, mh, code = [num(A[k]) for k in ('Vhel', 'Dist', 'SNR', 'logMHI', 'HI')]
    W50, eW, W20 = [num(A[k]) for k in ('W50', 'e_W50', 'W20')]
    hi = {int(a): i for i, a in enumerate(H['AGC'])}; hud = np.array([a in hi for a in ag])
    gM, gr = num(H['gMAG']), num(H['g-r'])
    raw = json.load(open(os.path.join(ROOT, 'closure_2026_12_09/RAW10_g10c_raw_hi/raw10_meas.json')))
    n = len(ag); ms = msT.copy(); q2 = np.full(n, np.nan); kpc = q2.copy(); mu = q2.copy()
    for i in np.where(hud)[0]:
        k = hi[ag[i]]; DM = 5 * np.log10(D[i] * 1e5)
        ms[i] = -0.4 * (gM[k] - gr[k]) + STAR[0] + STAR[1] * np.clip(gr[k], .1, .7)
        r = raw.get('AGC_%d' % ag[i])
        if r and r['img']['ok'] and r['img']['fr'] > 0 and r['img']['fg'] > 0:
            e = r['ebv']; rm = 22.5 - 2.5 * np.log10(r['img']['fr']) - 2.165 * e; g = 22.5 - 2.5 * np.log10(r['img']['fg']) - 3.214 * e
            ms[i] = -0.4 * (rm - DM) + STAR[0] + STAR[1] * np.clip(g - rm, .1, .7)
            ah = r['img']['ah_px'] * r['img']['pix']; q2[i] = r['img']['q']
            kpc[i] = ah * D[i] * 1e3 / 206265; mu[i] = rm + 2.5 * np.log10(2 * np.pi * ah**2)
    S = np.genfromtxt(os.path.join(EXT, 'dtf1_desi_tf/sga.csv'), delimiter=',', names=True, invalid_raise=False,
                      usecols=['ra', 'dec', 'ba', 'r_sma50', 'r_mag_sb26', 'z_leda', 'ebv'])
    ok = np.isfinite(ra); X = np.full((n, 3), 9.); X[ok] = xyz(ra[ok], de[ok]); XS = xyz(S['ra'], S['dec'])
    d, k = cKDTree(XS).query(X); at = ok & (d < np.radians(10 / 3600.)) & (S['r_sma50'][k] > 0) & (S['r_mag_sb26'][k] > 0)
    use = at & ~hud
    ah = S['r_sma50'][k]; rm = S['r_mag_sb26'][k] - 2.165 * S['ebv'][k]
    q2[use] = S['ba'][k][use]; kpc[use] = (ah * D * 1e3 / 206265)[use]; mu[use] = (rm + 2.5 * np.log10(2 * np.pi * np.maximum(ah, 1e-3)**2))[use]
    # Zhou et al.
    Z = []; zid = set()
    for l in open(os.path.join(ROOT, 'closure_2026_12_18/ZUD1_zhou_udg_independent_sample/raw/iop/apjae99dct2_mrt.txt')):
        m = re.match(r'SMDG(\d\d)(\d\d)(\d\d)(\d)([+-])(\d\d)(\d\d)(\d\d)\s+(\S+)\s+(\d+)', l)
        if m:
            a = m.groups(); zid.add(int(a[9]))
            Z.append((15 * (int(a[0]) + int(a[1]) / 60 + (int(a[2]) + int(a[3]) / 10) / 3600), (1 if a[4] == '+' else -1) * (int(a[5]) + int(a[6]) / 60 + int(a[7]) / 3600)))
    Z = np.array(Z); ida = np.where(ok)[0]; TA = cKDTree(X[ok]); zh = np.isin(ag, list(zid))
    for h in TA.query_ball_point(xyz(Z[:, 0], Z[:, 1]), np.radians(30 / 3600.)): zh[ida[h]] = True
    if tag == '_f2': w = ~hud & ~np.isfinite(ms) & np.isfinite(msM); ms[w] = msM[w] - .28
    mg = 1.33 * 10**mh; mb = np.log10(10**ms + mg)
    base = ok & (code == 1) & (D >= 25) & (D <= 130) & (sn >= 6.5) & (mb >= 8.7) & (mb <= 9.6) & np.isfinite(ba) & (hud | ~zh)
    zs = S['z_leda'] > 0; ids = np.where(zs)[0]; TS = cKDTree(XS[zs]); cz = CC * S['z_leda']
    alone = np.ones(n, bool)
    for i in np.where(base)[0]:
        rr = 0.35 / D[i]
        if any(ida[h] != i and abs(v[ida[h]] - v[i]) < 500 for h in TA.query_ball_point(X[i], rr)): alone[i] = False; continue
        if any(abs(cz[ids[h]] - v[i]) < 500 and np.linalg.norm(XS[ids[h]] - X[i]) > np.radians(15 / 3600.) for h in TS.query_ball_point(X[i], rr)): alone[i] = False
    s = base; z1 = 1 + v / CC
    gs = np.log10(mg / 10**ms)
    rel = s & ~hud & np.isfinite(kpc); c = np.polyfit(ms[rel], np.log10(kpc[rel]), 1)
    r = np.log10(kpc[rel]) - np.polyval(c, ms[rel]); w = abs(r) < 0.5; c = np.polyfit(ms[rel][w], np.log10(kpc[rel][w]), 1)
    size = np.where(np.isfinite(kpc), kpc, 10**(np.polyval(c, ms) - 0.1))
    out = dict(ag=ag[s], U=hud[s], alone=alone[s], ms=ms[s], mh=mh[s], mb=mb[s], gs=gs[s], msM=msM[s], D=D[s], sn=sn[s], q=ba[s], eq=np.minimum(eba[s], .3), flag=fl[s],
               q2=q2[s], kpc=kpc[s], size=size[s], mu=mu[s], W50=(W50 / z1)[s], eW=(eW / z1)[s], W20=(W20 / z1)[s])
    np.savez(os.path.join(EXT, 'dfe1b_table%s.npz' % tag), **out)
    t = out; U = t['U'] & t['alone']; O = ~t['U'] & t['alone']; OS = O & np.isfinite(t['mu'])
    print('listed U %d (with own image %d), others O %d, with atlas size OS %d, others with company %d' % (U.sum(), (U & np.isfinite(t['mu'])).sum(), O.sum(), OS.sum(), (~t['U']).sum()))
    print('size relation for those without a size: log R = %.3f + %.3f logM* less 0.1' % (c[1], c[0]))
    for nme, w in (('U', U), ('O', O), ('OS', OS)):
        print(nme, 'mean gas share %.3f mass %.3f' % (t['gs'][w].mean(), t['mb'][w].mean()), 'spread of stars %.2f' % np.nanmean(t['mu'][w]), 'axis ratio %.3f' % t['q'][w].mean())

# ------------------------------------------------------------------ the law's line
def unit_gas():
    """hydrogen disc in units of its size R_HI (1 Msun/pc2 there): S = A/(1+exp((r-c)/0.2)), A so that S(1)=1, c so that the mean inside obeys the size-mass relation."""
    r = np.linspace(0.0125, 3.0, 240); dr = r[1] - r[0]
    want = 1e9 / (np.pi * (10**(0.506 * 9 - 3.293) / 2 * 1e3)**2)
    def prof(c): return (1 + np.exp((1 - c) / .2)) / (1 + np.exp((r - c) / .2))
    f = lambda c: 2 * np.sum(prof(c) * r) * dr - want
    cs = np.linspace(.3, .95, 131); v = np.array([f(c) for c in cs]); j = np.where(v[:-1] * v[1:] <= 0)[0]
    c = cs[j[-1]] if len(j) else cs[np.argmin(abs(v))]
    return r, prof(c), c, want, v.min()
def hankel(S, k, R, h):
    dk = k[1] - k[0]
    return np.array([np.sum(k * S * j1(k * x) / (1 + k * h)) * dk for x in R]) * 2 * np.pi   # g/G for unit surface density
def lines(tag=''):
    t = np.load(os.path.join(EXT, 'dfe1b_table%s.npz' % tag)); n = len(t['ag'])
    r, P, c, want, vm = unit_gas(); dr = r[1] - r[0]
    print('hydrogen disc: core edge at %.3f of its size, its mass over the area inside its size %.2f, middle %.2f Msun/pc2' % (c, want, P[0]))
    k = np.arange(0.02, 160, .04); S = np.array([np.sum(P * j0(x * r) * r) * dr for x in k])
    Rg = np.linspace(0.03, 2.2, 56); gg = hankel(S, k, Rg, .04); mtot = 2 * np.pi * np.sum(P * r) * dr
    gg = gg / mtot                                  # per unit mass, unit size
    ks = np.arange(0.01, 200, .02); y = np.concatenate([np.linspace(.02, 6, 150), np.linspace(6.2, 60, 120)])
    gs_ = hankel(1 / (1 + ks**2)**1.5 / (2 * np.pi), ks, y, .2); far = y > 25; gs_[far] = 1 / y[far]**2 * (1 + 4.5 / y[far]**2)
    ring = np.interp(Rg, r, P) * Rg; ring /= ring.sum()
    slope = -Rg / .2 * (1 - 1 / (1 + np.exp((Rg - c) / .2)))   # d ln S / d ln R
    av = np.arange(0, 400.5, 1.); vv = np.arange(0, 420.5, 1.); ph = (np.arange(64) + .5) / 64 * np.pi
    K = {}
    for sg in SIGS:
        M = np.zeros((len(av), len(vv)))
        for p in ph: M += np.exp(-.5 * ((vv[None] - av[:, None] * np.cos(p)) / sg)**2)
        K[sg] = M / 64
    out = {}
    ms, mg, size = 10**t['ms'], 1.33 * 10**t['mh'], t['size']; RHI = 10**(.506 * t['mh'] - 3.293) / 2
    def curve(foot):
        R = Rg[None] * RHI[:, None]; Rd = size[:, None] / 1.678
        gn = G * (mg[:, None] / RHI[:, None]**2 * gg[None] + ms[:, None] / Rd**2 * np.interp(R / Rd, y, gs_)); gn = np.maximum(gn, 1e-3)
        g = gn * (.5 + np.sqrt(.25 + A0K[foot] / gn)); return R, np.sqrt(g * R)
    def width(pr, frac):
        """pr: lines x v; outermost v where the line falls to frac of its peak, times two"""
        lev = frac * pr.max(1, keepdims=True); up = pr >= lev; j = pr.shape[1] - 1 - np.argmax(up[:, ::-1], 1); i = np.arange(len(pr))
        a, b = pr[i, j], pr[i, np.minimum(j + 1, pr.shape[1] - 1)]
        return 2 * (vv[j] + (a - lev[:, 0]) / np.maximum(a - b, 1e-12))
    for foot in A0:
        R, V = curve(foot); out['Vout_' + foot] = np.array([np.interp(1., Rg, V[i]) for i in range(n)])
        for press in (1, 0):
            for sg in SIGS:
                Vr = np.sqrt(np.maximum(V**2 + press * sg**2 * slope[None], (.1 * V)**2))
                w5 = np.zeros((n, len(SGRID)), 'f4'); w2 = w5.copy()
                for i in range(n):
                    a = np.outer(SGRID, Vr[i]); j = np.minimum(a.astype(int), len(av) - 2); f = a - j
                    B = np.zeros((len(SGRID), len(av))); I = np.arange(len(SGRID))[:, None].repeat(len(Rg), 1)
                    np.add.at(B, (I, j), ring * (1 - f)); np.add.at(B, (I, j + 1), ring * f)
                    pr = B @ K[sg]; w5[i] = width(pr, .5); w2[i] = width(pr, .2)
                key = '%s_%d_%d_' % (foot, press, sg); out[key + '50'] = w5; out[key + '20'] = w2
        print(foot, 'done', flush=True)
    np.savez(os.path.join(EXT, 'dfe1b_lines%s.npz' % tag), **out)
    for foot in A0:
        W = out[foot + '_1_8_50'][:, 20]; w = t['alone']
        print(foot, 'edge-on width asked, middle: listed %.0f, others %.0f; over twice the speed at the hydrogen edge %.3f' % (np.median(W[w & t['U']]), np.median(W[w & ~t['U']]), np.median(W / 2 / out['Vout_' + foot])))

# ------------------------------------------------------------------ the rank fit
NC = 40; COS = (np.arange(NC) + .5) / NC; SIN = np.sqrt(1 - COS**2)
GH = np.array([-2.0201828705, -0.9585724646, 0., 0.9585724646, 2.0201828705]) * np.sqrt(2)
GW = np.array([0.0199532421, 0.3936193232, 0.9453087205, 0.3936193232, 0.0199532421]); GW = GW / GW.sum()
#        thickness, its spread, shape error, lean (+ round), share with own tilt, spread of speeds dex, gas motion
LO = np.array([.10, .03, .01, -3., 0., .02, 5.]); HI = np.array([.55, .15, .20, 3., .40, .25, 12.])
T0 = np.array([.25, .07, .06, 0., .08, .08, 8.]); STEP = np.array([.04, .02, .02, .5, .05, .025, .8])

class Group:
    def __init__(s, q, eq, W, eW, sn, tabs, X, qmax=1.0, cut=True):
        s.q, s.eq, s.W, s.eW, s.X, s.qmax = q, eq, W, np.maximum(eW, 2.), X, qmax
        s.Wm = W * (sn / 6.5)**2 if cut else np.full(len(W), 1e5)
        s.T = tabs; s.n = len(q); s.I = np.arange(s.n)[:, None]; s.hi = q > np.median(q)
    def tilt(s, th):
        q0 = np.clip(th[0] + th[1] * GH, .04, .9); qt = np.sqrt(q0[None]**2 + (1 - q0[None]**2) * COS[:, None]**2)     # c, j
        e = np.sqrt(s.eq**2 + th[2]**2)[:, None, None]; d = s.q[:, None, None]
        L = np.exp(-.5 * ((d - qt[None]) / e)**2) + np.exp(-.5 * ((2 - d - qt[None]) / e)**2)
        L = (L / e * GW).sum(2) / 2.5066
        pr = np.exp(th[3] * COS); pr /= pr.sum(); Pq = L * pr; tot = Pq.sum(1)
        ll = np.log(np.maximum(tot, 1e-12)).sum()
        if s.qmax < 1:
            f = (ndtr((s.qmax - qt[None]) / e) - ndtr(-qt[None] / e)) * GW; ll -= np.log((f.sum(2) * pr).sum(1)).sum()
        P = Pq / np.maximum(tot, 1e-300)[:, None]
        return (1 - th[4]) * P + th[4] / NC, ll
    def table(s, sg):
        a, b, c = SIGS; T = s.T
        if sg <= b: f = (sg - a) / (b - a); return T[a] * (1 - f) + T[b] * f
        f = (sg - b) / (c - b); return T[b] * (1 - f) + T[c] * f
    def place(s, d, P, T, sig):
        x = np.minimum(SIN[None] * 10**d[:, None] / .05, len(SGRID) - 1.001); j = x.astype(int); f = x - j
        a, b = T[s.I, j], T[s.I, j + 1]; w = a * (1 - f) + b * f; dw = (b - a) * x           # dW/dln s
        e = np.sqrt(s.eW[:, None]**2 + (sig * 2.302585 * dw)**2)
        up = (P * ndtr((s.W[:, None] - w) / e)).sum(1); dn = (P * ndtr((s.Wm[:, None] - w) / e)).sum(1)
        lw = np.log10(np.maximum(w, 5)); m = (P * lw).sum(1); sd = np.sqrt(np.maximum((P * lw**2).sum(1) - m**2, 0) + (s.eW / s.Wbar / 2.3026)**2 + sig**2 * .5)
        return np.clip(up / np.maximum(dn, 1e-9), 0, 1), sd
    def solve(s, th, b):
        P, ll = s.tilt(th); T = s.table(th[6]); s.Wbar = np.maximum(T[:, 16], 30.)
        wt = None
        for it in range(25):
            d = np.clip(s.X @ b, -1.2, .28); u, sd = s.place(d, P, T, th[5])
            if wt is None or it < 3: wt = 1 / np.maximum(sd, .05)
            u2, _ = s.place(d + .01, P, T, th[5]); g = (u2 - u) / .01
            F = s.X.T @ (wt * (u - .5)); J = (s.X * (wt * g)[:, None]).T @ s.X
            try: st = -np.linalg.solve(J - 1e-6 * np.eye(len(b)), F)
            except np.linalg.LinAlgError: st = np.zeros(len(b))
            big = np.max(abs(st)); st = st * min(1, .15 / max(big, 1e-9)); b = b + st
            if big < 5e-4: break
        good = big < 5e-3 and np.median(d) < .25 and np.median(d) > -1.1 and np.linalg.cond(J) < 1e8
        Ji = np.linalg.pinv(J); V = (s.X * (wt**2 * (u - .5)**2)[:, None]).T @ s.X
        chi = 0.
        for h in (s.hi, ~s.hi):
            c = np.histogram(u[h], np.linspace(0, 1, 6))[0]; e = h.sum() / 5; chi += ((c - e)**2 / e).sum()
        lp = -.5 * ((th[6] - 8) / 1.5)**2
        return b, Ji @ V @ Ji.T, (ll - .5 * chi + lp) if good else -np.inf, chi, u
    def run(s, seed, nstep=900, fix=None):
        rng = np.random.default_rng(seed); fix = fix or {}; th = T0.copy()
        for k, v in fix.items(): th[k] = v
        free = np.array([k not in fix for k in range(7)]); b = np.zeros(s.X.shape[1]); r = s.solve(th, b); keep = []; sc = 1.; acc = 0
        C = np.diag(STEP); hist = []
        for it in range(nstep):
            if it and it % 100 == 0 and it <= nstep // 3:
                a = acc / 100; sc *= np.clip(a / .28, .4, 2.); acc = 0
                if it >= 200:
                    c = np.cov(np.array(hist[-200:]).T) + np.diag((.05 * STEP)**2); C = np.linalg.cholesky(c); sc = min(max(sc, .3), 1.) if it > 200 else .9
            pr = th + sc * (C @ rng.standard_normal(7)) * free
            if np.all(((pr >= LO) & (pr <= HI)) | ~free):
                r2 = s.solve(pr, r[0])
                if np.isfinite(r2[2]) and np.log(rng.random()) < r2[2] - r[2]: th, r = pr, r2; acc += 1
            hist.append(th.copy())
            if it >= nstep // 3 and it % 3 == 0: keep.append((r[0], r[1], th, r[3]))
        B = np.array([k[0] for k in keep]); C = np.mean([k[1] for k in keep], 0) + np.atleast_2d(np.cov(B.T))
        TH = np.array([k[2] for k in keep]); return dict(b=B.mean(0), C=C, th=TH.mean(0), sth=TH.std(0), chi=float(np.mean([k[3] for k in keep])), n=s.n)

COMMON = .03
def word(U, eU, gap, e):
    if gap < -2.5 * e: return 'BELOW THE LINE'
    if abs(gap) < 2 * e and abs(gap) < .5 * abs(U) and U < -2 * eU: return 'ON THE LINE'
    return 'CANNOT TELL'
def lane(a, b):
    if a == 'ON THE LINE': return 'ONE LINE IN GAS SHARE'
    if a == 'CANNOT TELL': return 'CANNOT TELL'
    return {'ON THE LINE': 'NOT GAS SHARE BUT SPREAD OF STARS', 'BELOW THE LINE': 'TWO PUZZLES'}.get(b, 'NOT GAS SHARE; SPREAD OF STARS CANNOT TELL')
def readings(t, tabs, U, O, nstep=900, seed=1, q=None, fix=None, qmax=1.0, cut=True, W='W50', eq=None):
    """t: dict of columns; U, O masks. Returns the two readings."""
    q = t['q'] if q is None else q; eq = t['eq'] if eq is None else eq; res = {}
    US = U & np.isfinite(t['mu']); OS = O & np.isfinite(t['mu'])
    def grp(w, X): return Group(q[w], eq[w], t[W][w], t['eW'][w], t['sn'][w], {s: tabs[s][w].astype(float) for s in SIGS}, X, qmax, cut)
    one = lambda w: np.ones((w.sum(), 1))
    c1 = np.array([t['gs'][U].mean(), t['mb'][U].mean()]); c2 = np.array([t['gs'][US].mean(), t['mb'][US].mean(), t['mu'][US].mean()])
    A = {}
    A['U'] = grp(U, one(U)).run(seed, nstep, fix); A['US'] = grp(US, one(US)).run(seed + 1, nstep, fix)
    A['O'] = grp(O, np.c_[one(O), t['gs'][O] - c1[0], t['mb'][O] - c1[1]]).run(seed + 2, nstep, fix)
    A['OS'] = grp(OS, np.c_[one(OS), t['gs'][OS] - c2[0], t['mb'][OS] - c2[1], (t['mu'][OS] - c2[2])]).run(seed + 3, nstep, fix)
    ws = []
    for k, (u, o) in enumerate((('U', 'O'), ('US', 'OS'))):
        lu, lo = A[u]['b'][0], A[o]['b'][0]; vu, vo = A[u]['C'][0, 0], A[o]['C'][0, 0]; e = np.sqrt(vu + vo + COMMON**2)
        w = word(lu, np.sqrt(vu + COMMON**2), lu - lo, e); ws.append(w)
        res['r%d' % (k + 1)] = dict(U=float(lu), eU=float(np.sqrt(vu)), line=float(lo), eline=float(np.sqrt(vo)), gap=float(lu - lo), err=float(e), word=w, nU=int(A[u]['n']), nO=int(A[o]['n']),
            slopes=[float(x) for x in A[o]['b'][1:]], eslopes=[float(x) for x in np.sqrt(np.diag(A[o]['C']))[1:]], place=[float(x) for x in (c1, c2)[k]],
            thU=[round(float(x), 3) for x in A[u]['th']], thO=[round(float(x), 3) for x in A[o]['th']], chiU=A[u]['chi'], chiO=A[o]['chi'])
    res['lane'] = lane(*ws); return res

# ------------------------------------------------------------------ data access
def load(foot, press=1, w='50', tag=''):
    z = np.load(os.path.join(EXT, 'dfe1b_table%s.npz' % tag)); t = {k: z[k] for k in z.files}
    L = np.load(os.path.join(EXT, 'dfe1b_lines%s.npz' % tag)); return t, {s: L['%s_%d_%d_%s' % (foot, press, s, w)] for s in SIGS}

# ------------------------------------------------------------------ made-up skies
WORLDS = ('law, listed low', 'one line in gas share', 'one line in spread of stars', 'all on the law', 'half trend, listed low')
def sky(world, seed, foot, keepO=700):
    rng = np.random.default_rng([seed, WORLDS.index(world), foot == 'alt']); t, tabs = load(foot)
    for k in ('W50', 'W20', 'eW'): t[k] = None                       # no real width enters
    n = len(t['ag']); U = t['U'] & t['alone']; O = ~t['U'] & t['alone']
    j = np.where(O)[0]; O = np.zeros(n, bool); O[rng.choice(j, min(keepO, len(j)), replace=False)] = True
    # those without a size get a made-up spread of stars from those that have one
    ok = np.isfinite(t['mu']) & ~t['U']; A = np.c_[np.ones(ok.sum()), t['gs'][ok], t['mb'][ok]]; c = np.linalg.lstsq(A, t['mu'][ok], rcond=None)[0]; s = np.std(t['mu'][ok] - A @ c)
    mu = np.where(np.isfinite(t['mu']), t['mu'], c[0] + c[1] * t['gs'] + c[2] * t['mb'] + s * rng.standard_normal(n))
    gU, gO = t['gs'][U].mean(), t['gs'][O].mean(); mU, mO = np.nanmean(t['mu'][U]), mu[O].mean(); lo = -.17
    tg = t['gs'] + .10 * rng.standard_normal(n)                       # true gas share behind the listed one
    if world == WORLDS[0]: d = np.where(t['U'], lo, 0.)
    elif world == WORLDS[1]: d = lo * (tg - gO) / (gU - gO)
    elif world == WORLDS[2]: d = lo * (mu - mO) / (mU - mO)
    elif world == WORLDS[3]: d = np.zeros(n)
    else: d = np.where(t['U'], lo, -.065 * (tg - .5))
    if world != WORLDS[3]: d = d + np.where(t['U'], .03 * rng.standard_normal(), 0.)
    q = np.zeros(n); W = np.zeros(n); eW = np.maximum(2., np.exp(rng.normal(np.log(8.), .6, n))); sn = np.zeros(n)
    par = {}
    for g, w in (('U', t['U']), ('O', ~t['U'])):
        p = dict(q0=rng.uniform(.15, .40), sq=rng.uniform(.04, .1), e=rng.uniform(.02, .12) if g == 'U' else rng.uniform(.01, .06), lean=rng.uniform(-1, 2) if g == 'U' else rng.uniform(-1, 1),
                 f=rng.uniform(0, .2), sg=rng.uniform(.04, .12), gas=np.clip(rng.normal(8, 1.2), 6, 11), ell=rng.uniform(0, .1), low=rng.uniform(.005, .02)); par[g] = p
        a, b, c3 = SIGS; T = (tabs[a] * (b - p['gas']) + tabs[b] * (p['gas'] - a)) / (b - a) if p['gas'] <= b else (tabs[b] * (c3 - p['gas']) + tabs[c3] * (p['gas'] - b)) / (c3 - b)
        for i in np.where(w & (U | O))[0]:
            for _ in range(400):
                cc = rng.random()
                if rng.random() > np.exp(p['lean'] * (cc - (p['lean'] > 0))): continue
                q0 = np.clip(rng.normal(p['q0'], p['sq']), .06, .8); qq = np.sqrt(q0**2 + (1 - q0**2) * cc**2) * (1 - p['ell'] * rng.random())
                qq = qq + np.hypot(p['e'], .6 * t['eq'][i]) * rng.standard_normal(); qq = 2 - qq if qq > 1 else qq
                if qq < .05: continue
                ci = rng.random() if rng.random() < p['f'] else cc
                x = np.sqrt(1 - ci**2) * 10**(d[i] + p['sg'] * rng.standard_t(5) / 1.29); ww = np.interp(min(x, 2.), SGRID, T[i])
                if rng.random() < .03: ww = ww * np.exp(rng.normal(0, .6))
                ww = ww * 10**(-p['low'] * 10 / t['sn'][i]) + eW[i] * rng.standard_normal()
                if ww < 12: continue
                s2 = t['sn'][i] * np.sqrt(tabs[8.][i, 15] / ww)       # flux and noise kept, width new
                if s2 < 6.5: continue
                q[i], W[i], sn[i] = min(qq, 1.), ww, s2; break
            else: (U if t['U'][i] else O)[i] = False
    t.update(q=q, W50=W, eW=eW, sn=sn); return t, tabs, U, O, d, par
def skies(a, b, foot, nstep=600):
    for k in range(a, b):
        for w in WORLDS:
            t, tabs, U, O, d, par = sky(w, k, foot); r = readings(t, tabs, U, O, nstep, seed=1000 + k)
            r1, r2 = r['r1'], r['r2']
            print(json.dumps(dict(foot=foot, world=w, sky=k, lane=r['lane'], w1=r1['word'], w2=r2['word'], U=round(r1['U'], 3), Utrue=round(float(np.median(d[U])), 3), line=round(r1['line'], 3), gap1=round(r1['gap'], 3), e1=round(r1['err'], 3),
                  gap2=round(r2['gap'], 3), e2=round(r2['err'], 3), sl1=[round(x, 3) for x in r1['slopes']], sl2=[round(x, 3) for x in r2['slopes']], es2=[round(x, 3) for x in r2['eslopes']], thU=r1['thU'], thO=r1['thO'],
                  parU={k: round(float(v), 2) for k, v in par['U'].items()}, chi=[round(r1['chiU'], 1), round(r1['chiO'], 1)])), flush=True)

# ------------------------------------------------------------------ the reading
ROWS = ('main', 'own pictures and atlas', 'with company', 'signal 10 up', 'beyond 60 Mpc', 'axis ratio below 0.7', 'best SDSS pictures', 'gas motion 6', 'gas motion 11', 'no pressure',
        'gas lies with stars', 'thin 0.2', 'thick 0.4', 'width at 20', 'no weight for being found')
def one_row(foot, row, nstep=900):
    t, tabs = load(foot); U = t['U'] & t['alone']; O = ~t['U'] & t['alone']; kw = {}
    if row == 'own pictures and atlas': ok = np.isfinite(t['q2']); U &= ok; O &= ok; kw = dict(q=np.where(ok, np.clip(t['q2'], .05, 1), .5), eq=np.full(len(ok), .03))
    if row == 'with company': U = t['U'].copy(); O = ~t['U']
    if row == 'signal 10 up': U &= t['sn'] >= 10; O &= t['sn'] >= 10; t['sn'] = t['sn'] * .65
    if row == 'beyond 60 Mpc': U &= t['D'] >= 60; O &= t['D'] >= 60
    if row == 'axis ratio below 0.7': U &= t['q'] < .7; O &= t['q'] < .7; kw = dict(qmax=.7)
    if row == 'best SDSS pictures': g = (t['flag'] == 1) & (t['eq'] <= .10); U &= g; O &= g
    if row == 'gas motion 6': kw = dict(fix={6: 6.})
    if row == 'gas motion 11': kw = dict(fix={6: 11.})
    if row == 'no pressure': t, tabs = load(foot, 0)
    if row == 'gas lies with stars': kw = dict(fix={4: 0.})
    if row == 'thin 0.2': kw = dict(fix={0: .2})
    if row == 'thick 0.4': kw = dict(fix={0: .4})
    if row == 'width at 20': t, tabs = load(foot, 1, '20'); kw = dict(W='W20'); g = t['W20'] > 15; U &= g; O &= g
    if row == 'no weight for being found': kw = dict(cut=False)
    return readings(t, tabs, U, O, nstep, seed=7, **kw)
def read(foot, rows):
    S = json.load(open(os.path.join(HERE, 'SEAL.json')))
    for f in ('dfe1b.py', 'RULES_B.md'):
        assert hashlib.sha256(open(os.path.join(HERE, f), 'rb').read()).hexdigest() == S[f], 'seal broken: ' + f
    for r in rows:
        x = one_row(foot, r); x.update(foot=foot, row=r); print(json.dumps(x), flush=True)
        open(os.path.join(EXT, 'dfe1b_read_%s_%02d.json' % (foot, ROWS.index(r))), 'w').write(json.dumps(x))
def words():
    out = {}
    print('DFE1, second program. All numbers log10 of speed seen over the law\'s. Errors of gaps hold 0.03 for what cannot cancel.')
    for foot in A0:
        X = []
        for k, r in enumerate(ROWS):
            f = os.path.join(EXT, 'dfe1b_read_%s_%02d.json' % (foot, k))
            if os.path.exists(f): X.append(json.load(open(f)))
        if not X: continue
        m = X[0]; turn = [x['row'] for x in X if x['lane'] != m['lane']]
        print('\n== %s: %s%s   (rows read %d of %d)' % (foot, m['lane'], ', FRAGILE' if turn else '', len(X) - 1, len(ROWS) - 1))
        for x in X:
            a, b = x['r1'], x['r2']
            print('%-26s U %4d %+.3f+-%.3f  line %+.3f+-%.3f  gap %+.3f+-%.3f %-15s | U %3d %+.3f plane %+.3f+-%.3f gap %+.3f+-%.3f %-15s | %s' % (x['row'], a['nU'], a['U'], a['eU'], a['line'], a['eline'], a['gap'], a['err'], a['word'], b['nU'], b['U'], b['line'], b['eline'], b['gap'], b['err'], b['word'], x['lane']))
        f = lambda s, e: '  '.join('%+.3f+-%.3f' % z for z in zip(s, e))
        print('slopes of O (gas share, mass):', f(m['r1']['slopes'], m['r1']['eslopes'])); print('slopes of OS (gas share, mass, per mag of spread of stars):', f(m['r2']['slopes'], m['r2']['eslopes']))
        print('place', m['r1']['place'], m['r2']['place']); print('free things U', m['r1']['thU'], 'O', m['r1']['thO'], 'evenness (8 is good) U %.1f O %.1f US %.1f OS %.1f' % (m['r1']['chiU'], m['r1']['chiO'], m['r2']['chiU'], m['r2']['chiO']))
        print('rows that turn the word:', turn or 'none'); out[foot] = dict(word=m['lane'], fragile=bool(turn), turned_by=turn, rows=X)
    json.dump(out, open(os.path.join(HERE, 'dfe1b.json'), 'w'), indent=1)
    print('\nDFE1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'table': table(*a[1:])
    elif a[0] == 'lines': lines(*a[1:])
    elif a[0] == 'skies': skies(int(a[1]), int(a[2]), a[3])
    elif a[0] == 'read': read(a[1], ROWS if a[2] == 'all' else [ROWS[int(k)] for k in a[2].split(',')])
    elif a[0] == 'words': words()
