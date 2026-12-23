#!/usr/bin/env python3
"""OFC1 addendum A1, main program: Q1 (any stiffness) and Q2 (one clock for galaxies and clusters). DESIGNED AFTER A RESULT WAS SEEN; the frozen words stand.
Usage: ofc1_a1.py --checks | (nothing: the real run) | --sabotage. See ADDENDUM_A1.md and DEPARTURES.md.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. information only; adopts nothing; changes no gate word"""
import sys, json, math
import numpy as np
from ofc1_core import *
ND, SEED, FINE = 400, 20261223, 5
def mc_of(c, a0): return cold(c, a0)[1][0]

def Qs(g, Mc, rc, R5, R2, win, core=None, clash_r=None):
    """Q1, Q2 with their R and mu, for every row of g. A = max(D, E, 0); Mc(R) <= 0: that R is left out; no cold core: D = -5 (kind).
    clash_r: the largest radius given; for an edge beyond it the mass is compared there."""
    P, J = integrals(g); k = (X >= max(150., 1.02*rc)*0.9999) & (X <= R2*1.0001); lk = L[k]; r = X[k]
    mc = at(Mc, rc) if core is None else core; Ic = (P[:, k]-at(P, rc)[:, None])*rc**3/3+at(J, rc)[:, None]
    if clash_r is None: MR, IR = Mc[:, k], J[:, k]; m5 = at(Mc, R5)[:, None]
    else:
        far = r > clash_r; IR = np.where(far, (P[:, k]-at(P, clash_r)[:, None])*clash_r**3/3+at(J, clash_r)[:, None], J[:, k]); m5 = at(Mc, clash_r)[:, None]; MR = np.where(far, m5, Mc[:, k]); R5 = clash_r
    ok = MR > 0; pos = np.where(ok, MR, 1.)
    D = np.where(mc[:, None] > 0, np.log(np.maximum(mc, 1e-9))[:, None]-np.log(Ic)-np.log(pos)+np.log(IR), -5.)
    E = np.where((r < R5) & (m5 > 0), np.log(np.maximum(m5, 1e-9))-np.log(pos), 0.); lm = 0.5*np.log(pos*G/IR)+math.log(1e3)
    # finer steps between grid radii, straight lines in ln R
    n = len(r); t = np.arange((n-1)*FINE+1)/FINE; i = np.minimum(t.astype(int), n-2); w = t-i; f = lambda y: y[:, i]*(1-w)+y[:, i+1]*w
    A = np.where(ok[:, i] & ok[:, i+1], np.maximum(np.maximum(f(D), f(E)), 0.), np.inf); u = f(lm); lr = np.exp(lk[i]*(1-w)+lk[i+1]*w); a = np.arange(len(A))
    j1 = np.argmin(A, axis=1); lo, hi = np.log(win); inn = (u >= lo) & (u <= hi) & np.isfinite(A); j2 = np.argmin(np.where(inn, A, np.inf), axis=1); none = ~inn.any(1)
    dist = np.where(np.isfinite(A), np.maximum(lo-u, u-hi), np.inf); j2 = np.where(none, np.argmin(dist, axis=1), j2)
    return dict(Q1=A[a, j1], R1=lr[j1], mu1=np.exp(u[a, j1]), Q2=A[a, j2], R2=lr[j2], mu2=np.exp(u[a, j2]), none=none, D2=f(D)[a, j2], E2=f(E)[a, j2], D1=f(D)[a, j1], E1=f(E)[a, j1])

def plant_cold(c, a0, mu, Rm, target):
    """standing halo of stiffness mu round this gas and these stars, central depth set so that the cold mass inside Rm is the target"""
    lo, hi = math.log(1e4), math.log(8e7); y = lambda M: np.array([at(mc_of(dict(c, M=m), a0), Rm) for m in M])
    for _ in range(3):
        t = np.linspace(lo, hi, 25); v = y(planted(c, a0, quad(mu), np.exp(t))[0])-target; w = np.where((v[:-1] <= 0) & (v[1:] > 0))[0]
        if len(w) == 0: lo = hi = t[int(np.argmin(abs(v)))]; break
        lo, hi = t[w[0]], t[w[0]+1]
    M, e = planted(c, a0, quad(mu), math.exp(0.5*(lo+hi))); return dict(c, M=M[0]), float(e[0])
def noise(c, a0, i, rc, wins, R5q):
    """offset and scatter from the planted halo: arrays (mode, window, draw) of Q1 and Q2"""
    out = []
    for k, mode in enumerate(('smooth', 'common')):
        g, Mc = cold(c, a0, *draws(c, np.random.default_rng([SEED, i, k]), ND, mode)); q = [Qs(g, Mc, rc, R5q, c['R200'], w) for w in wins]; out.append([[x['Q1'], x['Q2']] for x in q])
    return np.array(out)                                         # mode, window, which, draw
def word(Q, N, common=0.2, need=0.75):
    """Q (12), N (12, mode, draw). The mode with the lower significance counts (kind). Own error of a cluster: its scatter and the common 0.2."""
    best = None
    for m in range(N.shape[1]):
        off = N[:, m].mean(1); s = N[:, m].std(1); mean = Q.mean(); sc = N[:, m].mean(0).std(); e = math.sqrt(sc**2+common**2); sig = (mean-off.mean())/e; k = int(((Q-off) > 2*np.sqrt(s**2+common**2)).sum())
        w = 'SHUT' if sig >= 5 and k >= math.ceil(need*len(Q)) else 'WINDOW' if sig < 3 else 'CANNOT TELL'
        d = dict(word=w, mean=float(mean), offset=float(off.mean()), scatter=float(sc), err=e, sig=float(sig), above2=k, n=len(Q), mode=('smooth', 'common')[m] if N.shape[1] == 2 else 'points', own_off=off.tolist(), own_s=s.tolist())
        if best is None or sig < best['sig']: best = d
    return best
def clash_planted(t, a0, mu=3.2):
    """a standing halo round the ordinary matter of one CLASH cluster, read at the same radii"""
    g, Mc = clash_fields(t, a0); rm = t[0, -1]; r, lb = t[0], t[1]; gb = 10**np.interp(L, np.log(r), lb)*UNIT; Mb = X**2*gb/G; Mb = np.where(X > rm, rm**2*gb[-1]/G, Mb)
    c = dict(gas=Mb, star=Mb*1e-9); d, e = plant_cold(c, a0, mu, rm, float(at(Mc, rm)[0])); gg = G*d['M']/X**2; t2 = t.copy(); t2[2] = [math.log10(at(gg, x)/UNIT) for x in r]; return t2, e
def clash_set(a0, names, win, T, planted_real=False):
    Q, N = [], []
    for i, n in enumerate(names):
        t = T[n]; rm = t[0, -1]; tp, e = clash_planted(t, a0); f = lambda s, rng=None, nn=1: Qs(*clash_fields(s, a0, rng, nn), 100., None, 2000., win, clash_r=rm)
        q = f(t); p = f(tp, np.random.default_rng([SEED, 77, i]), ND); Q.append([q['Q1'][0], q['Q2'][0]]); N.append([[p['Q1']], [p['Q2']]])
    Q, N = np.array(Q), np.array(N); return [word(Q[:, h], N[:, h]) for h in (0, 1)], Q
short = lambda w: f"{w['mean']:.3f} - offset {w['offset']:.3f} over {w['err']:.3f} = {w['sig']:.2f} err, {w['above2']}/{w['n']} -> {w['word']}"

def checks(P):
    bad = 0; C = load()
    for F, a0 in A0.items():
        P(f'\n== {F}: planted standing halos, mu 3.2, cold mass inside R500 as measured, no noise: A must be below 0.03 at the edge')
        w = 0
        for n, c in C.items():
            d, e = plant_cold(c, a0, 3.2, c['R500'], float(at(mc_of(c, a0), c['R500']))); g, Mc = cold(d, a0); q = Qs(g, Mc, 100., c['R500'], c['R200'], WINDOW[F])
            pin = Qs(g, Mc, 100., c['R500'], c['R200'], (3.2*0.99, 3.2*1.01)); w = max(w, float(pin['Q2'][0]))
            P(f"   {n:8s} edge {e:5.0f} kpc; A where mu is 3.2 within 1 per cent {pin['Q2'][0]:.4f} at {pin['R2'][0]:.0f} kpc; Q1 {q['Q1'][0]:.4f} Q2 {q['Q2'][0]:.4f}")
        ok = w < 0.03; bad += not ok; P('   largest', round(w, 4), 'PASS' if ok else 'FAIL')
        c = C['A2142']
        for lab, b in (('gas and stars of A2142', 1.), ('no ordinary matter', 1e-9)):
            d = dict(c, M=nfw(1e15, 4., 2060.), gas=c['gas']*b, star=c['star']*b); q = Qs(*cold(d, a0), 100., 1340., 2060., WINDOW[F])
            P(f"   NFW 1e15, c 4, {lab}: Q1 {q['Q1'][0]:.3f} (edge {q['R1'][0]:.0f} kpc, mu {q['mu1'][0]:.2f}), Q2 {q['Q2'][0]:.3f} (edge {q['R2'][0]:.0f} kpc, mu {q['mu2'][0]:.2f})")
    P('checks failed:', bad); return bad

def main(P, SAB):
    C = load(); CN = load(col='M_NFW'); T = clash(); RES = {}
    for F, a0 in A0.items():
        W = WINDOW[F]; WW = (W[0]*0.8, W[1]*1.2); P(f'\n================ {F}: galaxies leave {W[0]} to {W[1]} per Mpc ================'); Z = RES[F] = {}
        def evaluate(CC, names, rc=100., low=False, Eto='R500', stars=1., plantC=None):
            """real numbers and noise arrays for one set-up"""
            Q, N, det = [], [], []
            for n in names:
                i = NAMES.index(n); c = dict(CC[n], star=CC[n]['star']*stars); pl = PL(CC, n, stars); use = pl if SAB else c; g, Mc = cold(use, a0); core = None
                if low: gg = at(g, rc)*0.8; core = rc**2*law_inv(gg, a0)/G-at(use['gas'], rc)-at(use['star'], rc)
                q = [Qs(g, Mc, rc, c[Eto], c['R200'], w, core) for w in (W, WW)]; det.append(q[0]); Q.append([[x['Q1'][0], x['Q2'][0]] for x in q]); N.append(noise(pl, a0, i, rc, (W, WW), c[Eto]))
            return np.array(Q), np.array(N), det                    # (cl, win, which), (cl, mode, win, which, draw)
        cache = {}
        def PL(CC, n, stars):
            key = (id(CC), n, stars)
            if key not in cache: c = dict(CC[n], star=CC[n]['star']*stars); cache[key] = plant_cold(c, a0, 3.2, c['R500'], float(at(mc_of(c, a0), c['R500'])))[0]
            return cache[key]
        two = lambda Q, N, w=0, common=0.2: [word(Q[:, w, h], N[:, :, w, h], common) for h in (0, 1)]
        Q, N, det = evaluate(C, NAMES); base = two(Q, N); Z['Q1'], Z['Q2'] = base; Z['clusters'] = {}
        for i, (n, d) in enumerate(zip(NAMES, det)):
            Z['clusters'][n] = {k: float(v[0]) for k, v in d.items()}; o1, s1, o2, s2 = base[0]['own_off'][i], base[0]['own_s'][i], base[1]['own_off'][i], base[1]['own_s'][i]
            P(f"  {n:8s}{' ' if C[n]['measured'] else '*'} Q1 {d['Q1'][0]:.3f} (offset {o1:.3f}, own {s1:.3f}) edge {d['R1'][0]:5.0f} kpc mu {d['mu1'][0]:.2f} [D {d['D1'][0]:.2f} E {d['E1'][0]:.2f}] | Q2 {d['Q2'][0]:.3f} (offset {o2:.3f}, own {s2:.3f}) edge {d['R2'][0]:5.0f} kpc mu {d['mu2'][0]:.2f} [D {d['D2'][0]:.2f} E {d['E2'][0]:.2f}]" + ('  NO EDGE WITH mu IN THE WINDOW, nearest taken' if d['none'][0] else ''))
        P('  * no star file: largest of the seven used'); P('  Q1:', short(base[0]), '| errors:', base[0]['mode']); P('  Q2:', short(base[1]), '| errors:', base[1]['mode'])
        ch = {0: [], 1: []}; Z['rows'] = {}
        def row(lab, r, which=(0, 1)):
            t = []
            for h in which:
                if r[h]['word'] != base[h]['word']: ch[h].append(lab); t.append(f'Q{h+1}')
            Z['rows'][lab] = {f'Q{h+1}': r[h] for h in which}; P(f"  {lab:34s}", ' | '.join(f'Q{h+1} {short(r[h])}' for h in which), '  CHANGES '+','.join(t) if t else '')
        P('ROWS')
        Qx, Nx, _ = evaluate(C, NAMES, Eto='R200'); row('R200 in place of R500 in E', two(Qx, Nx))
        for rc in (50., 150., 200.): Qx, Nx, _ = evaluate(C, NAMES, rc=rc); row(f'core radius {rc:.0f} kpc', two(Qx, Nx))
        Qx, Nx, _ = evaluate(C, NAMES, stars=2.); row('stars twice as heavy', two(Qx, Nx))
        Qx, _, _ = evaluate(C, NAMES, low=True); row('core mass 20 per cent lower', two(Qx, N))
        k = [i for i, n in enumerate(NAMES) if n != 'A2319']; row('without A2319', two(Q[k], N[k])); k = [NAMES.index(n) for n in STARS]; row('the 7 with measured stars', two(Q[k], N[k]))
        Qx, Nx, _ = evaluate(CN, NAMES); row('NFW column', two(Qx, Nx)); row('common error 0.3', two(Q, N, common=0.3)); row("galaxies' window 20 per cent wider", two(Q, N, w=1), (1,))
        nm = sorted(n for n in T if n not in MERGERS); cw, cq = clash_set(a0, nm, W, T); Z['CLASH'] = cw; P('  CLASH, 16 without mergers:', ' | '.join(f'Q{h+1} {short(cw[h])}' for h in (0, 1))); P('     Q1, Q2 each:', '; '.join(f'{n} {a:.2f}, {b:.2f}' for n, (a, b) in zip(nm, cq)))
        for h in (0, 1):
            if cw[h]['sig'] < 3 and base[h]['word'] != 'WINDOW': ch[h].append('CLASH below 3 errors')
        Z['fragile'] = ch
        for h in (0, 1): P(f"WORD {F} Q{h+1}: {base[h]['word']} ({base[h]['sig']:.2f} errors)", 'FRAGILE, changed by '+'; '.join(ch[h]) if ch[h] else 'not fragile')
    return RES

if __name__ == '__main__':
    mode = 'checks' if '--checks' in sys.argv else 'sabotage' if '--sabotage' in sys.argv else 'real'
    with open(os.path.join(HERE, f'ofc1_a1_{mode}.out'), 'w') as f:
        def P(*a): s = ' '.join(map(str, a)); print(s, flush=True); f.write(s+'\n'); f.flush()
        P('OFC1 ADDENDUM A1, main program,', mode, '- DESIGNED AFTER THE RESULT; the frozen words stand')
        if mode == 'checks': code = 1 if checks(P) else 0
        else:
            R = main(P, mode == 'sabotage'); json.dump(R, open(os.path.join(HERE, f'ofc1_a1_{mode}.json'), 'w'), indent=1, default=float); code = 0
            if mode == 'sabotage': P('sabotage: Q1 must read WINDOW:', [R[F]['Q1']['word'] for F in A0]); code = 1
        P('\nTermination line: OFC1 addendum A1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.')
    sys.exit(code)
