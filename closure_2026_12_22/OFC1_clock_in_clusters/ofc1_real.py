#!/usr/bin/env python3
"""OFC1 real run: P1, P2, rows, CLASH. Usage: ofc1_real.py [--sabotage]. See FROZEN_CRITERIA.md and DEPARTURES.md.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. information only; adopts nothing; changes no gate word"""
import sys, json, math
import numpy as np
from ofc1_core import *
SAB = '--sabotage' in sys.argv; OUT = 'ofc1_sabotage' if SAB else 'ofc1_real'
_f = open(os.path.join(HERE, OUT+'.out'), 'w') if __name__ == '__main__' else None      # opened only when run, not when imported (DEPARTURES, last part)
def P(*a): s = ' '.join(str(x) for x in a); print(s); _f.write(s+'\n')
SEED = 20261222

def p1_cluster(c, a0, i, rc=100., Rmul=1., low=False, stars=1., newton=False, edge=None):
    c = dict(c, star=c['star']*stars)
    lo_, hi_ = (300., c['R200']*Rmul) if edge is None else edge
    def one(fm=1., fg=1., fs=1.):
        g, Mc = cold(c, a0, fm, fg, fs, newton); core = None
        if low:                                                  # the measured mass 20 per cent lower at the core radius only
            gg = at(g, rc)*0.8; core = rc**2*(gg if newton else law_inv(gg, a0))/G-at(c['gas']*np.ones_like(Mc)*fg, rc)-at(c['star']*np.ones_like(Mc)*fs, rc)
        return P1(g, Mc, rc, lo_, hi_, core), g, Mc
    (D, R, mu, DD, XX, MM), g, Mc = one(); s = []
    for k, mode in enumerate(('smooth', 'common')): s.append(half68(one(*draws(c, np.random.default_rng([SEED, i, k]), mode=mode))[0][0]))
    return dict(D=max(float(D[0]), 0.), raw=float(D[0]), R=float(R[0]), mu=float(mu[0]), s=max(s), s_smooth=s[0], s_common=s[1]), (DD[0], XX, MM[0], g, Mc)
def p1_word(rows, common=0.2):
    D = np.array([r['D'] for r in rows]); s = np.array([r['s'] for r in rows]); n = len(D)
    e = math.sqrt(max((s**2).sum()/n**2, D.var(ddof=1)/n)+common**2); k = int((D > 2*np.sqrt(s**2+common**2)).sum()); m = D.mean()
    w = 'SHUT' if m >= 5*e and k >= math.ceil(0.75*n) else 'WINDOW' if m < 3*e else 'CANNOT TELL'
    return dict(word=w, mean=float(m), err=e, sig=float(m/e), above2=k, n=n, above2_listed_only=int((D > 2*s).sum()))
def p2_word(C, PL, F, rho0, names, newton=False, stars=1., mass='M500'):
    a0 = A0[F]; q, rx, sq, nq, nx = [], [], [], [], []; rng = np.random.default_rng(SEED+7)
    for i, n in enumerate(names):
        c = dict(C[n], star=C[n]['star']*stars); g, Mc = cold(c, a0, newton=newton); a, r = P2(g, Mc, rho0); q.append(a[0]); rx.append(r[0])
        fm, fg, fs = draws(c, np.random.default_rng([SEED, i, 0])); a = P2(*cold(c, a0, fm, fg, fs, newton), rho0)[0]; sq.append(half68(np.log(a)) if np.isfinite(a).sum() > 100 else np.nan)
        d = dict(PL[n], fe=c['fe'], fg=c['fg']); fm, fg, fs = draws(d, rng); a = P2(*cold(d, a0, fm, fg, fs), rho0)[0]
        nq.append(np.log(a) if np.isfinite(q[-1]) else a*np.nan); nx.append(np.log(c[mass])+c['fx']*rng.standard_normal(NDRAW))
    q = np.array(q); x = np.log([C[n][mass] for n in names]); ok = np.isfinite(q); b = float(slope(x, np.log(q))[0]); nb = slope(np.array(nx).T, np.array(nq).T); e = float(np.nanstd(nb))
    dx = x[ok]-x[ok].mean(); res = np.log(q[ok])-np.log(q[ok]).mean()-b*dx; eo = float(np.sqrt((res**2).sum()/(ok.sum()-2)/(dx**2).sum())) if ok.sum() > 2 else np.nan
    w = 'CANNOT TELL' if not np.isfinite(b) else 'SHUT' if abs(b) >= 5*e else 'WINDOW' if abs(b) < 3*e else 'CANNOT TELL'
    return dict(word=w, beta=b, err=e, sig=abs(b)/e, null_mean=float(np.nanmean(nb)), n=int(ok.sum()), scatter_err=eo, Q={n: float(v) for n, v in zip(names, q)}, r={n: float(v) for n, v in zip(names, rx)}, sQ={n: float(v) for n, v in zip(names, sq)}, rms=float(np.std(res)), )
def lane(a, b): return 'SHUT' if a == b == 'SHUT' else 'WINDOW' if a == 'WINDOW' else 'CANNOT TELL'

if __name__ == '__main__':
    C = load(); CN = load(col='M_NFW'); CH = load(gas_r='header'); CS = load(gas_hi='slope'); T = clash(); CM = clash_mass(); RES = {}
    P('OFC1', 'SABOTAGE RUN: the cold mass of every real cluster replaced by the standing halo of mu 3.2' if SAB else 'REAL RUN', '(footings apart, never pooled; kappa = 1/2, 5.41 and L* FITTED)')
    for F, a0 in A0.items():
        P(f'\n================ {F} ================'); Z = RES[F] = {}
        PL = king_set(C, a0)[0]
        if SAB:
            Cu = {n: plant_to_mass(c, a0, quad(3.2), c['R500'], float(at(c['M'], c['R500'])))[0] for n, c in C.items()}; CNu = CHu = CSu = Cu
        else: Cu, CNu, CHu, CSu = C, CN, CH, CS
        def rowp1(C_, names, common=0.2, **k): return p1_word([p1_cluster(C_[n], a0, i, **k)[0] for i, n in enumerate(names)], common)
        base, prof = {}, {}
        for i, n in enumerate(NAMES): base[n], prof[n] = p1_cluster(Cu[n], a0, i)
        w1 = Z['P1'] = p1_word(list(base.values())); Z['clusters'] = base
        P('P1, core 100 kpc, kindest edge R per cluster; mu per Mpc; galaxies leave', WINDOW[F])
        for n in NAMES:
            DD, XX, MM, g, Mc = prof[n]; b = base[n]; c = Cu[n]; lo, hi = WINDOW[F]; k = (MM >= lo) & (MM <= hi) & np.isfinite(DD)
            P5, J5 = integrals(g); psi = float(at(P5, c['R200'])[0]-at(P5, 100.)[0]); lm = savgol_filter(np.log(np.maximum(Mc[0], 1.)), SG, 3, deriv=1, delta=DL)
            al = float(at(lm, 100.)); tdbl = 0.9778*100./(al*math.sqrt(2*psi)) if al > 0 else float('nan')     # M_c/(4 pi r^2 rho_c v)
            b.update(D_R500=float(np.interp(c['R500'], XX, DD)), D_R200=float(DD[-1]), mu_R500=float(np.interp(c['R500'], XX, MM)), mu_R200=float(MM[-1]), mu_min=float(MM[Mc[0][(X >= 299.97) & (X <= c['R200']*1.0001)] > 0].min()), mu_max=float(MM.max()),
                     D_window=float(DD[k].min()) if k.any() else None, Mc100=float(at(Mc, 100.)[0]), McR200=float(at(Mc, c['R200'])[0]), tdouble_Gyr=tdbl)
            P(f"  {n:8s}{'' if c['measured'] else '*'} D {b['D']:.3f} +- {b['s']:.3f} (smooth {b['s_smooth']:.3f}, common {b['s_common']:.3f}) edge {b['R']:5.0f} kpc mu {b['mu']:.2f} | R500: D {b['D_R500']:.2f} mu {b['mu_R500']:.2f} | R200: D {b['D_R200']:.2f} mu {b['mu_R200']:.2f} | mu over all edges {b['mu_min']:.2f}-{b['mu_max']:.2f}, "
              + (f"smallest D with mu in the galaxies' window {b['D_window']:.2f}" if k.any() else "never in the galaxies' window") + f" | cold mass 100 kpc {b['Mc100']:.2e}, R200 {b['McR200']:.2e} | core doubles in {tdbl:.3f} Gyr if falling")
        P('  * no star file: largest of the seven used'); P('  P1:', json.dumps(w1))
        w2 = Z['P2'] = p2_word(Cu, PL, F, 1e6, NAMES)
        P('P2 at 1e15 Msun/Mpc^3:'); P('  '+'; '.join(f"{n} sqrt(Q) {math.sqrt(w2['Q'][n]) if w2['Q'][n] > 0 else float('nan'):.0f} km/s at {w2['r'][n]:.0f} kpc (ln Q error {w2['sQ'][n]:.2f})" for n in NAMES))
        P('  P2:', json.dumps({k: v for k, v in w2.items() if k not in ('Q', 'r', 'sQ')}))
        L0 = lane(w1['word'], w2['word']); Z['lane'] = L0; P('LANE WORD', F, ':', L0)
        # CLASH
        def clash_run(names):
            o = {}
            for i, n in enumerate(sorted(names)):
                rm = T[n][0, -1]; d = max(float(P1_clash(*clash_fields(T[n], a0), rm)[0]), 0.); dr = P1_clash(*clash_fields(T[n], a0, np.random.default_rng([SEED, 99, i]), NDRAW), rm); o[n] = dict(D=d, s=half68(dr[np.isfinite(dr)]), rmax=float(rm), lost=float(np.mean(~np.isfinite(dr))))
            return o
        cl = clash_run([n for n in T if n not in MERGERS]); ca = clash_run(list(T)); fin = lambda o: [v for v in o.values() if np.isfinite(v['D'])]
        k1, k0, km = p1_word(fin(cl)), p1_word(fin(cl), 0.), p1_word(fin(ca)); Z['CLASH'] = dict(main=k1, no_common=k0, with_mergers=km, clusters=ca)
        P('CLASH (lensing), core 100 kpc against the largest radius given:'); P('  '+'; '.join(f"{n}{'(m)' if n in MERGERS else ''} {v['D']:.2f}+-{v['s']:.2f}@{v['rmax']:.0f}" for n, v in ca.items()))
        P('  16 without mergers, common 0.2 in:', json.dumps(k1)); P('  the same without the common 0.2:', json.dumps(k0)); P('  20 with mergers:', json.dumps(km))
        far = [v for n, v in cl.items() if v['rmax'] >= 600]; Z['CLASH']['only600'] = p1_word(far); P('  only those measured to 600 kpc:', json.dumps(Z['CLASH']['only600']))
        qc = {n: float(clash_P2(T[n], a0, 1e6)[0]) for n in cl}; nq = sum(np.isfinite(v) for v in qc.values()); P(f'  P2 on CLASH: {nq} of {len(qc)} give a slope of the cold density at 1e15; at least 12 needed')
        if nq >= 12:
            nn = [n for n in cl if np.isfinite(qc[n])]; key = lambda n: re.search(r'\d+', n).group(0); nn = [n for n in nn if key(n) in CM]; x = np.log([CM[key(n)][0] for n in nn]); y = np.log([qc[n] for n in nn]); rng = np.random.default_rng(SEED+9); b = float(slope(x, y)[0])
            Sg = [half68(np.log(clash_P2(T[n], a0, 1e6, rng, NDRAW))) for n in nn]; nb = slope((x+np.array([CM[key(n)][1]/CM[key(n)][0] for n in nn])*rng.standard_normal((NDRAW, len(nn)))), np.array(Sg)*rng.standard_normal((NDRAW, len(nn))))
            Z['CLASH']['P2'] = dict(beta=b, err=float(np.nanstd(nb)), n=len(nn)); P('  P2 CLASH:', json.dumps(Z['CLASH']['P2']))
        # rows
        P('ROWS (P1 word, P2 word, lane word):'); Z['rows'] = {}; ch = []
        no19 = [n for n in NAMES if n != 'A2319']
        def row(lab, a, b):
            l = lane(a['word'], b['word']); c_ = [t for t, u, v in (('P1', a['word'], w1['word']), ('P2', b['word'], w2['word']), ('lane', l, L0)) if u != v]
            Z['rows'][lab] = dict(P1=a, P2={k: v for k, v in b.items() if k not in ('Q', 'r', 'sQ')}, lane=l, changes=c_); ch.append((lab, c_)) if c_ else None
            P(f"  {lab:44s} P1 {a['mean']:.3f} +- {a['err']:.3f} = {a['sig']:.2f} err, {a['above2']}/{a['n']} -> {a['word']:11s} | P2 beta {b['beta']:+.3f} +- {b['err']:.3f} = {b['sig']:.2f} err (n {b['n']}) -> {b['word']:11s} | {l}", '  CHANGES '+','.join(c_) if c_ else '')
        for rc in (50., 150., 200.): row(f'core radius {rc:.0f} kpc', rowp1(Cu, NAMES, rc=rc), w2)
        row('stars twice as heavy', rowp1(Cu, NAMES, stars=2.), p2_word(Cu, PL, F, 1e6, NAMES, stars=2.))
        row('core mass 20 per cent lower', rowp1(Cu, NAMES, low=True), w2)
        row('without A2319', rowp1(Cu, no19), p2_word(Cu, PL, F, 1e6, no19))
        row('only the 7 with measured stars', rowp1(Cu, STARS), p2_word(Cu, PL, F, 1e6, STARS))
        row('NFW column', rowp1(CNu, NAMES), p2_word(CNu, PL, F, 1e6, NAMES))
        row('R up to 1.5 R200', rowp1(Cu, NAMES, Rmul=1.5), w2)
        row('common error 0.3', p1_word(list(base.values()), 0.3), w2)
        row('P2 at 5e14', w1, p2_word(Cu, PL, F, 5e5, NAMES)); row('P2 at 2e15', w1, p2_word(Cu, PL, F, 2e6, NAMES))
        bad3 = k1['sig'] < 3; P(f"  CLASH mean D {k1['sig']:.2f} errors (with mergers {km['sig']:.2f}; without the common 0.2 {k0['sig']:.2f}):", 'BELOW 3: DISAGREES' if bad3 else 'not below 3')
        if bad3: ch.append(('CLASH below 3 errors', ['P1']))
        P('  rows beside the page, no vote:')
        saved = list(ch); row('gas radii by the file header R500', rowp1(CHu, NAMES), p2_word(CHu, PL, F, 1e6, NAMES)); row('gas continued outward by its last slope', rowp1(CSu, NAMES), p2_word(CSu, PL, F, 1e6, NAMES))
        def edges(kind):                                         # one stated edge or range of edges per cluster
            o = {}
            for n in NAMES:
                DD, XX, MM, g, Mc = prof[n]; c = Cu[n]; m = Mc[0][(X >= 299.97) & (X <= c['R200']*1.0001)]
                if kind == 'R500': o[n] = (c['R500']*0.994, c['R500']*1.006)
                elif kind == 'half': o[n] = (float(XX[np.argmax(m >= 0.5*m.max())]), c['R200'])
                else:
                    k = (MM >= WINDOW[F][0]) & (MM <= WINDOW[F][1]) & np.isfinite(DD); j = np.argmin(abs(np.log(np.maximum(MM, 1e-3)/3.))); o[n] = (float(XX[k][0]), float(XX[k][-1])) if k.any() else (XX[j]*0.994, XX[j]*1.006)
            return o
        for kind, lab in (('R500', 'edge at R500'), ('half', 'edge outside half of the cold mass'), ('window', "edge where mu is in the galaxies' window")):
            E = edges(kind); cl_ = [p1_cluster(Cu[n], a0, i, edge=E[n])[0] for i, n in enumerate(NAMES)]; row(lab, p1_word(cl_), w2); P('      D: '+'; '.join(f"{n} {b['D']:.2f}+-{b['s']:.2f}@{b['R']:.0f}" for n, b in zip(NAMES, cl_)))
        row('P2 against M200 of the table', w1, p2_word(Cu, PL, F, 1e6, NAMES, mass='M200')); row("without the law's extra pull", rowp1(Cu, NAMES, newton=True), p2_word(Cu, PL, F, 1e6, NAMES, newton=True)); ch = saved
        Z['fragile'] = bool(ch); Z['changing_rows'] = ch; P('WORDS', F, ': P1', w1['word'], '| P2', w2['word'], '| lane', L0, '| FRAGILE' if ch else '| not fragile', '| changed by', ch)
    P('\nTermination line: OFC1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.')
    json.dump(RES, open(os.path.join(HERE, OUT+'.json'), 'w'), indent=1, default=float); _f.close()
    if SAB: print('sabotage: P1 must read WINDOW:', [RES[F]['P1']['word'] for F in A0])
    sys.exit(1 if SAB else 0)
