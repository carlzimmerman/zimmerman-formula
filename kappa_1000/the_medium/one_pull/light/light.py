"""Light the two-phase clock predicts round WLS1's lone galaxies, against WLS1's stored light. python3 -W ignore -B light.py checks | read | fine (the same with 480 clock shells, made after the reading). LINE_LIGHT.md; WLS1's programs and sums are used unchanged"""
import os, sys, pathlib
LH = pathlib.Path(__file__).resolve().parent; TOP = LH.parents[3]; W1 = TOP / 'closure_2026_12_23' / 'WLS1_where_light_stops'; MODE = sys.argv[1]; sys.path.insert(0, str(W1))
import numpy as np
_s = (W1 / 'wls1_a1.py').read_text(); _i = _s.index('L.Field = Field_;'); sys.argv = ['wls1_a1.py', 'sight']; exec(compile(_s[:_i].replace('os.path.dirname(os.path.abspath(__file__))', repr(str(W1))), 'a1', 'exec'))      # WLS1's repaired reading: brings Field_, SW, RM, ring, law, heights, bfit, jack, ...
_g = (W1 / 'wls1_grade.py').read_text(); exec(compile(_g[:_g.index('if __name__')], 'grade', 'exec'))
G, H0, OM = 4.30091e-6, .0674, .315; LAM = (1 - OM) * H0**2; RHO0 = 3 * H0**2 * OM / (8 * np.pi * G); ZL = {'02': .2, '0': 0.}; KU = .977792**2      # km/s, kpc, Msun; the runs' pulls are in kpc/Gyr^2, times KU gives (km/s)^2/kpc
def project(r, M, R=RM):
    """excess surface density, Msun/pc^2, of matter with excess mass M inside r: all inside r[0] at the centre, even density between two radii (exact)"""
    d = np.diff(M) / (4 * np.pi / 3 * np.diff(r**3)); o = np.empty(len(R)); q = lambda a, p: np.maximum(a * a, 0)**p
    for i, x in enumerate(R):
        c = np.sqrt(np.maximum(r**2 - x * x, 0.)); S = (2 * d * np.diff(c)).sum(); cyl = M[0] + (4 * np.pi / 3 * d * (np.diff(r**3) - np.diff(c**3))).sum(); o[i] = cyl / (np.pi * x * x) - S
    return o / 1e6
def pull(m, r, a0, push=True):
    """inside the resting zone: A + L r with A|A|/(a0 + |A|) = g_b - L r"""
    n = G * m / r**2 - LAM * r * push; A = np.sign(n) * (np.abs(n) + np.sqrt(n * n + 4 * np.abs(n) * a0)) / 2; return A + LAM * r * push
LS = LH.parents[3] / '_external_data' / 'one_pull_light'; RUN = {n: dict(np.load(LS / f'runs_{n}.npz')) for n in ('main', 'early', 'late', 'fine') if (LS / f'runs_{n}.npz').exists()}
def rings(foot, share, lm, run='main', z='02', edge=1., own=False, lump=False, push=True, far=None, bare=False):
    D = RUN[run][f'{foot} {share:g} {lm:.3f} {z}']; rr, gb, gc, X, S, re = D.T; re = re[0] * edge if far is None else far; mean = 4 * np.pi / 3 * RHO0 * (1 + ZL[z])**3; a0 = A0K[foot]; m = 10**lm
    al = (gb + gc) * KU * rr**2 / G; k = rr > re * 1.001; ri = np.r_[np.geomspace(.5, re, 500)]; Mi = ri**2 * pull(m, ri, a0, push) / G - mean * ri**3 * push
    if bare: Mi = m - mean * ri**3
    if own: j = rr <= re * 1.001; j &= rr > 2; ri = rr[j]; Mi = ((gb + gc + X) * KU * rr**2 / G - mean * rr**3)[j]
    if far is not None: return ring(project(ri, Mi))
    ro = rr[k]; Mo = al[k] - mean * ro**3
    if lump: ro = re * np.array([1.035, 1.5]); Mo = np.full(2, m * (1 + share))
    k = ro < 2e4; return ring(project(np.r_[ri, ro[k]], np.r_[Mi, Mo[k]]))
class Fd(Field_):
    def smear(F, T, lawT):
        """mean over the discs of like star mass, as WLS1's spread() but for the ratio to the law's light, which may change sign"""
        s, t, gr = F.s, 0, np.arange(9.5, 11.31, .05)
        for q in (F.rad, ~F.rad): K = np.exp(-.5 * ((s.lmd.values[q][None] - gr[:, None]) / .07)**2); mu = (K @ s.lmd.values[q]) / K.sum(1); y = (K @ T[q]) / (K @ lawT[q]); t = t + (y + np.gradient(y, mu, axis=0) * (gr - mu)[:, None]) * np.exp(np.log((K @ lawT[q]) / K.sum(1, keepdims=True))) / 2
        x = (F.lm - gr[0]) / .05; i = x.astype(int); f = (x - i)[:, None]; return (1 - f) * t[i] + f * t[i + 1]
    def clock(F, name, foot, share, **kw):
        run = kw.get('run', 'main'); LM = RUN[run]['lm']; U = np.array([rings(foot, share, l, **kw) for l in LM]) / np.array([ring(law(10**l, foot, RM, 1000.)) for l in LM]); lm = np.clip(lawmass(F.s, foot), LM[0], LM[-1]); x = np.clip((lm - LM[0]) / (LM[1] - LM[0]), 0, len(LM) - 1.001); i = x.astype(int); f = (x - i)[:, None]
        l0 = lawlight(lawmass(F.s, foot), foot); F.T[name] = F.smear(((1 - f) * U[i] + f * U[i + 1]) * l0, l0)
def tmpl(B, m, s, cl, k): t = B.sum(0)[list(s)][:, list(cl)]; mm = m[list(cl)][None]; return np.array([(mm[..., r] * t[..., r, 7 + k]).sum() / (mm[..., r] * t[..., r, 7]).sum() for r in range(2, NR)])
def grade(B, m, k, s=(0, 1), cl=ALL, b=None):
    """G1 and G2 for forecast k against the law's light (forecast 0)"""
    r = main(B, m, s, cl, b=b); q = q0(B, m, s, k, cl) / q0(B, m, s, 0, cl); c2 = jack(lambda x: heights(x, m, s, bfit(x, s, cl=cl) if b is None else b, 0, cl, (NEAR, OUT)), B)[2]; g1 = (r['far'] - q * r['near']) / np.hypot(np.sqrt(c2[1, 1] - 2 * q * c2[0, 1] + q * q * c2[0, 0]), SYS)
    v, _, c = jack(lambda x: heights(x, m, s, bfit(x, s, cl=cl) if b is None else b, 0, cl, [(j, j + 1) for j in range(2, NR)]), B); n, p = len(B), len(v); W = np.linalg.inv(c + SYS**2 * np.eye(p)) * (n - p - 2) / (n - 1); y = tmpl(B, m, s, cl, k); a = (y @ W @ v) / (y @ W @ y)
    t = B.sum(0)[list(s)][:, list(cl)]; mm = m[list(cl)][None]; nr = (mm * t[..., 7 + k])[..., slice(*NEAR)].sum() / (mm * t[..., 7])[..., slice(*NEAR)].sum(); return dict(Q=q, near=nr, g1=g1, chi=(v - a * y) @ W @ (v - a * y), h=a, y=y, v=v, e=np.sqrt(np.diag(c)), r=r)
def word(g): return 'FAILS' if abs(g['g1']) >= 3 or g['chi'] >= 21.8 else 'AGREES' if abs(g['g1']) < 2 and g['chi'] < 14.3 else 'STRAINED'
def line(g, t): return f"{t}: far over near {g['Q']:+.2f} (light {g['r']['Q']:.2f} +- {g['r']['eQ']:.2f}), {g['g1']:+.1f} errors; rings chi-square {g['chi']:.1f} for 7, height {g['h']:.2f} -> {word(g)}"
def P(s): print(s, flush=True)
if __name__ == '__main__' and MODE == 'checks':
    for ft in FT:
        a0 = A0K[ft]; r = np.geomspace(.01, 1000, 4000); w = 0
        for m in (1e10, 1e11): w = max(w, np.abs(ring(project(np.r_[r, 1001.], np.r_[(lambda x: x**2 * (lambda n: (n + np.sqrt(n * n + 4 * n * a0)) / 2)(G * m / x**2) / G)(r), np.nan][:-1].tolist() + [1000**2 * (lambda n: (n + np.sqrt(n * n + 4 * n * a0)) / 2)(G * m / 1e6) / G])) / ring(law(m, ft, RM, 1000.)) - 1).max())
        P(f'K2 {ft}: my projection over WLS1\'s, law ended at 1 Mpc: worst ring off by {100 * w:.2f} per cent (line 0.5)')
    x = np.array([100., 400., 900.]); a = 500.; r = np.linspace(1e-3, a, 5); c = np.sqrt(np.maximum(a * a - x * x, 0)); M = 1e12; ex = (M * (1 - c**3 / a**3) / (np.pi * x * x) - M / (4 * np.pi / 3 * a**3) * 2 * c) / 1e6; P(f'K2 ball: {np.abs(project(r, M * (r / a)**3, x) / ex - 1).max():.1e}')
    ex = (M * (1 - c / a) / (np.pi * x * x) - np.where(x < a, M / (2 * np.pi * a * np.maximum(c, 1e-9)), 0)) / 1e6; P(f'K2 shell: {np.abs(project(np.array([a, a * 1.00001]), np.array([0, M]), x) / ex - 1).max():.1e}')
    for ft in FT:
        for sh in (5.41, 29.):
            for lm in (10., 10.5, 11.): P(f'{ft}, cold {sh:g}, log mass {lm:g}: light over the law\'s (to 1 Mpc), rings 45 to 1000 kpc: ' + ' '.join(f'{v:+.2f}' for v in (rings(ft, sh, lm) / ring(law(10**lm, ft, RM, 1000.)))[2:]))
if __name__ == '__main__' and MODE in ('read', 'fine'):
    F = Fd(); m = F.tm(); OFF = dict(push=False, far=5000.); V = {'': {}, 'zone ends 0.8 times as far': dict(edge=.8), 'zone ends 1.25 times as far': dict(edge=1.25), 'gathered near z = 4': dict(run='early'), 'gathered near z = 1': dict(run='late'), "the runs' own ordinary matter": dict(own=True), 'nothing outside but the lump': dict(lump=True), 'as at z = 0': dict(z='0'), 'PUSH OFF (sabotage)': OFF}
    if MODE == 'fine': V = {n: dict(kw, run='fine') for n, kw in V.items() if 'gathered' not in n}; V['light sees matter only (no vote)'] = dict(run='fine', bare=True)
    for ft in FT:
        nm = [f'law {ft}', 'simulated', 'halo by spin, ended']
        for sh in (5.41, 29.):
            for n, kw in V.items(): F.clock(f'{ft} {sh:g} {n}', ft, sh, **kw); nm.append(f'{ft} {sh:g} {n}')
        F.T['same'] = F.smear(lawlight(lawmass(F.s, ft), ft), lawlight(lawmass(F.s, ft), ft)); nm.append('same')
        B = F.sums(nm); r = main(B, m); r2 = main(B, m, (0, 1)); P(f"[{ft}] K1 new alone near {r['near']:.3f} far {r['far']:.3f} Q {r['Q']:.2f}; both near {r2['near']:.3f} far {r2['far']:.3f} Q {r2['Q']:.2f}; my averaging over WLS1's for the law: " + ' '.join(f'{x:.3f}' for x in tmpl(B, m, (0, 1), ALL, nm.index('same'))))
        g = grade(B, m, 2); P('  ' + line(g, 'ordinary halo by spin')); gh = g; P('  ' + line(grade(B, m, 0), 'law to 1 Mpc')); P('  light, rings 45 to 1000 kpc:     ' + ' '.join(f'{a:+.2f}({b:.2f})' for a, b in zip(g['v'], g['e'])))
        for sh in (5.41, 29.):
            k = nm.index(f'{ft} {sh:g} '); g = grade(B, m, k); w = word(g); ch = []; P(f'  == cold {sh:g} times the ordinary matter'); P('  ' + line(g, 'two-phase clock')); P(f"    its light, same rings:           " + ' '.join(f'{a:+.2f}      ' for a in g['y']) + f"; near {g['near']:.2f}; chi-square less the ordinary halo's {g['chi'] - gh['chi']:+.1f}")
            rows = {'new alone': grade(B, m, k, (0,)), 'old alone': grade(B, m, k, (1,)), 'log star mass below 10.4': grade(B, m, k, cl=(0, 1, 2)), 'log star mass above 10.4': grade(B, m, k, cl=(3, 4, 5)), 'nothing taken off for around': grade(B, m, k, b=0.), 'around counted twice': grade(B, m, k, b=2 * g['r']['b'])}
            for n, sk in (('KiDS alone', SKY[:1]), ('DECADE alone', SKY[1:])): rows[n] = grade(F.sums(nm, skies=sk), m, k)
            for n in V:
                if n: rows[n] = grade(B, m, nm.index(f'{ft} {sh:g} {n}'))
            for n, q in rows.items():
                P('    ' + line(q, f'{n:30s}')); ch += [n] * (word(q) != w and 'sabotage' not in n and 'no vote' not in n)
            P(f'  [{ft}, cold {sh:g}] {w}' + (f', FRAGILE: {", ".join(ch)}' if ch else ', no row changes it'))
