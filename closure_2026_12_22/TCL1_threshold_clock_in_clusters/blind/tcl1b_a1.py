"""TCL1 addendum A1, blind program: k = ln(K / K_law) at 100 kpc. Written from ADDENDUM_A1.md; uses tcl1b.py's loaders.
Run: python3 tcl1b_a1.py -> tcl1b_a1.out (exit 0 if the planted check passes)."""
import os, sys, zlib
import numpy as np
from scipy.integrate import solve_ivp, trapezoid
import tcl1b as T
from tcl1b import acc, X, XC, CL, FOOT, STAR7, FLOOR, NDRAW, KPC, MSUN, G

OUT = open(os.path.join(T.HERE, 'tcl1b_a1.out'), 'w')
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); OUT.write(s + '\n')
Klaw = lambda b: 2 * b / (b + np.sqrt(b * b + 4 * b))      # same as (-b + sqrt(b^2 + 4b))/2, safe at large b
trim = lambda K: np.where(np.asarray(K) > 0, K, FLOOR)

def one(meth, n, r, a0, model='FORW', mstar=1., mtot=1., plant=False):
    """K, k, own error, total over cold, b (draws are those of tcl1b.one)"""
    z = np.random.default_rng(zlib.crc32(n.encode()) + 12).standard_normal((3, NDRAW))
    if meth == 'X':
        m, em, gas, eg, st = T.xcop_parts(n, r, model); st = st * mstar
        g0, gb0 = acc(m * mtot, r), acc(gas + st, r)
        g = np.maximum(acc((m + em * z[0]) * mtot, r), 1e-14)
        gb = np.maximum(acc(np.maximum(gas + eg * z[1], 0) + st * np.maximum(1 + .3 * z[2], 0), r), 1e-16)
    else:
        t = CL[n]; v = [np.interp(np.log(r), np.log(t[:, 0]), t[:, j], left=np.nan, right=np.nan) for j in range(1, 5)]
        g0, gb0 = 10 ** v[1] * mtot, 10 ** v[0] * mstar
        g, gb = g0 * 10 ** (v[3] * z[0]), gb0 * 10 ** (v[2] * z[1])
    if not np.isfinite(g0 + gb0): return None
    if plant:                        # total = ordinary matter + a halo at rest on the law, by g^2/(g + a0) = gb
        s = g / g0; g0 = gb0 * (0.5 + np.sqrt(0.25 + a0 / gb0)); g = g0 * s
    K, Kd = (g0 - gb0) / a0, (g - gb) / a0; b0, b = gb0 / a0, gb / a0
    K1 = float(trim(K))
    return K, np.log(K1 / Klaw(b0)), np.log(trim(Kd) / Klaw(b)).std(), (K + b0) / K1, b0

def central(n, r, a0):
    m, _, gas, _, st = T.xcop_parts(n, r); b = acc(gas + st, r) / a0
    return None if not np.isfinite(b) else (acc(m, r) / a0 - b, 0, 0, 0, b)

def verdict(a0, r=100., common=.2, shared=False, drop=(), only=None, **kw):
    q = {}
    for meth, names in (('X', XC), ('C', list(CL))):
        if meth == 'X': names = [n for n in names if n not in drop and (only is None or n in only)]
        ckw = kw if meth == 'X' else {a: b for a, b in kw.items() if a != 'model'}
        t = np.array([x for x in (one(meth, n, r, a0, **ckw) for n in names) if x is not None]); N = len(t)
        own, com = np.sqrt((t[:, 2] ** 2).sum()) / N, common * t[:, 3].mean()
        q[meth] = dict(N=N, k=t[:, 1].mean(), own=own, com=com, e=np.hypot(own, com), t=t,
                       n2=int((t[:, 1] > 2 * t[:, 2]).sum()), sc=t[:, 1].std(ddof=1))
    a, b = q['X'], q['C']; w = np.array([a['e'] ** -2, b['e'] ** -2]); w /= w.sum()
    ca, cb = w[0] * a['com'], w[1] * b['com']
    e = np.sqrt((w[0] * a['own']) ** 2 + (w[1] * b['own']) ** 2 + ((ca + cb) ** 2 if shared else ca ** 2 + cb ** 2))
    k = w[0] * a['k'] + w[1] * b['k']; C = k / e
    ok = min(a['k'] / a['e'], b['k'] / b['e']) >= 3 and a['n2'] >= .75 * a['N'] and b['n2'] >= .75 * b['N']
    return ('SHUT' if C >= 5 and ok else 'WINDOW' if C < 3 else 'CANNOT TELL'), C, k, e, q

def line(nm, v):
    w, C, k, e, q = v; a, b = q['X'], q['C']
    say(f"  {nm:26s} {w:12s} C {C:5.2f} k {k:6.3f} +- {e:5.3f} | X-COP {a['k']:6.3f} +- {a['e']:5.3f} ({a['k']/a['e']:5.2f}) {a['n2']:2d}/{a['N']:2d}"
        f" | CLASH {b['k']:6.3f} +- {b['e']:5.3f} ({b['k']/b['e']:5.2f}) {b['n2']:2d}/{b['N']:2d}")

ROWS = [x for x in T.ROWS if 'mode' not in x[1]]
say('TCL1 addendum A1, blind program. k = ln(K/K_law) at 100 kpc'); good = True
for fn, a0 in FOOT.items():
    say(f'\n==== FOOTING {fn}, a0 = {a0:.4e} ===='); turn = []
    for nm, kw in ROWS:
        v = verdict(a0, **kw); line(nm, v)
        if nm == 'baseline': base = v
        elif v[0] != base[0]: turn.append(f'{nm} -> {v[0]}')
    q = base[4]
    say(f"  WORD {fn}: {base[0]}{' FRAGILE' if turn else ''}   turned by: {turn or 'none'}")
    for m, lab, names in (('X', 'X-COP', XC), ('C', 'CLASH', list(CL))):
        t = q[m]['t']; tot = t[:, 0] + t[:, 4]; need = tot ** 2 / (1 + tot) / t[:, 4]
        say(f"  {lab}: own/common error {q[m]['own']:.3f}/{q[m]['com']:.3f}, scatter {q[m]['sc']:.3f}, with scatter in place of own error mean k is {q[m]['k']/np.hypot(q[m]['sc']/q[m]['N']**.5, q[m]['com']):.2f} errors;"
            f" median b {np.median(t[:,4]):.2f}, K_law {np.median(Klaw(t[:,4])):.2f} (largest {Klaw(t[:,4]).max():.2f}), K {np.median(t[:,0]):.2f}")
        say(f"     K at or below K_law: {[n for n, x in zip(names, t) if x[0] <= Klaw(x[4])] or 'none'};"
            f" to rest on the law at the measured total, ordinary matter must grow by a factor {np.median(need):.1f} ({need.min():.1f} to {need.max():.1f})")
        say('     k: ' + ', '.join(f'{n} {x[1]:.2f}' for n, x in zip(names, t)))
    say('  no vote:')
    for r in (200., 500.): line(f'  {r:.0f} kpc', verdict(a0, r=r))
    t = np.array([one('X', n, X[n]['R500'], a0) for n in XC]); own = np.sqrt((t[:, 2] ** 2).sum()) / 12; com = .2 * t[:, 3].mean()
    say(f"    R500, X-COP only: k {t[:,1].mean():.3f} +- {np.hypot(own, com):.3f} ({t[:,1].mean()/np.hypot(own, com):.2f}), {int((t[:,1] > 2*t[:,2]).sum())}/12 above 2 own errors")
    ro = []
    for n in XC:                                                 # how far out do real clusters stay above the law?
        q = np.geomspace(50, 1.5 * X[n]['R500'], 200); q = q[q < X[n]['rg'][-1]]
        ab = np.array([(lambda x: x is not None and x[0] > Klaw(x[4]))(central(n, x, a0)) for x in q])
        ro.append((q[np.argmin(ab)] if not ab.all() else np.inf) / X[n]['R500'])
    ro = np.array(ro)
    say(f"    X-COP, first radius beyond 50 kpc with K under K_law, in R500 (none inside 1.5 R500 or the gas table = inf): {', '.join(f'{x:.2f}' for x in ro)}")
    p = verdict(a0, plant=True); line('PLANTED on the law', p)
    big = max(abs(p[4][m]['t'][:, 1]).max() for m in 'XC'); ok = p[0] == 'WINDOW' and big < 1e-9; good &= ok
    say(f"  planted check: largest |k| {big:.1e}, word {p[0]}: {'PASS' if ok else 'FAIL'}")

    # ---- a core let go at rest at 100 kpc round A1795's ordinary matter, no crossing (its own mass stays inside)
    n = 'A1795'; rgas = X[n]['rg']
    b_of = lambda r: acc(T.lin(np.clip(r, rgas[0], None), rgas, X[n]['gas']) + T.stars(n, r), r) / a0
    unit = a0 / KPC                                              # s^-2 per kpc
    Gyr = 3.15576e16
    for K0 in (.9, .99):
        def f(t, y):
            K = K0 * (100 / y[0]) ** 2; return [y[1], unit * (K / (1 - K) - K - b_of(y[0]))]
        ev = lambda t, y: y[0] - 200; ev.terminal = True
        s = solve_ivp(f, (0, 3 * Gyr), [100., 0.], events=ev, rtol=1e-9, atol=[1e-7, 1e-24], first_step=1e10)
        say(f"  core at K = {K0} at 100 kpc (b {b_of(100.):.2f}, push {K0/(1-K0):.0f} a0): " +
            (f"doubles its radius in {s.t[-1]/Gyr:.3f} Gyr, at {s.y[1,-1]*KPC/1e3:.0f} km/s" if len(s.t_events[0]) else 'does not double'))

    # ---- breaking the bound: a STEADY state. A core at rest on the law out to r0; round it cold radial streams that fall in,
    # stop at r0 and go out again. Mass per kpc of radius = 2F/v (both ways). Radial pressure P = 2F v/(4 pi r^2).
    say('  steady radial streams round a core at rest (r0 = 80 kpc, A1795 gas and stars); F in Msun per yr each way:')
    r0 = 80.; m0 = Klaw(b_of(r0)) * a0 * (r0 * KPC) ** 2 / G / MSUN
    for F in (1e3, 3e3, 1e4, 1.5e4):
        Fs = F / 3.15576e7
        def f(r, y):                                             # y = v (km/s), m (Msun)
            K = min(acc(y[1], r) / a0, 1 - 1e-12); v = max(y[0], 1e-6)
            return [a0 * (K / (1 - K) - K - b_of(r)) * KPC / (v * 1e6), 2 * Fs * KPC / (v * 1e3)]
        ev = lambda r, y: y[0] - .5; ev.terminal = True; ev.direction = -1
        s = solve_ivp(f, (r0, 1500), [1., m0], method='LSODA', events=ev, rtol=1e-8, atol=[1e-6, 1e3], max_step=.5)
        r, v, m = s.t, s.y[0], s.y[1]; K = acc(m, r) / a0; kl = np.array([Klaw(b_of(x)) for x in r])
        fall = np.gradient(v / r ** 2, r) < 0; hit = (K > kl) & fall; q1 = K / kl; i = q1.argmax()
        say(f"    F {F:7.0f}: outer turn {'at %.0f kpc' % r[-1] if len(s.t_events[0]) else 'none inside 1500 kpc'}; largest K/K_law {q1[i]:.2f} (K {K[i]:.2f}) at {r[i]:.0f} kpc, top speed {v.max():.0f} km/s;"
            f" where the pressure FALLS outward K/K_law still reaches {q1[hit].max() if hit.any() else float('nan'):.2f}")
        tm = lambda y: trapezoid(y / v, r) / trapezoid(1 / v, r)      # mean over one orbit of a stream particle
        kb, bb = tm(K), tm(np.array([b_of(x) for x in r])); o = r[np.where(K > kl)[0][-1]]
        say(f"      K falls under K_law at {o:.0f} kpc; over its orbit a particle sees mean K {kb:.3f} against K_law(mean b) {Klaw(bb):.3f}")
say('\nPlanted check', 'PASS' if good else 'FAIL'); OUT.close(); sys.exit(0 if good else 3)
