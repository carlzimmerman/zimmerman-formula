"""TCL2 blind: words. python3 score.py -> score.out ; python3 score.py SAB -> score_SAB.out (limit raised to 10, exit 1)
Real clusters: loaders of the earlier blind TCL1 program (tcl1b.py); the statistic is that of its A1 with k_run taken off."""
import os, sys, zlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'TCL1_threshold_clock_in_clusters', 'blind'))
import tcl1b as T
from tcl1b import acc, XC, CL, FOOT, FLOOR, NDRAW
from model import Klaw, RAD, A0, KIND
from grid import name, TAU, JJ, EE
SAB = len(sys.argv) > 1 and sys.argv[1] == 'SAB'
OUT = open(os.path.join(HERE, 'score_SAB.out' if SAB else 'score.out'), 'w')
def say(s=''): print(s); OUT.write(s + '\n')
trim = lambda K: np.where(np.asarray(K) > 0, K, FLOOR)

def one(meth, n, r, a0, mstar=1., mtot=1.):          # k, own error, total over cold
    z = np.random.default_rng(zlib.crc32(n.encode()) + 12).standard_normal((3, NDRAW))
    if meth == 'X':
        m, em, gas, eg, st = T.xcop_parts(n, r); st = st * mstar; g0, gb0 = acc(m * mtot, r), acc(gas + st, r)
        g = np.maximum(acc((m + em * z[0]) * mtot, r), 1e-14)
        gb = np.maximum(acc(np.maximum(gas + eg * z[1], 0) + st * np.maximum(1 + .3 * z[2], 0), r), 1e-16)
    else:
        t = CL[n]; v = [np.interp(np.log(r), np.log(t[:, 0]), t[:, j], left=np.nan, right=np.nan) for j in range(1, 5)]
        g0, gb0 = 10 ** v[1] * mtot, 10 ** v[0] * mstar; g, gb = g0 * 10 ** (v[3] * z[0]), gb0 * 10 ** (v[2] * z[1])
    if not np.isfinite(g0 + gb0): return None
    K, Kd = (g0 - gb0) / a0, (g - gb) / a0; K1 = float(trim(K))
    return np.log(K1 / Klaw(gb0 / a0)), np.log(trim(Kd) / Klaw(gb / a0)).std(), (K + gb0 / a0) / K1

CACHE = {}
def real(foot, r=100., common=.2, **kw):
    key = (foot, r, common, tuple(kw.items()))
    if key not in CACHE:
        q = {}
        for meth, names in (('X', XC), ('C', list(CL))):
            t = np.array([x for x in (one(meth, n, r, FOOT[foot], **kw) for n in names) if x is not None]); N = len(t)
            own, com = np.sqrt((t[:, 1] ** 2).sum()) / N, common * t[:, 2].mean()
            q[meth] = dict(N=N, k=t[:, 0].mean(), own=own, com=com, e=np.hypot(own, com), t=t)
        CACHE[key] = q
    return CACHE[key]
def stat(foot, kx, kc, r=100., shared=False, **kw):
    q = real(foot, r, **kw); a, b = q['X'], q['C']; w = np.array([a['e'] ** -2, b['e'] ** -2]); w /= w.sum()
    ca, cb = w[0] * a['com'], w[1] * b['com']
    e = np.sqrt((w[0] * a['own']) ** 2 + (w[1] * b['own']) ** 2 + ((ca + cb) ** 2 if shared else ca ** 2 + cb ** 2))
    dx, dc = a['k'] - kx, b['k'] - kc; C = (w[0] * dx + w[1] * dc) / e
    nx, nc = [int((s['t'][:, 0] - k > 2 * s['t'][:, 1]).sum()) for s, k in ((a, kx), (b, kc))]
    ok = min(dx / a['e'], dc / b['e']) >= 3 and nx >= .75 * a['N'] and nc >= .75 * b['N']
    return ('SHUT' if C >= 5 and ok else 'WINDOW' if C < 3 else 'CANNOT TELL'), C, dx / a['e'], dc / b['e'], nx, a['N'], nc, b['N']
ORDER = {'WINDOW': 0, 'CANNOT TELL': 1, 'SHUT': 2}
RUN = {}
def load(s, kind, foot, tau, j, e):                   # K, b series on this footing
    key = (s, kind, foot, tau, j, e)
    if key not in RUN:
        d = np.load(name(s, kind, 'canonical' if s == 'ctrl' else foot, tau, j, e)); f = A0['canonical'] / A0[foot] if s == 'ctrl' else 1.
        RUN[key] = (d['K'] * f, d['b'] * f, d['mb'], d['st'])
    return RUN[key]
def krun(s, kind, foot, tau, j, e, r=100.):
    K, b, _, _ = load(s, kind, foot, tau, j, e); i = int(np.argmin(np.abs(RAD - r))); return float(np.log(max((K / Klaw(b)).mean(0)[i], 1e-3)))
def case(s, foot, tau, j, e, r=100., **kw): return stat(foot, krun(s, 'XCOP', foot, tau, j, e, r), krun(s, 'CLASH', foot, tau, j, e, r), r, **kw)
def kindest(s, foot, tau, r=100., ee=EE, **kw):
    return min(((case(s, foot, tau, j, e, r, **kw), j, e) for j in JJ for e in ee), key=lambda x: (ORDER[x[0][0]], x[0][1]))
tn = lambda t: f'{t:g}' if t else 'none'
def lane(words): return 'SHUT FOR EVERY LOSS TIME' if all(w == 'SHUT' for w in words.values()) else 'LEFT OPEN at tau ' + ', '.join(f'{tn(t)} ({w})' for t, w in words.items() if w != 'SHUT')

if SAB:
    bad = False
    for foot in A0:
        v, j, e = kindest('sab', foot, 0., ee=[.4]); bad |= v[0] == 'SHUT'
        for jj in JJ: say(f"{foot} D0 = 10, tau none, e 0.4, j {jj}: k_run {krun('sab','XCOP',foot,0.,jj,.4):.2f} / {krun('sab','CLASH',foot,0.,jj,.4):.2f}, C {case('sab',foot,0.,jj,.4)[1]:.2f}")
        say(f'{foot}: kindest j {j}: {v[0]}, C {v[1]:.2f}')
    say('SABOTAGE ' + ('NOT CAUGHT, exit 2' if bad else 'caught: no push never reads SHUT; exit 1')); OUT.close(); sys.exit(2 if bad else 1)

say('TCL2 blind. k_run = ln of mean K/K_law over the last 2 Gyr. Two numbers with a slash: X-COP kind / CLASH kind')
for foot in A0:
    q = real(foot); say(f'\n======== FOOTING {foot} ========')
    say(f"real clusters at 100 kpc: k X-COP {q['X']['k']:.3f} +- {q['X']['e']:.3f}, CLASH {q['C']['k']:.3f} +- {q['C']['e']:.3f}; C with k_run = 0: {stat(foot, 0, 0)[1]:.2f} ({stat(foot, 0, 0)[0]})")
    say('CONTROL (no push, no loss): k_run and C at 100 kpc')
    for e in EE: say(f'  e {e}: ' + '   '.join(f"j {j}: {krun('ctrl','XCOP',foot,0.,j,e):.2f} / {krun('ctrl','CLASH',foot,0.,j,e):.2f} C {case('ctrl',foot,0.,j,e)[1]:6.2f}" for j in JJ))
    good = [j for j in JJ if abs(case('ctrl', foot, 0., j, .4)[1]) < 3]; say(f"  control at e 0.4: {'PASS at j ' + str(good) if good else 'FAIL'}")
    say('k_run at 100 kpc, and C')
    for t in TAU:
        for e in EE: say(f'  tau {tn(t):>4s} e {e:4}: ' + '   '.join(f"j {j}: {krun('main','XCOP',foot,t,j,e):6.3f} / {krun('main','CLASH',foot,t,j,e):6.3f} C {case('main',foot,t,j,e)[1]:5.2f}" for j in JJ))
    words, kc = {}, {}
    say('WORDS'); allturn = []
    for t in TAU:
        v, j, e = kindest('main', foot, t); words[t], kc[t] = v[0], (j, e); turn = []; rows = []
        def row(nm, x):
            rows.append(f'{nm} {x[1]:.2f}');
            if x[0] != v[0]: turn.append(f'{nm} -> {x[0]} (C {x[1]:.2f}; alone {x[2]:.2f}, {x[3]:.2f}; {x[4]}/{x[5]}, {x[6]}/{x[7]})')
        for r in (50., 150., 200., 300.): row(f'{r:.0f} kpc', kindest('main', foot, t, r)[0])
        row('masses 20% lower', kindest('main', foot, t, mtot=.8)[0]); row('stars x2', kindest('main', foot, t, mstar=2.)[0])
        row('common 0.3', kindest('main', foot, t, common=.3)[0]); row('shared', kindest('main', foot, t, shared=True)[0])
        row('0.001', case('eps', foot, t, j, e)); row('twice the shells', case('twice', foot, t, j, e))
        say(f"  tau {tn(t):>4s}: {v[0]:12s}{'FRAGILE' if turn else '':8s} kindest j {j} e {e}: k_run {krun('main','XCOP',foot,t,j,e):.3f} / {krun('main','CLASH',foot,t,j,e):.3f}, C {v[1]:.2f}, alone {v[2]:.2f} / {v[3]:.2f}, clusters {v[4]}/{v[5]}, {v[6]}/{v[7]}")
        say('        rows, C: ' + ', '.join(rows));
        if turn: say('        turned by: ' + '; '.join(turn)); allturn.append(tn(t))
        ex = [kindest(s, foot, t)[0] for s in ('eps', 'twice', 'half')]; y = kindest('y13', foot, t, ee=[.4])
        say(f"        no vote: kindest over all j, e with 0.001 {ex[0][0]} {ex[0][1]:.2f}; twice the shells {ex[1][0]} {ex[1][1]:.2f}; half step {ex[2][0]} {ex[2][1]:.2f}; y0 0.13 at e 0.4: {y[0][0]} {y[0][1]:.2f} (j {y[1]})")
    say(f"LANE WORD {foot}: {lane(words)}{'  FRAGILE at tau ' + ', '.join(allturn) if allturn else ''}")
    for nm, kw in [(f'{r:.0f} kpc', dict(r=r)) for r in (50., 150., 200., 300.)] + [('masses 20% lower', dict(mtot=.8)), ('stars x2', dict(mstar=2.)), ('common 0.3', dict(common=.3)), ('shared', dict(shared=True))]:
        say(f"    row {nm}: {lane({t: kindest('main', foot, t, **kw)[0][0] for t in TAU})}")
    say('PRINTED: k_run at 50 100 150 200 300 500 700 1000 kpc | largest K/K_law at 100 kpc | share of time K stands above the real mean less 2 errors | ordinary mass joined over M_t')
    for t in TAU:
        for kind, m in (('XCOP', 'X'), ('CLASH', 'C')):
            for e in EE:
                for j in JJ:
                    K, b, mb, st = load('main', kind, foot, t, j, e); x = K / Klaw(b)
                    say(f'  {kind:5s} tau {tn(t):>4s} e {e:4} j {j:4}: ' + ' '.join(f'{np.log(max(y, 1e-3)):6.2f}' for y in x.mean(0)) + f" | {x[:, 1].max():5.2f} | {(x[:, 1] > np.exp(q[m]['k'] - 2 * q[m]['e'])).mean():.2f} | {mb[-1] / KIND[kind][2][-1]:.2f}")
say('\n(d) twice the shells and half the step: change of k_run at 100 kpc')
for s in ('twice', 'half'):
    d = np.array([[krun(s, k, f, t, j, e) - krun('main', k, f, t, j, e), t] for f in A0 for t in TAU for j in JJ for e in EE for k in KIND])
    say(f'  {s}: largest of 180 {np.abs(d[:, 0]).max():.3f}; ' + ', '.join(f'tau {tn(t)} {np.abs(d[d[:, 1] == t, 0]).max():.3f}' for t in TAU))
OUT.close()
