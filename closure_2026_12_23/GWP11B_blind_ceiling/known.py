"""GWP11B known answers. python3 -B known.py PROCS -> known.out; exit 1 when the sabotage is refused and all else passes, 2 otherwise. Needs c:/f: runs of grid.py for the ceiling at zero"""
import re, subprocess, sys
from multiprocessing.pool import ThreadPool, Pool
from model import *
from split import bodies
from score import CC, name
out = open(os.path.join(HERE, 'known.out'), 'w'); bad = 0; loose = 0
def say(x): print(x, flush=True); out.write(x + '\n'); out.flush()
def ck(ok, x): global bad; bad += not ok; say(('PASS ' if ok else 'FAIL ') + x)
GAL = os.path.join(EXT, 'gal'); run = lambda b, a: subprocess.run(['nice', '-n', '5', b] + a.split(), capture_output=True, text=True).stdout
def gb(a): o = run(GAL, 'test=6 cm=1e12 rb=200 tend=8 n=2000 tr=1 ' + a); return float(re.search(r'stray (\S+) of', o)[1]), [float(x) for x in re.findall(r'calm share (\S+)', o)][::4]
def sb(k): e, l = ball('canonical', 100., 700., **k); T = e[:, :4].sum(1) + e[:, 10]; return np.abs(T - T[0]).max() / (e[:, 2].max() + e[-1, 4]), e[::50, 5]
if __name__ == '__main__':
    n = int(sys.argv[1])
    # (a) ceiling out of reach: GWP9B's own source with its state held calm (F = 1)
    D9 = os.path.join(HERE, '..', 'GWP9B_blind_carried_state'); T = os.path.join(EXT, 'old9'); os.makedirs(T, exist_ok=True)
    x = open(os.path.join(D9, 'xch.h')).read(); i = x.index('static double xF('); x = x[:i] + 'static double xF(const XC*x,double s){return 1;}\n' + x[x.index('\n', i) + 1:]
    open(os.path.join(T, 'xch.h'), 'w').write(x); open(os.path.join(T, 'gal.c'), 'w').write(open(os.path.join(D9, 'gal.c')).read()); OLD = os.path.join(T, 'gal'); subprocess.check_call(['/usr/bin/clang', '-O3', '-ffast-math', '-mcpu=native', '-o', OLD, os.path.join(T, 'gal.c'), '-lm'])
    jobs = []
    for f, a in (('canonical', '9.3603e-11'), ('alt', '1.1312e-10')):
        for m, h in (('1e11', 'rat=20 aa=1 tg=3 tau=1.5'), ('1e10', 'rat=20 aa=0.5 tg=6 tau=2.5')):
            for nt in (1, 0): c = f'a0={a} mb={m} n=4000 {h} tl=2 fall=1 sc={SET["own"](f):.12g} nothrow={nt}'; jobs += [(f, m, h, nt, OLD, c), (f, m, h, nt, GAL, c + ' yf=1e9')]
    with ThreadPool(n) as p: o = p.map(lambda j: np.array([float(x) for x in re.search(r' lm=(\S+)', run(j[4], j[5]))[1].split(',')]), jobs, 1)
    for i in range(0, len(jobs), 2): f, m, h, nt = jobs[i][:4]; g = np.abs(o[i] - o[i + 1]).max(); ck(g <= .02, f'(a) ceiling out of reach, {f} {m} Msun, {h}, {"no throws" if nt else "with throws"}: largest gap to GWP9B\'s program held calm {g:.4f} dex (0.02 allowed)')
    for f in A0:
        for e in (.4,):
            for r in (100., 300.): a, b = CC('f', 'zero', f, e, r)[0], CC('f', 'ctrl', f, e, r)[0]; ck(abs(a - b) <= .3, f'(a) ceiling at zero, {f}, history {e}, {r:.0f} kpc: C {a:+.2f} for the control {b:+.2f} (0.3 allowed)')
    B = ['sc=%d%s' % (s, t) for s in (60, 100) for t in ('', ' tl=2', ' tl=2 wid=1.03')]; K = [dict(sc=s, tau=t, wid=w) for s in (300., 400.) for t, w in ((0., 1.1), (2., 1.1), (2., 1.03))]
    lab = lambda t, w: 'without loss' if not t else 'with loss and exchange' + (', pools 3 per cent wide' if w < 1.1 else '')
    with Pool(n) as p:
        rs = [p.apply_async(gb, (b + s,)) for s in ('', ' sab=1') for b in B] + [p.apply_async(sb, (dict(k, sab=s),)) for s in (0, 1) for k in K]; rs = [r.get() for r in rs]
    for i, (x, c) in enumerate(rs):
        s = (i // 6) % 2; k = K[i % 6]; tag = (f'galaxy program, 1e12 Msun, 200 kpc, s_c {(60, 100)[i % 6 // 3]} km/s, ' if i < 12 else f'cluster program, 1e14 Msun, 700 kpc, s_c {k["sc"]:.0f} km/s, ') + lab(k['tau'], k['wid']) + f': stray {x:.4f} (0.02 allowed); calm share every {"1" if i < 24 and i < 12 else "1"} Gyr ' + ' '.join(f'{q:.2f}' for q in c)
        if s: loose += x <= .02; say(('SABOTAGE NOT REFUSED ' if x <= .02 else 'SABOTAGE refused ') + tag)
        else: ck(x <= .02, '(c) ' + tag)
    w, act = bodies(say); ck(w[0] <= 1e-4, f'(b) 20 random bodies, {act} of them with free charge, against the barrier minimiser: largest gap in potential {w[0]:.1e} y_c (1e-4 allowed), in the calm share {w[1]:.1e}')
    say(f'KNOWN ANSWERS: {bad} FAIL; SABOTAGE ' + ('refused every time' if not loose else f'NOT REFUSED {loose} times')); out.close(); sys.exit(1 if not bad and not loose else 2)
