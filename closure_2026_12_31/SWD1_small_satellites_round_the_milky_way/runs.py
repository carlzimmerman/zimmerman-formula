# SWD1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""SWD1: the runs.   python3 -B runs.py list               prints the queue in its order
   python3 -B runs.py settle [BINARY]   lets every halo settle alone (the start of all runs of the law)
   python3 -B runs.py work [BINARY]     the same and then the runs, in that order, each only if it is not yet there. While a process of LBL3 runs at most one at a time, else at most four
   (or the number in runs/limit); until the file runs/stop is there or nothing is left. Every run writes its own log and its own result; a run that dies leaves the others alone."""
import os, sys, time, signal, subprocess, struct, numpy as np
import bodies as B
HERE = os.path.dirname(os.path.abspath(__file__)); D = B.DATA; R = os.path.join(D, 'runs'); S = os.path.join(D, 'settle')
BIG = 4.0; N = 10000
SIX = ['ursa_minor_1', 'tucana_2', 'bootes_1', 'fornax_1', 'draco_1', 'segue_1']; WIDE = ['ursa_minor_1', 'bootes_1']
SETTLE = 3.3        # billion years of the enlarged time in which a halo of 5 Rh settles by itself (4.6 for one of 10 Rh)
STEP = 4.4          # million years of the enlarged time between two pushes, at Rh = 4, about; grows with the root of Rh
def spr(name, big): f = big / B.info(name)['Rh']; return max(2, int(np.ceil(4 * np.sqrt(f) / (STEP * np.sqrt(big / 4)) - .25)))
def steps(name, big):
    """a round of meetings every 4 million real years with spr steps; segue_1 is so dense that bits would meet more than the ten times a round that the program allows: a round every million years"""
    s = spr(name, big); return ['spr=%d' % s] if s <= 6 else ['rpo=100', 'spr=%d' % max(2, -(-s // 4))]
def em(width): return 25 * 5 / width      # smallest ball of a calm bit: 1.36 kpc of the enlarged length, whatever the width
def ends(name, big, width):  # settling time in outputs of 0.1 billion years
    f = big / B.info(name)['Rh']; return max(1, int(round(SETTLE * (width / 5) ** .5 / np.sqrt(f) * 10)))
def tag(name, big, width, draw, o=False, n=N): return B.label(name, big, n, draw, width, o)
def job(kind, name, where, big=BIG, width=5, draw=1, way=1, extra='', bits=N, end=None):
    """kind: calm, ord, sab3, tear"""
    t = tag(name, big, width, draw, kind == 'ord', bits); o = B.info(name); n = '_'.join([kind, 'way%d' % way, name, 'R%g' % big, 'w%g' % width, 'd%d' % draw, where] + ([extra] if extra else []) + (['N%d' % bits] if bits != N else []))
    a = ['cl=' + os.path.join(D, 'host_%s_R%g.tab' % (name, big)), 'seed=%d' % (draw + (0 if where == 'alone' else 100)), 'snap=5']
    if kind == 'ord': a += ['ic=' + os.path.join(D, 'ic_' + t + '.bin'), 'ord=1'] + steps(name, big)
    else: a += ['ic=' + os.path.join(D, 'st_' + t + '.bin'), 'way=%d' % way, 'em=%g' % (em(width) * (bits / N) ** .5)] + steps(name, big)
    if where != 'alone': a += ['ro=%g' % o['far'], 'ri=%g' % (o['near'] / (4 if 'tear' in (kind, extra) else 1)), 'orb=' + ('tear' if 'tear' in (kind, extra) else 'host')]
    if kind == 'sab3': a += ['sab=3', 'tend=1']        # its mark stands after 0.1 billion years; the chip is needed elsewhere
    if end: a += ['tend=%g' % end]
    return n, a
def queue():
    """order from 05:30 on, when it was clear that LBL3 would run until long after six: first the four with the strongest tide, then the wide halo, then the rest"""
    q = []; J = lambda *a, **k: q.append(job(*a, **k)); u = 'ursa_minor_1'; pair = lambda kind, n, **k: (J(kind, n, 'alone', **k), J(kind, n, 'host', **k))
    pair('calm', u); J('sab3', u, 'host'); J('tear', u, 'host'); pair('ord', u); J('ord', u, 'host', extra='tear'); pair('calm', 'tucana_2')     # (1), (3), (4), (2)
    pair('calm', 'bootes_1'); pair('calm', 'fornax_1')
    J('calm', u, 'host', way=0, end=.5)              # (5): rule 8 off; with nothing let go and no bit without a way it has to be the very same run
    for n in ('tucana_2', 'bootes_1', 'fornax_1'): pair('ord', n)
    pair('calm', u, big=3.0, end=2.5)                # K6, the other enlargement
    pair('calm', u, width=10); pair('ord', u, width=10); J('calm', u, 'host', width=10, way=0, end=.5)
    pair('calm', 'draco_1'); pair('ord', 'draco_1')
    pair('ord', 'segue_1'); pair('calm', 'bootes_1', width=10); pair('ord', 'bootes_1', width=10); J('calm', 'bootes_1', 'host', width=10, way=0, end=.5)
    for n in SIX[:5]: pair('calm', n, draw=2)         # (6)
    return q
def first():
    """segue_1 takes three to four times as long as the others: its pair goes first as soon as more than one may run; with 5,000 cold bits if that is after 06:20, not at all after 06:36 (it would not end in time)"""
    h = time.localtime(); m = h.tm_hour * 60 + h.tm_min; z = {b: [job('calm', 'segue_1', w, bits=b) for w in ('alone', 'host')] for b in (N, 5000)}
    for b in z:
        if os.path.exists(os.path.join(S, B.label('segue_1', BIG, b, 1, 5, False) + '.log')): return z[b]
    return z[N] if m < 380 else z[5000] if m < 396 else []
def start(t):
    """the settled halo, as it stands at the end of its time alone, becomes the start of both runs"""
    a = open(os.path.join(D, 'ic_' + t + '.bin'), 'rb').read(); ns, nc = struct.unpack('2i', a[:8]); hd = a[8:32]; m = np.frombuffer(a[32:]).reshape(-1, 7).copy()
    n = max(int(z.rsplit('snap', 1)[1]) for z in os.listdir(S) if z.startswith(t + '.json.snap')); b = open(os.path.join(S, t + '.json.snap%03d' % n), 'rb').read(); z = np.frombuffer(b[64:], np.float32).reshape(-1, 7)
    m[:, :6] = z[:, :6]; lost = int((z[ns:, 6] != 1).sum())
    with open(os.path.join(D, 'st_' + t + '.bin.part'), 'wb') as f: f.write(a[:8]); f.write(hd); f.write(m.tobytes())
    os.replace(os.path.join(D, 'st_' + t + '.bin.part'), os.path.join(D, 'st_' + t + '.bin')); return lost
def procs():
    """processes of LBL3, and all of this lane's own (also those started by hand; not the one held, whose number stands in runs/held_tear_pid)"""
    h = os.path.join(R, 'held_tear_pid'); h = open(h).read().strip() if os.path.exists(h) else ''
    o = [l.split(None, 1) for l in subprocess.run(['ps', '-axo', 'pid,command'], capture_output=True, text=True).stdout.splitlines() if 'grep' not in l]; o = [(z[0], z[1]) for z in o if len(z) > 1 and not z[1].startswith('nice')]
    return sum(1 for t, l in o if '_external_data/lbl3/lbl3' in l), sum(1 for t, l in o if ('_external_data/swd1/swd1' in l or l.startswith('./swd1')) and t != h)
def work(binary, runs=True):
    env = dict(os.environ, OMP_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1'); run = {}; say = lambda *a: print(time.strftime('%H:%M:%S'), *a, flush=True); q = queue(); os.makedirs(S, exist_ok=True); os.makedirs(R, exist_ok=True); held = set(); seen = time.time()
    while True:
        for k in [k for k in run if run[k][0].poll() is not None]:
            p, t = run.pop(k); say('done', k, p.returncode)
            if t and p.returncode == 0: say('settled', t, 'bits not calm:', start(t))
        o, m = procs(); seen = time.time() if o else seen; o = o or time.time() - seen < 20; lim = 1 if o else 4; left = 0      # LBL3 counts as gone after 20 quiet seconds
        act = [k for k in run if k not in held]
        if o and len(act) > 1:                       # LBL3 is back: all but one of ours wait
            for k in act[1:]: run[k][0].send_signal(signal.SIGSTOP); held.add(k); say('held', k)
        elif held & set(run) and (not o or not act):
            for k in sorted(held & set(run))[:None if not o else 1]: run[k][0].send_signal(signal.SIGCONT); held.discard(k); say('goes on', k)
        held &= set(run); m -= len(held)
        if os.path.exists(os.path.join(R, 'limit')): lim = min(lim, int(open(os.path.join(R, 'limit')).read()))
        for n, a in (first() if lim > 1 else []) + q:
            if os.path.exists(os.path.join(R, 'stop')): break
            lg = os.path.join(R, n + '.log')
            if n in run or os.path.exists(lg): continue
            st = [z[3:] for z in a if z.startswith('ic=')][0]; b = None
            if not os.path.exists(st):
                t = os.path.basename(st)[3:-4]; o = t.split('_R')[0]; big, width, nb, dr = t.split('_R')[1].replace('_ord', '').split('_')[:4]; big, width, dr, nb = float(big), float(width[1:]), int(dr[1:]), int(nb[1:])
                if 's:' + t in run: left += 1; continue
                if t.endswith('_ord') and not runs: continue
                if not os.path.exists(os.path.join(D, 'ic_' + t + '.bin')): B.write(o, big, nb, dr, width, t.endswith('_ord'))
                if not t.endswith('_ord'):
                    if os.path.exists(os.path.join(S, t + '.log')): continue        # its settling failed: this run is left out
                    n = 's:' + t; b = t; lg = os.path.join(S, t + '.log'); e = ends(o, big, width); a = ['ic=' + os.path.join(D, 'ic_' + t + '.bin'), 'cl=' + os.path.join(D, 'host_%s_R%g.tab' % (o, big)), 'way=1', 'tend=%g' % (e / 10), *steps(o, big), 'em=%g' % em(width), 'snap=%d' % e, 'seed=%d' % (dr + 200)]
            elif not runs: continue
            left += 1
            if m >= lim: break
            m += 1; out = os.path.join(S, b + '.json') if b else os.path.join(R, n + '.json')
            run[n] = (subprocess.Popen(['nice', '-n', '10', os.path.join(D, binary), *a, 'out=' + out], stdout=open(lg, 'w'), stderr=subprocess.STDOUT, env=env), b); say('start', n, run[n][0].pid)
        if not run and (os.path.exists(os.path.join(R, 'stop')) or not left): break
        time.sleep(1)
if __name__ == '__main__':
    b = sys.argv[2] if len(sys.argv) > 2 else 'swd1'
    if sys.argv[1] == 'list':
        for n, a in queue(): print(n, ' '.join(os.path.basename(z) if '/' in z else z for z in a))
    else: work(b, sys.argv[1] == 'work')
