# LBL3; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""LBL3: the runs. python3 -B runs.py jobs STAGE ... adds the jobs of these stages to the queue; python3 -B runs.py work starts them, at most 4 at once, in the order of the queue, until the file 'stop' is there or nothing is left for 10 minutes."""
import os, sys, time, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, '..', '..', '_external_data', 'lbl3'); R = os.path.join(D, 'runs'); Q = os.path.join(R, 'queue.txt')
ORB = [('1e11', 'o1000_150'), ('3e10', 'round500'), ('1e11', 'round500'), ('3e10', 'o1000_150')]; ALONE = [('1e11', 'alone'), ('3e10', 'alone')]
SET = {'way': 'way=1', 'off': '', 'reach': 'reach=1'}
def name(s, g, o, n, d, extra=''): return '_'.join([s, g, o, 'N%d' % n, 'd%d' % d] + ([extra] if extra else []))
def job(s, g, o, n=10000, d=1, extra='', opt=''): return name(s, g, o, n, d, extra) + '|' + 'ic=ic_%s_%d_%d.bin orb=%s seed=%d %s %s' % (g, n, d, o, d, SET.get(s, ''), opt)
def stage(a, big=()):
    if a == '1': return [job('way', g, o) for g, o in ORB + ALONE]
    if a == '2': return [job('off', g, o) for g, o in ORB + ALONE]
    if a == '3': return [job(s, g, o, d=2) for s in ('way', 'off') for g, o in ORB + ALONE]
    if a == '4': return [job('nomeet', g, o, opt='nomeet=1') for g, o in ORB + ALONE]
    if a == '5': return [job(s, '1e11', 'o1000_150', extra='sab%d' % k, opt='sab=%d' % k) for k in (1, 2) for s in ('way', 'off')]
    if a == '7': return [job('reach', g, o) for g, o in ORB + ALONE]
    if a in ('6n', '6h'):           # needs the two orbits: 6n:1e11.o1000_150,3e10.round500
        t = [tuple(z.split('.')) for z in big]; k = [(s, g, o) for g, o in t for s in ('way', 'off')] + [('off', g, 'alone') for g in sorted({g for g, o in t})]
        return [job(s, g, o, n=20000) if a == '6n' else job(s, g, o, extra='half', opt='hr=2') for s, g, o in k]
    raise SystemExit('stage? ' + a)
def work():
    run = {}; idle = time.time(); env = dict(os.environ, OMP_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1'); lim = lambda: int(open(os.path.join(R, 'limit')).read()) if os.path.exists(os.path.join(R, 'limit')) else 4
    while True:
        for k in [k for k in run if run[k].poll() is not None]: print(time.strftime('%H:%M:%S'), 'done', k, run[k].returncode, flush=True); del run[k]; idle = time.time()
        q = [l.strip() for l in open(Q)] if os.path.exists(Q) else []
        for l in q:
            if len(run) >= min(4, lim()): break
            n, a = l.split('|'); lg = os.path.join(R, n + '.log')
            if os.path.exists(lg) or n in run: continue
            a = ['ic=' + os.path.join(D, z[3:]) if z.startswith('ic=') else z for z in a.split()]
            run[n] = subprocess.Popen(['nice', '-n', '10', os.path.join(D, 'lbl3_frozen'), *a, 'cl=' + os.path.join(D, 'cluster.tab'), 'out=' + os.path.join(R, n + '.json')], stdout=open(lg, 'w'), stderr=subprocess.STDOUT, env=env); print(time.strftime('%H:%M:%S'), 'start', n, run[n].pid, flush=True)
        if run: idle = time.time()
        if (os.path.exists(os.path.join(R, 'stop')) and not run) or time.time() - idle > 600: break
        time.sleep(2)
if __name__ == '__main__':
    os.makedirs(R, exist_ok=True)
    if sys.argv[1] == 'jobs':
        with open(Q, 'a') as f:
            for a in sys.argv[2:]:
                a, _, b = a.partition(':'); f.write('\n'.join(stage(a, b.split(',') if b else ())) + '\n')
    elif sys.argv[1] == 'work': work()
