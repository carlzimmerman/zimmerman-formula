"""GWP18B halos: GWP14B's blind galaxy program (gal.c, meet.h), law unchanged, with a supply X and a growth a. python3 -B halos.py PROCS SET
SET: main (a = 0.25 to 2.8 at X = 5.41 to 20), rich (X = 30, 60 at a = 0.5 and 1), late (ordinary matter gathers at 6 Gyr over 2.5), seed (a second seed, a check), seed2 (all with a second seed)
Only what is written out differs from GWP14B: 33 radii in equal steps of log r from 2 kpc to the let-go radius, more digits, and the mass of each shell in the list of shells."""
import os, sys, subprocess
from multiprocessing.pool import ThreadPool
HERE = os.path.dirname(os.path.abspath(__file__)); B14 = os.path.join(HERE, '..', '..', 'closure_2026_12_23', 'GWP14B_blind_drag_and_breaking')
E = os.path.join(HERE, '..', '..', '_external_data', 'gwp18b'); RUNS = os.path.join(E, 'runs')
A0 = {'canonical': '9.3603e-11', 'alt': '1.1312e-10'}; N = {1e10: 6000, 1e11: 12000}
AS, XS = (.25, .5, .7, 1., 1.4, 2.8), (5.41, 8., 12.5, 20.)
SETS = dict(main=[(f, M, X, a, 3., 1.5, 1) for M in (1e10, 1e11) for X in XS for a in AS for f in A0],
            rich=[(f, M, X, a, 3., 1.5, 1) for M in (1e10, 1e11) for X in (30., 60.) for a in (.5, 1.) for f in A0],
            late=[(f, 1e10, X, a, 6., 2.5, 1) for X in (5.41, 8.) for a in (.7, 1.4) for f in A0],
            seed=[('canonical', 1e10, X, a, 3., 1.5, 2) for X in (5.41, 12.5) for a in (.7, 1.4)])
SETS['seed2'] = [j[:-1] + (2,) for j in SETS['main'] + SETS['rich']]                    # every run of the grid again with a second seed, an attack
def name(f, M, X, a, tg=3., tau=1.5, seed=1): return os.path.join(RUNS, '%s_%g_%g_%g_%g_%d' % (f, M, X, a, tg, seed))
def build():
    s = open(os.path.join(B14, 'gal.c')).read(); exe = os.path.join(E, 'gal18')
    for a, b in (('#define NR 11', '#define NR 33'), ('for(int k=0;k<NR-1;k++)rm[k]=2*pow(RL/4,k/(double)(NR-2));rm[NR-1]=RL;', 'for(int k=0;k<NR;k++)rm[k]=2*pow(RL/2,k/(double)(NR-1));'),
                 ('RUN R=%.1f', 'RUN R=%.6f'), ('"%s%.1f",k?",":"",rm[k]', '"%s%.6f",k?",":"",rm[k]'), ('"%g %g %g %g %d %g %g\\n",s[i].r,s[i].v,Mc[i]', '"%.9g %g %.9g %g %d %g %g\\n",s[i].r,s[i].v,s[i].m')):
        assert s.count(a) == 1, a; s = s.replace(a, b)
    src = os.path.join(E, 'gal18.c'); open(src, 'w').write(s); subprocess.check_call(['/usr/bin/clang', '-O3', '-mcpu=native', '-I', B14, '-o', exe, src, '-lm']); return exe
def run(j):
    p = name(*j)
    if os.path.exists(p + '.txt'): return j, open(p + '.txt').read()
    f, M, X, a, tg, tau, seed = j
    o = subprocess.run(['nice', '-n', '10', os.path.join(E, 'gal18'), 'mb=%g' % M, 'n=%d' % N[M], 'a0=' + A0[f], 'k=500', 'q=.15', 'wb=900', 'rat=%g' % X, 'aa=%g' % a, 'tg=%g' % tg, 'tau=%g' % tau, 'seed=%d' % seed, 'prof=' + p + '.shells'], capture_output=True, text=True).stdout
    assert o.startswith('RUN'), (j, o); open(p + '.tmp', 'w').write(o); os.replace(p + '.tmp', p + '.txt'); return j, o
if __name__ == '__main__':
    exe = os.path.join(E, 'gal18')
    if not os.path.exists(exe): build()
    J = [j for s in sys.argv[2].split(',') for j in SETS[s]]
    with ThreadPool(int(sys.argv[1])) as p:
        for n, (j, o) in enumerate(p.imap_unordered(run, J), 1): print(n, 'of', len(J), j, o[:60], flush=True)
