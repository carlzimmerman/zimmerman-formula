# LBL3; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""LBL3: the resolution runs of stage 6, with lbl3_fast (DEPARTURES.md, number 3).   python3 -B runs_res.py ATONCE GAL.ORB,GAL.ORB [6n] [6h] [6f]
   the file runs/limit_res, if there, changes how many run at once while this is at work"""
import os, sys, time, subprocess
from runs import D, R, stage
most = int(sys.argv[1]); big = sys.argv[2].split(','); q = []
for a in sys.argv[3:]: q += stage(a, big) if a != '6f' else [l.replace('_half|', '_fine|').replace('hr=2', 'hr=1.5') for l in stage('6h', big)]      # 6f: cubes finer by 1.5
env = dict(os.environ, OMP_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1'); run = {}; L = os.path.join(R, 'limit_res')
while q or run:
    for k in [k for k in run if run[k].poll() is not None]: print(time.strftime('%H:%M:%S'), 'done', k, run[k].returncode, flush=True); del run[k]
    m = int(open(L).read()) if os.path.exists(L) else most
    while q and len(run) < min(4, m):
        n, a = q.pop(0).split('|'); lg = os.path.join(R, n + '.log')
        if os.path.exists(lg): continue
        a = ['ic=' + os.path.join(D, z[3:]) if z.startswith('ic=') else z for z in a.split()]
        run[n] = subprocess.Popen(['nice', '-n', '10', os.path.join(D, 'lbl3_fast'), *a, 'th=3.5', 'cmp=1', 'cl=' + os.path.join(D, 'cluster.tab'), 'out=' + os.path.join(R, n + '.json')], stdout=open(lg, 'w'), stderr=subprocess.STDOUT, env=env); print(time.strftime('%H:%M:%S'), 'start', n, run[n].pid, flush=True)
    time.sleep(2)
