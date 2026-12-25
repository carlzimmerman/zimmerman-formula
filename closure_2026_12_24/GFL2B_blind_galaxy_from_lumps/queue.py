"""GFL2B queue: works off _external_data/gfl2b/queue.txt from the top (one argument list of run.py or known.py a line; lines may be added while it runs), two at once while the first program's rows run, else three. Ends at a line END. Logs beside."""
import os, subprocess, sys, time
H = os.path.dirname(os.path.abspath(__file__)); E = os.path.join(H, '..', '..', '_external_data', 'gfl2b'); done, run = 0, []; env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
while True:
    run = [p for p in run if p.poll() is None]; most = 2 if subprocess.run(['pgrep', '-f', 'gfl2/rows.sh'], capture_output=True).stdout else 3; L = [l.strip() for l in open(E + '/queue.txt') if l.strip()]
    if done < len(L) and L[done] == 'END' and not run: break
    if done < len(L) and L[done] != 'END' and len(run) < most:
        a = L[done].split(); done += 1; run.append(subprocess.Popen(['nice', '-n', '10', sys.executable, '-B', a[0] + '.py'] + a[1:], cwd=H, env=env, stdout=open(E + '/log_' + '_'.join(a) + '.txt', 'a'), stderr=subprocess.STDOUT)); time.sleep(5); continue
    time.sleep(20)
