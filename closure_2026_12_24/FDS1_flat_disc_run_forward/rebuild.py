"""FDS1: builds both programs and runs one flat galaxy with nothing but the files of this folder, a C compiler and macOS's Accelerate library (any LAPACK does, see below).
  python3 rebuild.py [canonical|alt] [supply, 20] [growth, 1]     about 5 to 10 minutes of computing; prints the share of the flat shape and the speeds
The programs are built without -ffast-math here: with it and without -mcpu=native the flat one stops at once ("FACTOR 1"). The recorded runs had both flags; a strict build gives the same numbers.
On another system: put a header Accelerate/Accelerate.h that declares dpbtrf_ and dpbtrs_ on the include path and link LAPACK instead of the framework.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import gzip, os, re, subprocess, sys, tempfile
H = os.path.dirname(os.path.abspath(__file__)); f, rat, aa = (sys.argv[1:] + ['canonical', '20', '1'][len(sys.argv) - 1:])[:3]; a0 = {'canonical': 'a0=9.3603e-11', 'alt': 'a0=1.1312e-10'}[f]
with tempfile.TemporaryDirectory() as T:
    cc = ['cc', '-O3', '-w']; subprocess.check_call(cc + ['-I', H + '/inputs', '-o', T + '/round', H + '/inputs/round_galaxy.c', '-lm']); subprocess.check_call(cc + ['-DACCELERATE_NEW_LAPACK', '-o', T + '/fds1', H + '/fds1.c', '-framework', 'Accelerate', '-lm'])
    m = gzip.open(H + '/inputs/matter.txt.gz').read(); open(T + '/matter.txt', 'wb').write(m); mb = sum(float(l.split()[2]) for l in m.splitlines())
    subprocess.run([T + '/round', 'mb=%.6e' % mb, 'n=6000', 'loose=0', 'own=2', 'k=500', 'q=.15', 'wb=900', a0, 'rat=' + rat, 'aa=' + aa, 'tg=3', 'tau=1.5', 'tend=3', 'prof=' + T + '/shells.txt'], stdout=subprocess.DEVNULL, check=True)
    r = subprocess.run([T + '/fds1', a0, 'matter=' + T + '/matter.txt', 'shells=' + T + '/shells.txt', 'rat=' + rat, 'nc=%d' % (3000 * float(rat)), 'tg=3', 'tau=1.5'], capture_output=True, text=True).stdout
    if 'share=' not in r: sys.exit('no result: ' + r[-300:])
    print(f, 'supply', rat, 'growth', aa, ' '.join(re.findall(r'(?:share|strength|V8|V20|flatV8|flatV20|hist)=\S+', r)))
