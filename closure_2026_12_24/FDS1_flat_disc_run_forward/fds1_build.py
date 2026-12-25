"""FDS1: builds the program; writes the matter file; grows a round halo to T0 with GWP14's galaxy program (HOP4's build of it, read only: it writes its shells out). python3 -B fds1_build.py
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, shutil, subprocess
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); X = os.path.abspath(H + '/../../_external_data'); E = X + '/fds1'; os.makedirs(E, exist_ok=True)
A0 = {'canonical': 'a0=9.3603e-11', 'alt': 'a0=1.1312e-10'}
def matter():
    M = np.load(E + '/map.npy'); g = np.load(E + '/grid.npz'); i, j = np.nonzero(M > 0)
    with open(E + '/matter.txt', 'w') as o: [o.write('%.6g %.6g %.8g\n' % (g['Rc'][a], g['zc'][b], 4 * np.pi * M[a, b])) for a, b in zip(i, j)]
def shells(f, rat, aa, tg=3., tau=1.5, t0=3., mb=None, k=500):
    mb = mb or 4 * np.pi * np.load(E + '/map.npy').sum(); n = E + '/shells_%s_%g_%g_%g_%g_%g%s.txt' % (f, rat, aa, tg, tau, t0, '' if k == 500 else '_k%.4g' % k)
    if not os.path.exists(n):
        o = subprocess.run([E + '/halo', 'mb=%.6e' % mb, 'n=6000', 'loose=0', 'own=2', 'k=%.10g' % k, 'q=.15', 'wb=900', A0[f], 'rat=%g' % rat, 'aa=%g' % aa, 'tg=%g' % tg, 'tau=%g' % tau, 'prof=' + n + '.part'] + (['tend=%g' % t0] if t0 < 13 else []), capture_output=True, text=True).stdout; open(n + '.run', 'w').write(o); os.rename(n + '.part', n)
    return n
if __name__ == '__main__':
    shutil.copy2(X + '/hop4/halo', E + '/halo'); matter()
    subprocess.check_call(['/usr/bin/clang', '-O3', '-mcpu=native', '-ffast-math', '-w', '-DACCELERATE_NEW_LAPACK', '-o', E + '/fds1.new', H + '/fds1.c', '-framework', 'Accelerate', '-lm']); os.replace(E + '/fds1.new', E + '/fds1')
