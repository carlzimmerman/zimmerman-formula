"""Known answer 2: energy by hand for the law's calm charge at rest round a point mass, no threshold. Information only."""
import numpy as np, subprocess, os
E = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '_external_data', 'pwo1b'); G = 4.49852e-6; A = 9.3603e-11 * 3.15576e16 ** 2 / 3.08568e19; MB = 1e11; N = 6000
r = np.geomspace(2, 200, 200001); xn = G * MB / (A * r * r); x = .5 * (xn + np.sqrt(xn * xn + 4 * xn)); M = x / (1 + x) * A * r * r / G
c = M[0] + (np.arange(N) + .5) / N * (M[-1] - M[0]); R = np.interp(c, M, r); m = np.full(N, (M[-1] - M[0]) / N)
R = np.r_[1.99, R]; m = np.r_[M[0], m]; z = np.zeros((N + 1, 6)); z[:, 0] = R; z[:, 2] = m; z[:, 4] = 1; z[:, 5] = 1
with open(E + '/known2.bin', 'wb') as f: np.array([3., N + 1, MB, 1, A, 0, 0, 0]).tofile(f); z.tofile(f)
o = subprocess.run([E + '/free', 'in=' + E + '/known2.bin', 'lone=1', 'tab=1', 'y0=0', 'sl=0', 'eps=1e-6', 'a0=9.3603e-11'], capture_output=True, text=True).stdout
T = np.array([[float(q) for q in l.split()[1:]] for l in o.splitlines()]); e = T[:, 1]; h = (np.log(1 + e) - e / (1 + e)) * (2 + e) / e ** 2; k = (np.arange(len(e)) > 0) & (T[:, 0] < 190)  # the first cell holds the lump that stands for everything inside 2 kpc
for q in (2.35, 1, .1):
    i = np.argmin(abs(e - q)); print('x %.3f at %.1f kpc: program %.4f, by hand %.4f' % (e[i], T[i, 0], T[i, 3], h[i]))
d = abs(T[k, 3] / h[k] - 1)
print('x from %.2f to %.3f: largest difference %.4f, median %.4f' % (e[k].min(), e[k].max(), d.max(), np.median(d)), 'PASS' if d.max() < .02 else 'FAIL')
